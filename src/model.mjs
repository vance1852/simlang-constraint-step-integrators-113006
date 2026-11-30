// 把 DSL 解析出的规约实例化为可计算的力学模型。
// 世界坐标 q/v 按 body 声明顺序排列：[x0,y0,x1,y1,...]，锚点无自由度。
import {
  matZeros, matVec, vdot, solveSPD, transpose, zeros,
} from './linalg.mjs';

function evalAst(ast, env) {
  switch (ast.type) {
    case 'num': return ast.value;
    case 'ref':
      if (!(ast.path in env)) throw new Error(`表达式引用未知量 '${ast.path}'`);
      return env[ast.path];
    case 'neg': return -evalAst(ast.arg, env);
    case 'bin': {
      const l = evalAst(ast.left, env);
      const r = evalAst(ast.right, env);
      switch (ast.op) {
        case '+': return l + r;
        case '-': return l - r;
        case '*': return l * r;
        case '/': return l / r;
        default: throw new Error('不支持的运算 ' + ast.op);
      }
    }
    default: throw new Error('未知表达式节点');
  }
}

// 判定杆约束图是否为以锚点为根的树（每个刚体恰有一条父杆、无闭环）。
function analyzeTree(parsed) {
  const parentOf = new Map();
  const children = new Map();
  for (const c of parsed.constraints) {
    const aIsBody = parsed.bodies.some(b => b.name === c.a);
    const bIsBody = parsed.bodies.some(b => b.name === c.b);
    if (aIsBody && bIsBody) {
      if (parentOf.has(c.b)) return null;
      parentOf.set(c.b, c.a);
      if (!children.has(c.a)) children.set(c.a, []);
      children.get(c.a).push({ body: c.b, rod: c });
    } else if (!aIsBody && bIsBody) {
      if (parentOf.has(c.b)) return null;
      parentOf.set(c.b, c.a);
      if (!children.has(c.a)) children.set(c.a, []);
      children.get(c.a).push({ body: c.b, rod: c });
    } else if (aIsBody && !bIsBody) {
      if (parentOf.has(c.a)) return null;
      parentOf.set(c.a, c.b);
      if (!children.has(c.b)) children.set(c.b, []);
      children.get(c.b).push({ body: c.a, rod: c });
    } else {
      return null; // 锚点之间的杆没有运动学意义
    }
  }
  // 每个刚体都必须能追溯到某个锚点
  for (const b of parsed.bodies) {
    let cur = b.name;
    const seen = new Set();
    while (parsed.bodies.some(x => x.name === cur)) {
      if (seen.has(cur)) return null;
      seen.add(cur);
      cur = parentOf.get(cur);
      if (cur === undefined) return null;
    }
  }
  return { parentOf, children };
}

export function buildMechanicalModel(parsed) {
  const bodies = parsed.bodies;
  const n2 = bodies.length * 2; // 世界坐标自由度
  const indexOf = new Map(bodies.map((b, i) => [b.name, i * 2]));
  const anchorPos = new Map();

  function anchorEnv(t = 0) {
    const env = { t };
    for (const [name, pos] of anchorPos) {
      env[`${name}.x`] = evalAst(pos[0], env);
      env[`${name}.y`] = evalAst(pos[1], env);
    }
    return env;
  }

  // 锚点表达式只允许常量与 t
  for (const a of parsed.anchors) {
    anchorPos.set(a.name, a.pos);
  }

  function buildEnv(q, v, t) {
    const env = { t };
    bodies.forEach((b, i) => {
      env[`${b.name}.x`] = q[i * 2];
      env[`${b.name}.y`] = q[i * 2 + 1];
      env[`${b.name}.vx`] = v[i * 2];
      env[`${b.name}.vy`] = v[i * 2 + 1];
    });
    for (const [name, pos] of anchorPos) {
      env[`${name}.x`] = evalAst(pos[0], { t });
      env[`${name}.y`] = evalAst(pos[1], { t });
    }
    return env;
  }

  // 恒定质量阵
  const M = matZeros(n2, n2);
  bodies.forEach((b, i) => {
    M[i * 2][i * 2] = b.mass;
    M[i * 2 + 1][i * 2 + 1] = b.mass;
  });

  // 初始状态：表达式在 t=0 的常量环境求值
  function initialWorld() {
    const q = zeros(n2);
    const v = zeros(n2);
    const env0 = anchorEnv(0);
    bodies.forEach((b, i) => {
      q[i * 2] = evalAst(b.q0[0], env0);
      q[i * 2 + 1] = evalAst(b.q0[1], env0);
      v[i * 2] = evalAst(b.v0[0], env0);
      v[i * 2 + 1] = evalAst(b.v0[1], env0);
    });
    return { q, v };
  }

  function endpointPos(name, q, t) {
    if (indexOf.has(name)) {
      const i = indexOf.get(name);
      return [q[i], q[i + 1]];
    }
    const pos = anchorPos.get(name);
    return [evalAst(pos[0], { t }), evalAst(pos[1], { t })];
  }

  // 外力（不含重力保守项）
  function externalForce(q, v, t) {
    const F = zeros(n2);
    const env = buildEnv(q, v, t);
    for (const f of parsed.forces) {
      const i = indexOf.get(f.body);
      F[i] += evalAst(f.fx, env);
      F[i + 1] += evalAst(f.fy, env);
    }
    return F;
  }

  // 总力：外力 + 重力（y 向上，重力加速度取负）
  function totalForce(q, v, t) {
    const F = externalForce(q, v, t);
    if (parsed.gravity !== null) {
      const g = parsed.gravity;
      bodies.forEach((b, i) => {
        F[i * 2 + 1] -= b.mass * g;
      });
    }
    return F;
  }

  // 完整约束 Φ_k = |ra-rb|^2 - r^2
  function phi(q, t = 0) {
    return parsed.constraints.map(c => {
      const ra = endpointPos(c.a, q, t);
      const rb = endpointPos(c.b, q, t);
      const dx = ra[0] - rb[0];
      const dy = ra[1] - rb[1];
      return dx * dx + dy * dy - c.radius * c.radius;
    });
  }

  // 雅可比 J（nc × n2），锚点端不计导数
  function jacobian(q, t = 0) {
    const J = matZeros(parsed.constraints.length, n2);
    parsed.constraints.forEach((c, k) => {
      const ra = endpointPos(c.a, q, t);
      const rb = endpointPos(c.b, q, t);
      const dx = ra[0] - rb[0];
      const dy = ra[1] - rb[1];
      if (indexOf.has(c.a)) {
        const i = indexOf.get(c.a);
        J[k][i] += 2 * dx;
        J[k][i + 1] += 2 * dy;
      }
      if (indexOf.has(c.b)) {
        const i = indexOf.get(c.b);
        J[k][i] -= 2 * dx;
        J[k][i + 1] -= 2 * dy;
      }
    });
    return J;
  }

  // 能量：显式表达式优先，否则保守模型取 T+V（重力势 V=mgy）
  function kinetic(q, v) {
    let T = 0;
    bodies.forEach((b, i) => {
      T += 0.5 * b.mass * (v[i * 2] ** 2 + v[i * 2 + 1] ** 2);
    });
    return T;
  }
  function potential(q) {
    if (parsed.gravity === null) return 0;
    let V = 0;
    bodies.forEach((b, i) => {
      V += b.mass * parsed.gravity * q[i * 2 + 1];
    });
    return V;
  }
  function energy(q, v, t = 0) {
    if (parsed.energyExpr) {
      return evalAst(parsed.energyExpr, buildEnv(q, v, t));
    }
    return kinetic(q, v) + potential(q);
  }

  // 外功率 P = F_ext·v；外功由积分器按步梯形累加
  function externalPower(q, v, t) {
    return vdot(externalForce(q, v, t), v);
  }

  // ---- 受约束（角度）坐标：仅对杆链树可用 ----
  const tree = analyzeTree(parsed);
  let angleRoute = null;
  if (tree) {
    // 每个刚体对应一个关节角；按父到根的顺序排列
    const ordered = [];
    const visit = (nodeName) => {
      const kids = tree.children.get(nodeName) ?? [];
      for (const k of kids) {
        ordered.push({ body: k.body, parent: nodeName, rod: k.rod });
        visit(k.body);
      }
    };
    for (const a of parsed.anchors) visit(a.name);

    angleRoute = {
      dim: ordered.length,
      ordered,
      // 正运动学：θ/ω -> 世界 q/v，并返回运动学雅可比 G（v=Gω）与偏差 γ
      toWorld(theta, omega, t = 0) {
        const q = zeros(n2);
        const v = zeros(n2);
        const G = matZeros(n2, ordered.length);
        const worldOf = new Map();
        const velOf = new Map();
        ordered.forEach((seg, j) => {
          const L = seg.rod.radius;
          const parentPos = seg.parent === null ? null : worldOf.get(seg.parent)
            ?? (anchorPos.has(seg.parent)
              ? [evalAst(anchorPos.get(seg.parent)[0], { t }), evalAst(anchorPos.get(seg.parent)[1], { t })]
              : null);
          const cx = parentPos[0];
          const cy = parentPos[1];
          const x = cx + L * Math.cos(theta[j]);
          const y = cy + L * Math.sin(theta[j]);
          const bi = indexOf.get(seg.body);
          q[bi] = x;
          q[bi + 1] = y;
          worldOf.set(seg.body, [x, y]);
          // v = 对所有祖先角求和 L(-sin θ, cos θ) ω
          let vx = 0;
          let vy = 0;
          for (let a = 0; a <= j; a++) {
            const La = ordered[a].rod.radius;
            const gx = -La * Math.sin(theta[a]);
            const gy = La * Math.cos(theta[a]);
            G[bi][a] = gx;
            G[bi + 1][a] = gy;
            vx += gx * omega[a];
            vy += gy * omega[a];
          }
          v[bi] = vx;
          v[bi + 1] = vy;
          velOf.set(seg.body, [vx, vy]);
        });
        // γ = dG/dt · ω，用中心差分估计（运动学光滑，代价低且通用）
        const h = 1e-6;
        const gamma = zeros(n2);
        const gp = worldFromTheta(theta.map((x, k) => x + h * omega[k]));
        const gm = worldFromTheta(theta.map((x, k) => x - h * omega[k]));
        for (let i = 0; i < n2; i++) {
          gamma[i] = (matVec(gp.G, omega)[i] - matVec(gm.G, omega)[i]) / (2 * h);
        }
        return { q, v, G, gamma };

        function worldFromTheta(th) {
          const w = zeros(n2);
          const G2 = matZeros(n2, ordered.length);
          const pos = new Map();
          ordered.forEach((seg, j) => {
            const L = seg.rod.radius;
            const pp = pos.has(seg.parent)
              ? pos.get(seg.parent)
              : [evalAst(anchorPos.get(seg.parent)[0], { t }), evalAst(anchorPos.get(seg.parent)[1], { t })];
            const x = pp[0] + L * Math.cos(th[j]);
            const y = pp[1] + L * Math.sin(th[j]);
            const bi = indexOf.get(seg.body);
            w[bi] = x;
            w[bi + 1] = y;
            pos.set(seg.body, [x, y]);
            for (let a = 0; a <= j; a++) {
              const La = ordered[a].rod.radius;
              G2[bi][a] = -La * Math.sin(th[a]);
              G2[bi + 1][a] = La * Math.cos(th[a]);
            }
          });
          return { q: w, G: G2 };
        }
      },
      // 由世界初始 q 反解 θ（atan2 链），初始 ω 由最小二乘 G ω = v 给出
      fromWorld(q0, v0) {
        const theta = new Array(ordered.length);
        const pos = new Map();
        ordered.forEach((seg, j) => {
          const pp = pos.has(seg.parent)
            ? pos.get(seg.parent)
            : [evalAst(anchorPos.get(seg.parent)[0], { t: 0 }), evalAst(anchorPos.get(seg.parent)[1], { t: 0 })];
          const bi = indexOf.get(seg.body);
          const ang = Math.atan2(q0[bi + 1] - pp[1], q0[bi] - pp[0]);
          theta[j] = ang;
          pos.set(seg.body, [q0[bi], q0[bi + 1]]);
        });
        const { G } = angleRoute.toWorld(theta, new Array(ordered.length).fill(0));
        // G 列满秩（链长独立），正规方程求解 ω
        const GT = transpose(G);
        const A = matZeros(ordered.length, ordered.length);
        for (let i = 0; i < ordered.length; i++) {
          for (let j = 0; j < ordered.length; j++) {
            let s = 0;
            for (let k = 0; k < n2; k++) s += GT[i][k] * G[k][j];
            A[i][j] = s;
          }
        }
        const b = new Array(ordered.length).fill(0);
        for (let i = 0; i < ordered.length; i++) {
          let s = 0;
          for (let k = 0; k < n2; k++) s += GT[i][k] * v0[k];
          b[i] = s;
        }
        const omega = solveSPD(A, b);
        return { theta, omega };
      },
    };
  }

  return {
    id: parsed.id,
    parsed,
    n: n2,
    bodyCount: bodies.length,
    constraintCount: parsed.constraints.length,
    bodies,
    indexOf,
    M,
    initialWorld,
    totalForce,
    externalForce,
    phi,
    jacobian,
    energy,
    kinetic,
    potential,
    externalPower,
    angleRoute,
    labels: bodies.flatMap(b => [`${b.name}.x`, `${b.name}.y`]),
  };
}
