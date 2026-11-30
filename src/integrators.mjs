// 数值积分过程集合。每个过程暴露：
//   id / label / needsAngle / step(model, state, dt, opts) -> { q, v, info }
// info.corrections 记录本步真正采用的位置/速度校正量与拉格朗日乘子，
// 供设备报告与工程师审计；任何过程都不允许隐式“静默修正”。
import {
  solveKKT, solveSPD, solveLinear, matVec, transpose, vnorm, vsub, vadd, vscale,
  matZeros, zeros,
} from './linalg.mjs';

const DEFAULT_TOL = 1e-12;
const DEFAULT_ITERS = 25;

function solveAcceleration(model, q, v, t, dt, baumgarte) {
  // 受约束加速度方程：
  //   M a - J^T λ = F
  //   J a       = -(Jdot v) - 2α Jv - β² Φ   （Baumgarte；后两项为零时是纯指标-1形式）
  const M = model.M;
  const J = model.jacobian(q, t);
  const F = model.totalForce(q, v, t);
  const phi = model.phi(q, t);
  const Jv = matVec(J, v);
  // Jdot v：用 |v|² 型恒等式。对杆约束 Φ=|d|²-r²，有 (Jdot v)_k = 2|vd|²
  const gamma = model.parsed.constraints.map((c, k) => {
    const ia = model.indexOf.get(c.a);
    const ib = model.indexOf.get(c.b);
    const va = ia === undefined ? [0, 0] : [v[ia], v[ia + 1]];
    const vb = ib === undefined ? [0, 0] : [v[ib], v[ib + 1]];
    const dvx = va[0] - vb[0];
    const dvy = va[1] - vb[1];
    let g = 2 * (dvx * dvx + dvy * dvy);
    if (baumgarte) {
      const alpha = 2 / dt;
      const beta2 = 1 / (dt * dt);
      g += 2 * alpha * Jv[k] + beta2 * phi[k];
    }
    return -g;
  });
  // 方程写成 KKT 形式（solveLinear 直接解一般线性方程组）：
  //   M a - J^T λ = F ;  J a = γ
  const n = model.n;
  const K = matZeros(n + J.length, n + J.length);
  const rhs = new Array(n + J.length);
  for (let i = 0; i < n; i++) {
    for (let j = 0; j < n; j++) K[i][j] = M[i][j];
    rhs[i] = F[i];
  }
  const JT = transpose(J);
  for (let i = 0; i < n; i++) for (let k = 0; k < J.length; k++) K[i][n + k] = -JT[i][k];
  for (let k = 0; k < J.length; k++) {
    for (let j = 0; j < n; j++) K[n + k][j] = J[k][j];
    rhs[n + k] = gamma[k];
  }
  const { x } = solveLinear(K, rhs);
  return { a: x.slice(0, n), lambda: x.slice(n), J, phi, Jv };
}

// ---- 1. 无约束显式欧拉：直接暴露杆长漂移 ----
export const eulerFree = {
  id: 'euler-free',
  label: '显式欧拉（无约束校正，漂移对照）',
  needsAngle: false,
  step(model, state, dt) {
    const { q, v, t } = state;
    const F = model.totalForce(q, v, t);
    const a = matVec(invM(model), F);
    const q2 = vadd(q, vscale(v, dt));
    const v2 = vadd(v, vscale(a, dt));
    return {
      q: q2, v: v2,
      info: {
        method: this.id,
        corrections: { positionNorm: 0, velocityNorm: 0, iterations: 0, lambda: [] },
        predicted: { q: q2, v: v2 },
      },
    };
  },
};

// ---- 2. Baumgarte 稳定的指标-1 DAE + 显式欧拉 ----
export const baumgarte = {
  id: 'baumgarte',
  label: 'Baumgarte 稳定（指标-1，显式欧拉）',
  needsAngle: false,
  step(model, state, dt) {
    const { q, v, t } = state;
    const { a, lambda } = solveAcceleration(model, q, v, t, dt, true);
    const q2 = vadd(q, vscale(v, dt));
    const v2 = vadd(v, vscale(a, dt));
    return {
      q: q2, v: v2,
      info: {
        method: this.id,
        corrections: { positionNorm: 0, velocityNorm: 0, iterations: 0, lambda },
        predicted: { q: q2, v: v2 },
      },
    };
  },
};

function invM(model) {
  const n = model.n;
  const inv = matZeros(n, n);
  for (let i = 0; i < n; i += 2) {
    inv[i][i] = 1 / model.M[i][i];
    inv[i + 1][i + 1] = 1 / model.M[i + 1][i + 1];
  }
  return inv;
}

// ---- 3a. RATTLE（Anderson 1983）：约束力进入 kick 步内部的辛二阶格式 ----
// 位置步（λ 为位置乘子，旧点雅可比 J0=J(q)）：
//   q' = q + dt v + (dt²/2) M⁻¹ (F(q) - J0^T λ)，  Φ(q') = 0
// 速度步（μ 为速度乘子，新点雅可比 J1=J(q')）：
//   v' = v + (dt/2) M⁻¹ (F(q) - J0^T λ + F(q') - J1^T μ)
//   J1 v' = 0
// 事后投影会把阶数降到一；乘子入步、且位置/速度乘子分别绑定新旧点，才能保持二阶与辛结构。
export const rattle = {
  id: 'rattle',
  label: 'RATTLE（速度 Verlet + 全局耦合 KKT 投影）',
  needsAngle: false,
  step(model, state, dt, opts = {}) {
    const tol = opts.tolerance ?? DEFAULT_TOL;
    const maxIters = opts.maxIterations ?? DEFAULT_ITERS;
    const { q, v, t } = state;
    const t2 = t + dt;
    const n = model.n;
    const m = model.constraintCount;
    const Minv = invM(model);
    const F1 = model.totalForce(q, v, t);
    const J0 = model.jacobian(q, t);
    const J0T = transpose(J0);
    const cPos = 0.5 * dt * dt;
    // 无约束预测位置 qBase = q + dt v + (dt²/2) M⁻¹ F(q)
    const qBase = vadd(q, vadd(vscale(v, dt), vscale(matVec(Minv, F1), cPos)));
    const qPred = qBase.slice();

    // 位置步分两层，兼顾稳健性与 RATTLE 的辛结构：
    //  (1) 全耦合 Gauss-Newton KKT 投影把 qBase 拉到约束面（对任意初始距离稳定，
    //      一次性解全部约束，绝不逐条校正）；
    //  (2) 在收敛点 q' 处按 RATTLE 定义 q'-qBase = -c M⁻¹ J0^T λ，
    //      以旧点雅可比 J0 反解动力学乘子 λ（最小二乘意义，残差仅为机器精度）。
    let qNew = qBase.slice();
    let posIters = 0;
    let posResidual = Infinity;
    for (; posIters < maxIters; posIters++) {
      const phiV = model.phi(qNew, t2);
      posResidual = Math.max(0, ...phiV.map(x => Math.abs(x)));
      if (posResidual <= tol) break;
      const J = model.jacobian(qNew, t2);
      const { dx, singular } = solveKKT(model.M, J, zeros(n), vscale(phiV, -1));
      if (singular) {
        const err = new Error('RATTLE 位置 KKT 奇异，约束可能冗余或不相容');
        err.code = 'SINGULAR_KKT';
        throw err;
      }
      qNew = vadd(qNew, dx);
    }
    if (posResidual > tol) {
      const err = new Error(`RATTLE 位置步在 ${maxIters} 次迭代后未收敛，残差 ${posResidual}`);
      err.code = 'PROJECTION_DIVERGE';
      throw err;
    }
    // 旧点雅可比 J0 下反解 λ：J0 M⁻¹ J0^T λ = -(1/c) J0 (qNew-qBase)
    const deltaQ = vsub(qNew, qBase);
    const SL = matZeros(m, m);
    for (let a = 0; a < m; a++) {
      for (let b = 0; b < m; b++) {
        let s = 0;
        for (let i = 0; i < n; i++) s += J0[a][i] * Minv[i][i] * J0T[i][b];
        SL[a][b] = s;
      }
    }
    const rhsLam = J0.map(row => {
      let s = 0;
      for (let i = 0; i < n; i++) s += (row[i] * deltaQ[i]) / cPos;
      return -s;
    });
    const { x: lambdaP } = solveLinear(SL, rhsLam);

    // 第一个半步速度：v + (dt/2) M⁻¹ (F1 - J0^T λ)
    const vHalf = vadd(
      v,
      vscale(matVec(Minv, vadd(F1, vscale(matVec(J0T, lambdaP), -1))), 0.5 * dt),
    );
    const F2 = model.totalForce(qNew, vHalf, t2);
    const J1 = model.jacobian(qNew, t2);
    const J1T = transpose(J1);

    // 速度乘子 μ：先构造不含 μ 的 v~，再解 J1 M⁻¹ J1^T μ = (2/dt) J1 v~
    const vTilde = vadd(vHalf, vscale(matVec(Minv, F2), 0.5 * dt));
    const Sv = matZeros(m, m);
    for (let a = 0; a < m; a++) {
      for (let b = 0; b < m; b++) {
        let s = 0;
        for (let i = 0; i < n; i++) s += J1[a][i] * Minv[i][i] * J1T[i][b];
        Sv[a][b] = s;
      }
    }
    const rhs = matVec(J1, vTilde).map(x => (2 / dt) * x);
    const { x: mu, singular: vSingular } = solveLinear(Sv, rhs);
    if (vSingular) {
      const err = new Error('RATTLE 速度乘子方程奇异');
      err.code = 'SINGULAR_KKT';
      throw err;
    }
    // v' = v~ - (dt/2) M⁻¹ J1^T μ
    const dv = J1T.map((row, i) =>
      -0.5 * dt * Minv[i][i] * row.reduce((s, J1ik, k) => s + J1ik * mu[k], 0));
    const vNew = vadd(vTilde, dv);

    return {
      q: qNew, v: vNew,
      info: {
        method: this.id,
        corrections: {
          positionNorm: vnorm(vsub(qNew, qPred)),
          velocityNorm: vnorm(dv),
          iterations: posIters + 1,
          lambda: lambdaP,
          velocityLambda: mu,
          positionResidual: posResidual,
          tangencyResidual: vmaxAbs(matVec(J1, vNew)),
        },
        predicted: { q: qPred, v: vTilde },
      },
    };
  },
};

function vmaxAbs(a) {
  let m = 0;
  for (const x of a) m = Math.max(m, Math.abs(x));
  return m;
}

// ---- 3b. 逐约束独立校正（仅对照用：不能作为耦合模型成立的证据）----
// 每轮按顺序对每条杆单独投影，再对速度做同样的逐条切向剔除。
export const sequential = {
  id: 'sequential-correction',
  label: '逐约束独立校正（对照过程，无耦合保证）',
  needsAngle: false,
  step(model, state, dt, opts = {}) {
    const tol = opts.tolerance ?? DEFAULT_TOL;
    const maxSweeps = opts.maxIterations ?? DEFAULT_ITERS * 4;
    const { q, v, t } = state;
    const t2 = t + dt;
    const Minv = invM(model);
    const F1 = model.totalForce(q, v, t);
    let qNew = vadd(q, vadd(vscale(v, dt), vscale(matVec(Minv, F1), 0.5 * dt * dt)));
    const qPred = qNew.slice();

    let sweeps = 0;
    let posResidual = Infinity;
    for (; sweeps < maxSweeps; sweeps++) {
      posResidual = vmaxAbs(model.phi(qNew, t2));
      if (posResidual <= tol) break;
      for (let k = 0; k < model.constraintCount; k++) {
        const c = model.parsed.constraints[k];
        const ia = model.indexOf.get(c.a);
        const ib = model.indexOf.get(c.b);
        const pa = ia === undefined ? anchorPoint(model, c.a, t2) : [qNew[ia], qNew[ia + 1]];
        const pb = ib === undefined ? anchorPoint(model, c.b, t2) : [qNew[ib], qNew[ib + 1]];
        const dx = pa[0] - pb[0];
        const dy = pa[1] - pb[1];
        const d2 = dx * dx + dy * dy;
        const target = c.radius * c.radius;
        const grad = [];
        const ids = [];
        if (ia !== undefined) { grad.push(2 * dx, 2 * dy); ids.push(ia, ia + 1); }
        if (ib !== undefined) { grad.push(-2 * dx, -2 * dy); ids.push(ib, ib + 1); }
        const w = grad.reduce((s, g, j) => s + g * g * Minv[ids[j]][ids[j]], 0);
        const lam = (target - d2) / w; // 使 |d|²→r² 的一维牛顿步
        for (let j = 0; j < ids.length; j++) {
          qNew[ids[j]] += Minv[ids[j]][ids[j]] * grad[j] * lam;
        }
      }
    }
    // 速度：逐条做切向剔除
    let vNew = vadd(v, vscale(matVec(Minv, F1), dt));
    const vPred = vNew.slice();
    for (let sweep = 0; sweep < maxSweeps; sweep++) {
      const J = model.jacobian(qNew, t2);
      if (vmaxAbs(matVec(J, vNew)) <= tol) break;
      for (let k = 0; k < model.constraintCount; k++) {
        const row = J[k];
        const ids = row.map((x, i) => (x !== 0 ? i : -1)).filter(i => i >= 0);
        const jv = ids.reduce((s, i) => s + row[i] * vNew[i], 0);
        const w = ids.reduce((s, i) => s + row[i] * row[i] * Minv[i][i], 0);
        const mu = -jv / w;
        for (const i of ids) vNew[i] += Minv[i][i] * row[i] * mu;
      }
    }
    const Jf = model.jacobian(qNew, t2);
    return {
      q: qNew, v: vNew,
      info: {
        method: this.id,
        corrections: {
          positionNorm: vnorm(vsub(qNew, qPred)),
          velocityNorm: vnorm(vsub(vNew, vPred)),
          iterations: sweeps + 1,
          lambda: [],
          positionResidual: vmaxAbs(model.phi(qNew, t2)),
          tangencyResidual: vmaxAbs(matVec(Jf, vNew)),
        },
        predicted: { q: qPred, v: vPred },
      },
    };
  },
};

function anchorPoint(model, name, t) {
  const a = model.parsed.anchors.find(x => x.name === name);
  if (!a) throw new Error('未知锚点 ' + name);
  const num = ast => {
    switch (ast.type) {
      case 'num': return ast.value;
      case 'ref': if (ast.path === 't') return t; throw new Error('锚点表达式只允许 t');
      case 'neg': return -num(ast.arg);
      case 'bin': {
        const l = num(ast.left);
        const r = num(ast.right);
        return ast.op === '+' ? l + r : ast.op === '-' ? l - r : ast.op === '*' ? l * r : l / r;
      }
      default: throw new Error('未知表达式节点');
    }
  };
  return [num(a.pos[0]), num(a.pos[1])];
}

// ---- 4. 受约束坐标 RK4（仅杆链树）：在角度流形上推进，再正运动学回世界 ----
export const rk4Angle = {
  id: 'rk4-angle',
  label: '受约束坐标 RK4（角度广义坐标，流形内推进）',
  needsAngle: true,
  step(model, state, dt) {
    const route = model.angleRoute;
    if (!route) throw new Error('该模型存在闭环约束，无法自动导出角度坐标');
    const gen = state.generalized;
    if (!gen) throw new Error('rk4-angle 需要广义坐标状态（由 runner 初始化）');

    function deriv(theta, omega, t) {
      const { G, gamma } = route.toWorld(theta, omega, t);
      const { q, v } = route.toWorld(theta, omega, t);
      const F = model.totalForce(q, v, t);
      const GT = transpose(G);
      const d = route.dim;
      const Mg = matZeros(d, d);
      const fg = zeros(d);
      for (let i = 0; i < d; i++) {
        for (let j = 0; j < d; j++) {
          let s = 0;
          for (let k = 0; k < model.n; k++) s += GT[i][k] * model.M[k][k] * G[k][j];
          Mg[i][j] = s;
        }
        let s = 0;
        for (let k = 0; k < model.n; k++) s += GT[i][k] * (F[k] - model.M[k][k] * gamma[k]);
        fg[i] = s;
      }
      return { dTheta: omega, dOmega: solveSPD(Mg, fg) };
    }

    const y0 = { theta: gen.theta.slice(), omega: gen.omega.slice() };
    const k1 = deriv(y0.theta, y0.omega, state.t);
    const y1 = {
      theta: y0.theta.map((x, i) => x + 0.5 * dt * k1.dTheta[i]),
      omega: y0.omega.map((x, i) => x + 0.5 * dt * k1.dOmega[i]),
    };
    const k2 = deriv(y1.theta, y1.omega, state.t + 0.5 * dt);
    const y2 = {
      theta: y0.theta.map((x, i) => x + 0.5 * dt * k2.dTheta[i]),
      omega: y0.omega.map((x, i) => x + 0.5 * dt * k2.dOmega[i]),
    };
    const k3 = deriv(y2.theta, y2.omega, state.t + 0.5 * dt);
    const y3 = {
      theta: y0.theta.map((x, i) => x + dt * k3.dTheta[i]),
      omega: y0.omega.map((x, i) => x + dt * k3.dOmega[i]),
    };
    const k4 = deriv(y3.theta, y3.omega, state.t + dt);
    const theta = y0.theta.map((x, i) =>
      x + (dt / 6) * (k1.dTheta[i] + 2 * k2.dTheta[i] + 2 * k3.dTheta[i] + k4.dTheta[i]));
    const omega = y0.omega.map((x, i) =>
      x + (dt / 6) * (k1.dOmega[i] + 2 * k2.dOmega[i] + 2 * k3.dOmega[i] + k4.dOmega[i]));

    const world = route.toWorld(theta, omega, state.t + dt);
    const J = model.jacobian(world.q, state.t + dt);
    return {
      q: world.q,
      v: world.v,
      generalized: { theta, omega },
      info: {
        method: 'rk4-angle',
        corrections: {
          positionNorm: 0,
          velocityNorm: 0,
          iterations: 0,
          lambda: [],
          positionResidual: vmaxAbs(model.phi(world.q, state.t + dt)),
          tangencyResidual: vmaxAbs(matVec(J, world.v)),
        },
        predicted: { q: world.q.slice(), v: world.v.slice() },
      },
    };
  },
};

export const ALL_METHODS = [eulerFree, baumgarte, rattle, sequential, rk4Angle];

export function getMethod(id) {
  const m = ALL_METHODS.find(x => x.id === id);
  if (!m) throw new Error(`未知数值过程 '${id}'，可用：${ALL_METHODS.map(x => x.id).join(', ')}`);
  return m;
}
