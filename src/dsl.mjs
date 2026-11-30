// 运动规约语言解析器。
// 源义按分号分句，支持：
//   model <id>;
//   body <name> mass <m> at (x,y) with velocity (vx,vy);
//   anchor <name> at (x,y);
//   rod radius <r> between <a> and <b>;            完整约束 |a-b|^2-r^2=0
//   gravity <g>;                                    保守体积力（y 向上，取 (0,-mg)）
//   force <name> on <body> vector (expr,expr);      外动力项
//   work none | work external;                      外功声明
//   energy <expr>;                                  可选的显式能量表达式
//   angle-coord <body> ...;                         声明可走受约束坐标路线
//   observe norm(p)=r and dot(p,p.velocity)=0;      几何与切向观察
//   bound geometry|tangency|phase-error <= x;
//   bound energy-drift <= x over n steps;
// 注释自 # 起到行尾。

function tokenize(source) {
  const tokens = [];
  const re = /[A-Za-z_][A-Za-z0-9_.-]*|<=|>=|[-+]?[0-9]*\.?[0-9]+(?:[eE][-+]?[0-9]+)?|[(),;=+\-*/^]/g;
  let m;
  while ((m = re.exec(source)) !== null) {
    tokens.push(m[0]);
  }
  return tokens;
}

// 去掉注释与空白后按分号切句。
function splitStatements(source) {
  const clean = source
    .split('\n')
    .map(line => {
      const i = line.indexOf('#');
      return i === -1 ? line : line.slice(0, i);
    })
    .join('\n');
  return clean.split(';').map(s => s.trim()).filter(s => s.length > 0);
}

// ---- 表达式：递归下降，生成 AST ----
function parseExprTokens(tokens) {
  let pos = 0;
  const peek = () => tokens[pos];
  const eat = (v) => {
    if (tokens[pos] !== v) throw new Error(`表达式缺少 '${v}'，实际见到 '${tokens[pos] ?? '结尾'}'`);
    pos++;
  };
  // expr := term (('+'|'-') term)*
  function expr() {
    let node = term();
    while (peek() === '+' || peek() === '-') {
      const op = tokens[pos++];
      node = { type: 'bin', op, left: node, right: term() };
    }
    return node;
  }
  function term() {
    let node = factor();
    while (peek() === '*' || peek() === '/') {
      const op = tokens[pos++];
      node = { type: 'bin', op, left: node, right: factor() };
    }
    return node;
  }
  function factor() {
    if (peek() === '-') {
      pos++;
      return { type: 'neg', arg: factor() };
    }
    if (peek() === '(') {
      eat('(');
      const node = expr();
      eat(')');
      return node;
    }
    const t = tokens[pos++];
    if (t === undefined) throw new Error('表达式意外结尾');
    if (/^[-+]?[0-9]*\.?[0-9]+(?:[eE][-+]?[0-9]+)?$/.test(t)) return { type: 'num', value: Number(t) };
    if (/^[A-Za-z_][A-Za-z0-9_.-]*$/.test(t)) return { type: 'ref', path: t };
    throw new Error(`无法识别的表达式记号 '${t}'`);
  }
  const ast = expr();
  if (pos !== tokens.length) throw new Error(`表达式尾部存在多余记号 '${tokens[pos]}'`);
  return ast;
}

function evalAst(ast, env) {
  switch (ast.type) {
    case 'num':
      return ast.value;
    case 'ref':
      if (!(ast.path in env)) throw new Error(`表达式引用了未知量 '${ast.path}'`);
      return env[ast.path];
    case 'neg':
      return -evalAst(ast.arg, env);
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
    default:
      throw new Error('未知表达式节点');
  }
}

export function compileExpression(source) {
  const tokens = tokenize(source);
  const ast = parseExprTokens(tokens);
  return {
    ast,
    eval: env => evalAst(ast, env),
  };
}

// 把一行句中的表达式片段（可能含括号逗号）切出来。
function parseVector(tokens, start) {
  // 从 '(' 起取到配对 ')'，拆成两个逗号分隔表达式
  if (tokens[start] !== '(') throw new Error(`期望 '('，见到 '${tokens[start]}'`);
  let depth = 0;
  let end = start;
  do {
    if (tokens[end] === '(') depth++;
    if (tokens[end] === ')') depth--;
    end++;
  } while (depth > 0 && end < tokens.length);
  const inner = tokens.slice(start + 1, end - 1);
  const comma = inner.indexOf(',');
  if (comma === -1) throw new Error('向量需要两个逗号分隔的表达式');
  const a = parseExprTokens(inner.slice(0, comma));
  const b = parseExprTokens(inner.slice(comma + 1));
  return { asts: [a, b], next: end };
}

function expectIdent(tokens, pos, what) {
  const t = tokens[pos];
  if (!t || !/^[A-Za-z_][A-Za-z0-9_.-]*$/.test(t)) throw new Error(`期望${what}，见到 '${t ?? '结尾'}'`);
  return t;
}

export function parseProgram(source) {
  const model = {
    id: 'unnamed',
    dimension: 2,
    bodies: [],
    anchors: [],
    constraints: [],
    gravity: null,
    forces: [],
    work: null,
    energyExpr: null,
    angleBodies: [],
    observes: [],
    bounds: {},
  };
  const bodyNames = new Set();
  const anchorNames = new Set();

  for (const stmt of splitStatements(source)) {
    const t = tokenize(stmt);
    const head = t[0];
    switch (head) {
      case 'model':
        model.id = expectIdent(t, 1, '模型标识');
        break;
      case 'body': {
        const name = expectIdent(t, 1, '刚体名');
        if (t[2] !== 'mass') throw new Error('body 声明缺少 mass');
        const mass = Number(t[3]);
        if (!(mass > 0)) throw new Error(`body ${name} 质量必须为正`);
        const at = t.indexOf('at');
        const { asts: posA, next } = parseVector(t, at + 1);
        if (t[next] !== 'with' || t[next + 1] !== 'velocity') throw new Error('body 声明缺少 with velocity');
        const { asts: velA } = parseVector(t, next + 2);
        model.bodies.push({ name, mass, q0: posA, v0: velA });
        bodyNames.add(name);
        break;
      }
      case 'anchor': {
        const name = expectIdent(t, 1, '锚点名');
        const at = t.indexOf('at');
        const { asts } = parseVector(t, at + 1);
        model.anchors.push({ name, pos: asts });
        anchorNames.add(name);
        break;
      }
      case 'rod': {
        const ri = t.indexOf('radius');
        const radius = Number(t[ri + 1]);
        if (!(radius > 0)) throw new Error('rod 半径必须为正');
        const bi = t.indexOf('between');
        const a = expectIdent(t, bi + 1, '约束端点');
        if (t[bi + 2] !== 'and') throw new Error('约束声明缺少 and');
        const b = expectIdent(t, bi + 3, '约束端点');
        model.constraints.push({ type: 'rod', radius, a, b });
        break;
      }
      case 'gravity':
        model.gravity = Number(t[1]);
        break;
      case 'force': {
        const name = expectIdent(t, 1, '力名');
        const on = t.indexOf('on');
        const body = expectIdent(t, on + 1, '受力刚体');
        if (!bodyNames.has(body)) throw new Error(`力 ${name} 作用于未知刚体 ${body}`);
        const vi = t.indexOf('vector');
        const { asts } = parseVector(t, vi + 1);
        model.forces.push({ name, body, fx: asts[0], fy: asts[1] });
        break;
      }
      case 'work':
        if (t[1] === 'none') model.work = { kind: 'none' };
        else if (t[1] === 'external') model.work = { kind: 'external' };
        else throw new Error('work 只支持 none 或 external');
        break;
      case 'energy':
        model.energyExpr = parseExprTokens(t.slice(1));
        break;
      case 'angle-coord': {
        for (let i = 1; i < t.length; i++) {
          const name = t[i];
          if (/^[A-Za-z_][A-Za-z0-9_.-]*$/.test(name)) model.angleBodies.push(name);
        }
        break;
      }
      case 'observe': {
        // 接受 observe ... and ... 的两段，原样保留并做轻量结构校验
        const text = stmt.replace(/^observe\s+/, '');
        for (const part of text.split(/\s+and\s+/)) {
          const normMatch = part.match(/^norm\(([A-Za-z_][\w.]*)\)\s*=\s*([-+0-9.eE]+)$/);
          const dotMatch = part.match(/^dot\(([A-Za-z_][\w.]*)\s*,\s*([A-Za-z_][\w.]*)\)\s*=\s*([-+0-9.eE]+)$/);
          if (normMatch) {
            model.observes.push({ kind: 'norm', target: normMatch[1], value: Number(normMatch[2]) });
          } else if (dotMatch) {
            model.observes.push({ kind: 'dot', a: dotMatch[1], b: dotMatch[2], value: Number(dotMatch[3]) });
          } else {
            throw new Error(`无法理解的 observe 条目：${part}`);
          }
        }
        break;
      }
      case 'bound': {
        const le = t.indexOf('<=');
        if (le === -1) throw new Error('bound 声明缺少 <=');
        const kind = t.slice(1, le).join('-');
        const value = Number(t[le + 1]);
        if (!Number.isFinite(value)) throw new Error('bound 阈值不是数');
        if (kind === 'energy-drift') {
          const over = t.indexOf('over');
          const steps = Number(t[over + 1]);
          if (!(steps > 0)) throw new Error('energy-drift 界需要正的 over 步数');
          model.bounds.drift = { value, steps };
        } else if (kind === 'geometry') {
          model.bounds.geometry = value;
        } else if (kind === 'tangency') {
          model.bounds.tangency = value;
        } else if (kind === 'phase-error') {
          model.bounds.phaseError = value;
        } else {
          throw new Error(`未知 bound 种类：${kind}`);
        }
        break;
      }
      default:
        throw new Error(`无法识别的语句：${stmt}`);
    }
  }

  // 引用完整性；origin 是隐式原点 (0,0)，无需显式 anchor 声明（兼容交换约定）
  if (!anchorNames.has('origin') && !bodyNames.has('origin')) {
    model.anchors.push({
      name: 'origin',
      pos: [{ type: 'num', value: 0 }, { type: 'num', value: 0 }],
      implicit: true,
    });
    anchorNames.add('origin');
  }
  const known = new Set([...bodyNames, ...anchorNames]);
  for (const c of model.constraints) {
    if (!known.has(c.a) || !known.has(c.b)) throw new Error(`杆约束引用了未知端点：${c.a} / ${c.b}`);
  }
  if (model.work === null) model.work = { kind: 'none' };
  if (model.bodies.length === 0) throw new Error('模型至少需要一个 body');
  return model;
}
