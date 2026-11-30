// 外部有限机械模型导入：支持同结构 DSL 文本、JSON 规约或 JS 适配模块。
// 导入的资料视为不可信数据：只从指定路径加载、做结构校验，
// 不把资料目录加入解析路径，也不在其中执行 npm 安装等动作。
import { readFile } from 'node:fs/promises';
import { pathToFileURL } from 'node:url';
import { isAbsolute, resolve } from 'node:path';
import { parseProgram } from './dsl.mjs';
import { buildMechanicalModel } from './model.mjs';

const REQUIRED_BODY = ['name', 'mass', 'q0', 'v0'];

export function validateParsedModel(parsed) {
  const errors = [];
  if (!parsed.bodies.length) errors.push('模型缺少 body');
  const names = new Set();
  for (const b of parsed.bodies) {
    for (const k of REQUIRED_BODY) if (!(k in b)) errors.push(`body ${b.name ?? '?'} 缺少字段 ${k}`);
    if (names.has(b.name)) errors.push(`body 重名：${b.name}`);
    names.add(b.name);
    if (!(b.mass > 0)) errors.push(`body ${b.name} 质量必须为正`);
    if (b.q0?.length !== 2 || b.v0?.length !== 2) errors.push(`body ${b.name} 坐标必须是二维`);
  }
  for (const c of parsed.constraints) {
    if (c.type !== 'rod') errors.push(`暂不支持的约束类型：${c.type}`);
    if (!(c.radius > 0)) errors.push('杆半径必须为正');
    if (!names.has(c.a) && !parsed.anchors.some(a => a.name === c.a)) {
      errors.push(`约束端点未知：${c.a}`);
    }
    if (!names.has(c.b) && !parsed.anchors.some(a => a.name === c.b)) {
      errors.push(`约束端点未知：${c.b}`);
    }
  }
  if (errors.length) {
    const err = new Error('模型校验失败：\n - ' + errors.join('\n - '));
    err.code = 'MODEL_INVALID';
    throw err;
  }
  return true;
}

export async function importModel(targetPath) {
  const abs = isAbsolute(targetPath) ? targetPath : resolve(targetPath);
  const lower = abs.toLowerCase();
  if (lower.endsWith('.txt') || lower.endsWith('.dsl')) {
    const source = await readFile(abs, 'utf8');
    const parsed = parseProgram(source);
    validateParsedModel(parsed);
    return { model: buildMechanicalModel(parsed), kind: 'dsl', source };
  }
  if (lower.endsWith('.json')) {
    const raw = JSON.parse(await readFile(abs, 'utf8'));
    const parsed = normalizeJsonSpec(raw);
    validateParsedModel(parsed);
    return { model: buildMechanicalModel(parsed), kind: 'json', source: JSON.stringify(raw) };
  }
  if (lower.endsWith('.mjs') || lower.endsWith('.js')) {
    // 仅按绝对 file URL 加载，资料目录不会进入脚本解析路径
    const mod = await import(pathToFileURL(abs).href);
    if (typeof mod.toParsed !== 'function') {
      throw new Error('JS 模型模块必须导出 toParsed() 返回规约对象');
    }
    const parsed = mod.toParsed();
    validateParsedModel(parsed);
    return { model: buildMechanicalModel(parsed), kind: 'js', source: null };
  }
  throw new Error('不支持的模型文件类型（.txt/.dsl/.json/.mjs）：' + abs);
}

// JSON 规约是 DSL 的结构化等价物，复用同一条 buildMechanicalModel 管道。
function normalizeJsonSpec(raw) {
  const parsed = {
    id: raw.id ?? 'imported',
    dimension: 2,
    bodies: [],
    anchors: [],
    constraints: [],
    gravity: raw.gravity ?? null,
    forces: [],
    work: raw.work ?? { kind: 'none' },
    energyExpr: null,
    angleBodies: [],
    observes: raw.observes ?? [],
    bounds: raw.bounds ?? {},
  };
  for (const b of raw.bodies ?? []) {
    parsed.bodies.push({
      name: b.name,
      mass: b.mass,
      q0: b.q0.map(literalAst),
      v0: b.v0.map(literalAst),
    });
  }
  for (const a of raw.anchors ?? []) {
    parsed.anchors.push({ name: a.name, pos: a.pos.map(literalAst) });
  }
  for (const c of raw.constraints ?? []) {
    parsed.constraints.push({ type: 'rod', radius: c.radius, a: c.a, b: c.b });
  }
  return parsed;
}

function literalAst(x) {
  if (typeof x !== 'number' || !Number.isFinite(x)) {
    throw new Error('JSON 规约中的坐标只接受有限数');
  }
  return { type: 'num', value: x };
}
