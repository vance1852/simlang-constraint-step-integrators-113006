import test from 'node:test';
import assert from 'node:assert/strict';
import { readFile } from 'node:fs/promises';
import { parseProgram, compileExpression } from '../src/dsl.mjs';
import { buildMechanicalModel } from '../src/model.mjs';

test('DSL 解析 fixtures/program.txt 的全部语句种类', async () => {
  const source = await readFile('fixtures/program.txt', 'utf8');
  const parsed = parseProgram(source);
  assert.equal(parsed.bodies.length, 1);
  assert.equal(parsed.bodies[0].mass, 1);
  assert.equal(parsed.constraints[0].type, 'rod');
  assert.equal(parsed.constraints[0].radius, 1);
  assert.deepEqual(parsed.work, { kind: 'none' });
  assert.equal(parsed.observes.length, 2);
  assert.equal(parsed.bounds.drift.value, 0.01);
  assert.equal(parsed.bounds.drift.steps, 20);
});

test('模型文件中的连字符标识与重力/外力声明可解析', async () => {
  const parsed = parseProgram(await readFile('models/double-pendulum.dsl.txt', 'utf8'));
  assert.equal(parsed.id, 'double-pendulum');
  assert.equal(parsed.bodies.length, 2);
  assert.equal(parsed.constraints.length, 2);
  assert.equal(parsed.gravity, 9.81);
  assert.deepEqual(parsed.angleBodies, ['a', 'b']);

  const driven = parseProgram(await readFile('models/driven-pendulum.dsl.txt', 'utf8'));
  assert.equal(driven.forces[0].body, 'p');
  assert.deepEqual(driven.work, { kind: 'external' });
});

test('表达式求值支持坐标、时间与四则运算', () => {
  const expr = compileExpression('p.x * 2 + t - 1');
  assert.equal(expr.eval({ 'p.x': 3, t: 0.5 }), 5.5);
  assert.throws(() => compileExpression('p.x +'), /表达式/);
});

test('引用未知端点的约束被拒绝', () => {
  const bad = 'body p mass 1 at (1,0) with velocity (0,1); rod radius 1 between ghost and p;';
  assert.throws(() => parseProgram(bad), /未知端点|约束端点/);
});

test('双摆自动导出角度广义坐标路线，单摆同样可用', async () => {
  const parsed = parseProgram(await readFile('models/double-pendulum.dsl.txt', 'utf8'));
  const model = buildMechanicalModel(parsed);
  assert.ok(model.angleRoute);
  assert.equal(model.angleRoute.dim, 2);
  const { q, v } = model.initialWorld();
  const gen = model.angleRoute.fromWorld(q, v);
  assert.equal(gen.theta.length, 2);
  const world = model.angleRoute.toWorld(gen.theta, gen.omega);
  // 正运动学往返后位置与初值一致
  assert.ok(Math.hypot(...world.q.map((x, i) => x - q[i])) < 1e-9);
});

test('初始世界状态满足杆长与切向条件', async () => {
  const model = buildMechanicalModel(parseProgram(await readFile('models/pendulum.dsl.txt', 'utf8')));
  const { q, v } = model.initialWorld();
  assert.deepEqual(model.phi(q, 0).map(Math.abs), [0]);
  const J = model.jacobian(q, 0);
  const jv = J[0].reduce((s, j, i) => s + j * v[i], 0);
  assert.equal(jv, 0);
});
