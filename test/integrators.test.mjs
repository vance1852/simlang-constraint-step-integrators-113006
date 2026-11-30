import test from 'node:test';
import assert from 'node:assert/strict';
import { readFile } from 'node:fs/promises';
import { parseProgram } from '../src/dsl.mjs';
import { buildMechanicalModel } from '../src/model.mjs';
import { runSimulation, initState } from '../src/runner.mjs';
import { rattle, eulerFree, sequential } from '../src/integrators.mjs';

async function load(file) {
  return buildMechanicalModel(parseProgram(await readFile(file, 'utf8')));
}

test('无约束欧拉让杆长逐步变长，复现漂移问题', async () => {
  const model = await load('models/pendulum.dsl.txt');
  const r = runSimulation(model, { methodId: 'euler-free', dt: 0.1, steps: 20, substeps: 1 });
  const lengths = r.frames.map(f => Math.hypot(...f.position));
  assert.ok(lengths.at(-1) > 1.2);
  // 单调不减
  for (let i = 1; i < lengths.length; i++) assert.ok(lengths[i] >= lengths[i - 1] - 1e-15);
});

test('RATTLE 把几何与切向残差压到机器精度量级', async () => {
  const model = await load('models/double-pendulum.dsl.txt');
  const r = runSimulation(model, { methodId: 'rattle', dt: 0.01, steps: 200, substeps: 1, tolerance: 1e-12 });
  assert.ok(r.summary.maxGeometryResidual < 1e-10);
  assert.ok(r.summary.maxTangencyResidual < 1e-10);
});

test('RATTLE 能量误差呈二阶收敛（辛结构保留）', async () => {
  const model = await load('models/double-pendulum.dsl.txt');
  const d = dt => runSimulation(model, {
    methodId: 'rattle', dt, steps: Math.round(4 / dt), substeps: 1, tolerance: 1e-13,
  }).summary.maxEnergyDrift;
  const orders = [];
  let prev = null;
  for (const dt of [0.02, 0.01, 0.005]) {
    const cur = d(dt);
    if (prev !== null) orders.push(Math.log(prev / cur) / Math.log(2));
    prev = cur;
  }
  assert.ok(orders.every(o => o > 1.7), `收敛阶不足：${orders.join(',')}`);
});

test('无重力系统 RATTLE 长期能量有界且无 secular 增长', async () => {
  const src = (await readFile('models/double-pendulum.dsl.txt', 'utf8')).replace('gravity 9.81', 'gravity 0');
  const model = buildMechanicalModel(parseProgram(src));
  const r = runSimulation(model, { methodId: 'rattle', dt: 0.01, steps: 2000, substeps: 1, tolerance: 1e-12 });
  assert.ok(r.summary.maxEnergyDrift < 1e-3);
  assert.ok(r.summary.maxGeometryResidual < 1e-11);
});

test('两条耦合杆由全局 KKT 同时满足；逐条独立校正不是耦合证据', async () => {
  const model = await load('models/double-pendulum.dsl.txt');
  const plan = { methodId: 'rattle', dt: 0.01, steps: 100, substeps: 1, tolerance: 1e-12 };
  const coupled = runSimulation(model, plan);
  const seq = runSimulation(model, { ...plan, methodId: 'sequential-correction' });
  // 两者都能维持几何，但逐约束过程的能量漂移显著更差
  assert.ok(coupled.summary.maxGeometryResidual < 1e-10);
  assert.ok(seq.summary.maxGeometryResidual < 1e-8);
  assert.ok(seq.summary.maxEnergyDrift > coupled.summary.maxEnergyDrift);
});

test('受约束坐标 RK4 与世界坐标 RATTLE 在短时长上轨迹一致', async () => {
  const model = await load('models/pendulum.dsl.txt');
  const a = runSimulation(model, { methodId: 'rattle', dt: 0.01, steps: 50, substeps: 1, tolerance: 1e-12 });
  const b = runSimulation(model, { methodId: 'rk4-angle', dt: 0.01, steps: 50, substeps: 1 });
  const pa = a.frames.at(-1).position;
  const pb = b.frames.at(-1).position;
  assert.ok(Math.hypot(...pa.map((x, i) => x - pb[i])) < 1e-4);
});

test('校正量逐帧如实记录，不存在静默修正', async () => {
  const model = await load('models/pendulum.dsl.txt');
  const r = runSimulation(model, { methodId: 'rattle', dt: 0.1, steps: 5, substeps: 1 });
  assert.equal(r.corrections.length, 5);
  for (const c of r.corrections) {
    assert.ok(c.positionCorrectionNorm > 0);
    assert.ok(Array.isArray(c.lambda));
    assert.equal(c.method, 'rattle');
  }
});

test('RK4 在非树形（闭环）模型上明确拒绝而不是给错结果', async () => {
  // 构造一个含闭环的模型：两个锚点各用杆连同一刚体，angleRoute 应为 null
  const src = `
    anchor a1 at (0,0); anchor a2 at (2,0);
    body p mass 1 at (1,1) with velocity (0,0);
    rod radius 1.41421356 between a1 and p;
    rod radius 1.41421356 between a2 and p;
    gravity 0;`;
  const model = buildMechanicalModel(parseProgram(src));
  assert.equal(model.angleRoute, null);
  const rattleRun = runSimulation(model, { methodId: 'rattle', dt: 0.01, steps: 20, substeps: 1, tolerance: 1e-10 });
  assert.ok(rattleRun.summary.maxGeometryResidual < 1e-8);
  assert.throws(() => runSimulation(model, { methodId: 'rk4-angle', dt: 0.01, steps: 20 }),
    /角度坐标|广义坐标/);
});

void initState;
void eulerFree;
void sequential;
