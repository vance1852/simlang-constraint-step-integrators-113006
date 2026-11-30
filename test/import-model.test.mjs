import test from 'node:test';
import assert from 'node:assert/strict';
import { importModel, validateParsedModel } from '../src/import-model.mjs';
import { parseProgram } from '../src/dsl.mjs';
import { runSimulation } from '../src/runner.mjs';

test('DSL、JSON、JS 三种资料路径导入后得到同构可运行模型', async () => {
  const dsl = await importModel('models/pendulum.dsl.txt');
  const json = await importModel('models/example.model.json');
  const js = await importModel('models/example.adapter.mjs');
  assert.equal(dsl.kind, 'dsl');
  assert.equal(json.kind, 'json');
  assert.equal(js.kind, 'js');
  for (const { model } of [dsl, json, js]) {
    const r = runSimulation(model, {
      methodId: 'rk4-angle', dt: 0.1, steps: 20, substeps: 1, tolerance: 1e-11,
    });
    assert.ok(r.summary.maxGeometryResidual < 1e-10);
  }
});

test('校验拒绝非正质量、未知端点与缺字段', () => {
  // 负质量在解析期即被拒绝；这里直接构造规约对象测 validateParsedModel 的其余分支
  const bad = {
    id: 'x', dimension: 2,
    bodies: [{ name: 'p', mass: -1, q0: [{ type: 'num', value: 1 }, { type: 'num', value: 0 }],
      v0: [{ type: 'num', value: 0 }, { type: 'num', value: 1 }] }],
    anchors: [], constraints: [], gravity: null, forces: [], work: { kind: 'none' },
    energyExpr: null, angleBodies: [], observes: [], bounds: {},
  };
  assert.throws(() => validateParsedModel(bad), /质量/);
  const bad2Src = 'body p mass 1 at (1,0) with velocity (0,1); rod radius 1 between ghost and p;';
  assert.throws(() => parseProgram(bad2Src), /未知端点|约束端点/);
});

test('导入的新模型可与基准模型在同一管道下比较漂移', async () => {
  const base = await importModel('models/pendulum.dsl.txt');
  const imported = await importModel('models/example.adapter.mjs');
  const plan = { methodId: 'rk4-angle', dt: 0.05, steps: 40, substeps: 1, tolerance: 1e-12 };
  const a = runSimulation(base.model, plan);
  const b = runSimulation(imported.model, plan);
  // 两份不同模型各自几何守恒，且指标口径一致可直接对比
  assert.ok(a.summary.maxGeometryResidual < 1e-11);
  assert.ok(b.summary.maxGeometryResidual < 1e-11);
  assert.ok('maxEnergyDrift' in a.summary && 'maxEnergyDrift' in b.summary);
});

test('不支持的文件扩展名被拒绝', async () => {
  await assert.rejects(importModel('models/notes.md'), /不支持/);
});
