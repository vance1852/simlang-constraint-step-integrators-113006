import test from 'node:test';
import assert from 'node:assert/strict';
import { readFile } from 'node:fs/promises';
import { parseProgram } from '../src/dsl.mjs';
import { buildMechanicalModel } from '../src/model.mjs';
import { compilePlan } from '../src/compiler.mjs';
import { runSimulation } from '../src/runner.mjs';

async function load(file) {
  return buildMechanicalModel(parseProgram(await readFile(file, 'utf8')));
}

test('编译器在预算内选出保持几何/切向/漂移的过程并给出认证', async () => {
  const model = await load('models/pendulum.dsl.txt');
  const plan = compilePlan(model, {
    dt: 0.1, steps: 20, stepBudget: 20, maxSubsteps: 2,
    contract: { geometry: 0.001, tangency: 0.001, drift: { value: 0.01, steps: 20 } },
  });
  assert.ok(plan.certified);
  assert.ok(['rattle', 'rk4-angle'].includes(plan.methodId));
  assert.ok(plan.guaranteeBasis.hard.length >= 1);
});

test('预算不足无法满足时，明确报告第一段无保证范围而非静默降级', async () => {
  const model = await load('models/double-pendulum.dsl.txt');
  const plan = compilePlan(model, {
    dt: 0.1, steps: 40, stepBudget: 40, maxSubsteps: 1,
    contract: { geometry: 0.001, tangency: 0.001, drift: { value: 0.02, steps: 40 } },
  });
  assert.equal(plan.certified, false);
  assert.equal(plan.unguardedRange.length, 1);
  assert.equal(plan.unguardedRange[0].fromStep, 0);
  assert.ok(plan.unguardedRange[0].reason.includes('步预算'));
});

test('禁止角度坐标时回落到世界坐标 RATTLE 路线', async () => {
  const model = await load('models/pendulum.dsl.txt');
  const plan = compilePlan(model, {
    dt: 0.05, steps: 20, stepBudget: 40, maxSubsteps: 2, hasAngle: false,
    contract: { geometry: 0.001, tangency: 0.001, drift: { value: 0.01, steps: 20 } },
  });
  assert.ok(plan.certified);
  assert.equal(plan.methodId, 'rattle');
});

test('引导实测阶数显著低于名义阶时拒绝漂移认证', async () => {
  const model = await load('models/double-pendulum.dsl.txt');
  // 极紧漂移契约 + 粗网格：没有过程能拿到足够裕量
  const plan = compilePlan(model, {
    dt: 0.1, steps: 40, stepBudget: 80, maxSubsteps: 2,
    contract: { geometry: 0.001, tangency: 0.001, drift: { value: 1e-6, steps: 40 } },
  });
  assert.equal(plan.certified, false);
  assert.ok(plan.unguardedRange.length === 1);
});

test('运行时守护能抓到编译期外推未预见的漂移越界', async () => {
  const model = await load('models/double-pendulum.dsl.txt');
  // 直接构造一个能通过编译认证但全时长会越界的计划（粗 RK4）
  const plan = {
    methodId: 'rk4-angle', dt: 0.1, steps: 40, substeps: 1, tolerance: 1e-10,
    contract: { geometry: 0.001, tangency: 0.001, drift: { value: 0.02, steps: 40 } },
  };
  const r = runSimulation(model, plan);
  const driftHit = r.summary.runtimeViolations.find(v => v.contract === 'drift');
  assert.ok(driftHit);
  assert.ok(driftHit.firstStep > 0);
});

test('每个候选过程都在引导评估里留下可审计记录', async () => {
  const model = await load('models/pendulum.dsl.txt');
  const plan = compilePlan(model, {
    dt: 0.1, steps: 20, stepBudget: 40, maxSubsteps: 2,
    contract: { geometry: 0.001, tangency: 0.001 },
  });
  assert.ok(plan.pilot.evaluations.length >= 5);
  for (const e of plan.pilot.evaluations) {
    assert.ok('geometryBound' in e && 'tangencyBound' in e && 'certified' in e);
  }
});
