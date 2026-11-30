import test from 'node:test';
import assert from 'node:assert/strict';
import { readFile } from 'node:fs/promises';
import { parseProgram } from '../src/dsl.mjs';
import { buildMechanicalModel } from '../src/model.mjs';
import { runSimulation } from '../src/runner.mjs';
import {
  encodeStream, createDecoder, applyLoss, findGaps, resumeFromJournal,
  mergeReplay, runFingerprint, assertReproducible, isPairedFrame, decodeAll,
} from '../src/transport.mjs';

async function load(file) {
  return buildMechanicalModel(parseProgram(await readFile(file, 'utf8')));
}

test('NDJSON 编码可从任意分片边界无损重组', async () => {
  const model = await load('models/pendulum.dsl.txt');
  const r = runSimulation(model, { methodId: 'rattle', dt: 0.1, steps: 10, substeps: 1 });
  const buf = encodeStream(r.frames);
  // 按不规则字节边界切开
  const dec = createDecoder();
  const got = [];
  for (let i = 0; i < buf.length; i += 7) got.push(...dec.push(buf.subarray(i, i + 7)));
  assert.equal(got.length, r.frames.length);
  assert.deepEqual(got[0].record.position, r.frames[0].position);
  assert.equal(dec.pending(), 0);
});

test('分片边界没有消息含义：单字节喂入与整包喂入结果一致', async () => {
  const model = await load('models/pendulum.dsl.txt');
  const r = runSimulation(model, { methodId: 'rattle', dt: 0.1, steps: 5, substeps: 1 });
  const buf = encodeStream(r.frames);
  const dec = createDecoder();
  const oneByOne = [];
  for (const byte of buf) oneByOne.push(...dec.push(Buffer.from([byte])));
  assert.deepEqual(oneByOne, decodeAll(buf));
});

test('确定性丢报演练：同 seed 产生同一份丢失清单', async () => {
  const frames = Array.from({ length: 20 }, (_, step) => ({
    kind: 'step', generation: step + 1, step, position: [step, 0], velocity: [0, 1],
  }));
  const a = applyLoss(frames, { rate: 0.3, seed: 7 });
  const b = applyLoss(frames, { rate: 0.3, seed: 7 });
  assert.deepEqual(a.lost, b.lost);
  assert.ok(a.kept.length < frames.length);
});

test('丢报后只从配对检查点恢复，绝不从位置反推速度', async () => {
  const model = await load('models/pendulum.dsl.txt');
  const r = runSimulation(model, { methodId: 'rattle', dt: 0.1, steps: 20, substeps: 1 });
  const { kept } = applyLoss(r.frames, { rate: 0.3, seed: 11 });
  const gaps = findGaps(kept, 20);
  assert.ok(gaps.length > 0);
  const resume = resumeFromJournal(r.journal, kept[0].step);
  assert.ok(Array.isArray(resume.state.position));
  assert.ok(Array.isArray(resume.state.velocity));
  assert.match(resume.note, /配对检查点/);
  // 合并重放后所有帧都带同代配对的位置与速度
  const merged = mergeReplay(kept, r.frames);
  assert.equal(merged.length, 21);
  assert.ok(merged.every(isPairedFrame));
});

test('缺少速度的检查点被拒绝恢复', () => {
  const journal = [{ generation: 1, step: 0, t: 0, position: [1, 0] }];
  assert.throws(() => resumeFromJournal(journal, 0), /配对/);
});

test('两次独立运行字节级一致，指纹相同；改动则被识别', async () => {
  const model = await load('models/pendulum.dsl.txt');
  const plan = { methodId: 'rattle', dt: 0.1, steps: 20, substeps: 1, tolerance: 1e-12 };
  const a = runSimulation(model, plan);
  const b = runSimulation(model, plan);
  const verdict = assertReproducible(a, b);
  assert.ok(verdict.identical);
  assert.equal(runFingerprint(a), runFingerprint(b));

  const c = runSimulation(model, { ...plan, dt: 0.099 });
  assert.notEqual(runFingerprint(a), runFingerprint(c));
});

test('外功账本：受驱模型的能量变化由外功解释，平衡量有界', async () => {
  const model = await load('models/driven-pendulum.dsl.txt');
  const r = runSimulation(model, { methodId: 'rk4-angle', dt: 0.02, steps: 80, substeps: 2 });
  // 能量平衡 E - W_ext - E0 应保持在小范围内（积分误差），而不是等于能量漂移
  assert.ok(Math.abs(r.summary.maxEnergyWorkImbalance) < 1e-4);
  // 确实积累了非零外功
  const totalWork = r.frames.at(-1).externalWork;
  assert.ok(Math.abs(totalWork) > 1e-6);
});
