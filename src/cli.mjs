// 命令行入口：compile / run / demo / inspect / replay。
// 所有产物写入指定输出目录，包含编译计划、完整帧、检查点日志与指纹，
// 工程师可在另一周期用同一份源义与计划字节级复跑。
import { mkdir, writeFile, readFile } from 'node:fs/promises';
import { join, resolve, basename } from 'node:path';
import { pathToFileURL } from 'node:url';
import { parseProgram } from './dsl.mjs';
import { buildMechanicalModel } from './model.mjs';
import { compilePlan } from './compiler.mjs';
import { runSimulation } from './runner.mjs';
import { importModel } from './import-model.mjs';
import {
  encodeStream, decodeAll, applyLoss, findGaps, resumeFromJournal,
  mergeReplay, runFingerprint, assertReproducible, isPairedFrame,
} from './transport.mjs';

function parseArgs(argv) {
  const positional = [];
  const flags = {};
  for (let i = 0; i < argv.length; i++) {
    const a = argv[i];
    if (a.startsWith('--')) {
      const key = a.slice(2);
      const next = argv[i + 1];
      if (next === undefined || next.startsWith('--')) {
        flags[key] = true;
      } else {
        flags[key] = next;
        i++;
      }
    } else {
      positional.push(a);
    }
  }
  return { positional, flags };
}

async function loadModel(sourcePath) {
  // 所有 .txt/.dsl 都走 DSL 解析；.json/.mjs 走资料导入管道
  if (sourcePath.endsWith('.txt') || sourcePath.endsWith('.dsl')) {
    const source = await readFile(sourcePath, 'utf8');
    const parsed = parseProgram(source);
    return { model: buildMechanicalModel(parsed), source, kind: 'dsl' };
  }
  return importModel(sourcePath);
}

function contractFromModel(model) {
  const b = model.parsed.bounds;
  const c = {};
  if (b.geometry !== undefined) c.geometry = b.geometry;
  if (b.tangency !== undefined) c.tangency = b.tangency;
  if (b.drift) c.drift = b.drift;
  if (b.phaseError !== undefined) c.phaseError = b.phaseError;
  return c;
}

async function cmdCompile(args) {
  const [sourcePath] = args.positional;
  const outDir = resolve(args.flags.out ?? 'out/compile');
  await mkdir(outDir, { recursive: true });
  const { model, source, kind } = await loadModel(sourcePath);
  const steps = Number(args.flags.steps ?? model.parsed.bounds.drift?.steps ?? 20);
  const dt = Number(args.flags.dt ?? 0.1);
  const budget = Number(args.flags.budget ?? steps);
  const target = {
    dt,
    steps,
    stepBudget: budget,
    maxSubsteps: Number(args.flags['max-substeps'] ?? 4),
    hasAngle: args.flags['no-angle'] ? false : true,
    supportsProjection: args.flags['no-projection'] ? false : true,
    contract: contractFromModel(model),
    tolerance: Number(args.flags.tolerance ?? 1e-10),
  };
  const plan = compilePlan(model, target);
  await writeFile(join(outDir, 'plan.json'), JSON.stringify(plan, null, 2));
  if (source) await writeFile(join(outDir, 'source.' + (kind === 'dsl' ? 'txt' : 'bin')), source);
  printPlan(plan);
  console.log(`\n计划已写入 ${join(outDir, 'plan.json')}`);
  return { model, plan, outDir };
}

function printPlan(plan) {
  console.log(`模型 ${plan.modelId} 的编译结果`);
  console.log(`  选定过程：${plan.methodId}（每主步 ${plan.substeps} 子步，预算 ${plan.stepBudget}）`);
  console.log(`  认证状态：${plan.certified ? '通过，契约在预算内可保证' : '未通过'}`);
  if (plan.guaranteeBasis) {
    for (const h of plan.guaranteeBasis.hard) console.log(`  硬保证：${h}`);
    for (const e of plan.guaranteeBasis.extrapolated) console.log(`  外推保证：${e}`);
  }
  if (plan.unguardedRange.length) {
    for (const u of plan.unguardedRange) {
      console.log(`  无保证范围：主步 ${u.fromStep}–${u.toStep}（${u.reason}）`);
    }
  }
  console.log('  引导评估：');
  for (const e of plan.pilot.evaluations) {
    console.log(`    ${e.methodId.padEnd(22)} sub=${e.substeps} 几何=${fmt(e.geometryBound)} ` +
      `切向=${fmt(e.tangencyBound)} 漂移=${fmt(e.driftBound)} 裕量=${e.worstMargin ?? '-'} ` +
      `${e.certified ? '✓' : '·'}`);
  }
}

function fmt(x) {
  if (!Number.isFinite(x)) return String(x);
  return x.toExponential(2);
}

async function cmdRun(args) {
  const [sourcePath] = args.positional;
  const outDir = resolve(args.flags.out ?? 'out/run');
  await mkdir(outDir, { recursive: true });
  const { model } = await loadModel(sourcePath);
  let plan;
  if (args.flags.plan) {
    plan = JSON.parse(await readFile(resolve(args.flags.plan), 'utf8'));
  } else {
    const steps = Number(args.flags.steps ?? model.parsed.bounds.drift?.steps ?? 20);
    plan = compilePlan(model, {
      dt: Number(args.flags.dt ?? 0.1),
      steps,
      stepBudget: Number(args.flags.budget ?? steps),
      maxSubsteps: Number(args.flags['max-substeps'] ?? 4),
      contract: contractFromModel(model),
      tolerance: Number(args.flags.tolerance ?? 1e-10),
    });
  }
  const result = runSimulation(model, plan, { precision: Number(args.flags.precision ?? 12) });
  const fingerprint = runFingerprint(result);
  const wire = encodeStream(result.frames);
  await writeFile(join(outDir, 'result.json'), JSON.stringify({ ...result, fingerprint }, null, 2));
  await writeFile(join(outDir, 'journal.json'), JSON.stringify(result.journal, null, 2));
  await writeFile(join(outDir, 'wire.ndjson'), wire);
  console.log(`运行完成：${result.method.label}`);
  console.log(`  主步 ${result.summary.steps}，最大几何残差 ${fmt(result.summary.maxGeometryResidual)}，` +
    `最大切向残差 ${fmt(result.summary.maxTangencyResidual)}`);
  console.log(`  最大能量漂移 ${fmt(result.summary.maxEnergyDrift)}，` +
    `能量-外功不平衡 ${fmt(result.summary.maxEnergyWorkImbalance)}`);
  console.log(`  契约满足：${JSON.stringify(result.summary.satisfied)}`);
  if (result.summary.runtimeViolations?.length) {
    for (const v of result.summary.runtimeViolations) {
      console.log(`  运行时越界：${v.contract} 在第 ${v.firstStep} 步，实测 ${fmt(v.observed)} > 上限 ${fmt(v.limit)}`);
    }
  }
  console.log(`  复跑指纹：${fingerprint}`);
  console.log(`  报文与日志写入 ${outDir}/`);
  return { model, plan, result, outDir, fingerprint };
}

async function cmdDemo(args) {
  const outDir = resolve(args.flags.out ?? 'out/demo');
  await mkdir(outDir, { recursive: true });
  const sourcePath = args.positional[0] ?? 'models/pendulum.dsl.txt';
  const { model } = await loadModel(sourcePath);
  const contract = contractFromModel(model);
  const steps = Number(args.flags.steps ?? 20);
  const dt = Number(args.flags.dt ?? 0.1);

  // 1) 无约束欧拉：复现“杆长逐步变长”
  const driftRun = runSimulation(model, { methodId: 'euler-free', dt, steps, substeps: 1 });
  // 2) 编译器在预算内选过程
  const plan = compilePlan(model, {
    dt, steps, stepBudget: steps * 2, maxSubsteps: 2, contract,
  });
  const certified = runSimulation(model, plan);
  // 3) 双路线可重现证据：世界坐标 RATTLE vs 受约束坐标 RK4
  const anglePlan = { ...plan, methodId: 'rk4-angle', substeps: 1 };
  const angleRun = model.angleRoute ? runSimulation(model, anglePlan) : null;
  // 4) 丢报演练与可信恢复
  const { kept, lost } = applyLoss(certified.frames, { rate: 0.25, seed: 42 });
  const gaps = findGaps(kept, steps);
  const resume = resumeFromJournal(certified.journal, kept[0]?.step ?? 0);
  const replay = runSimulation(model, plan);
  const merged = mergeReplay(kept, replay.frames);
  const reproducible = assertReproducible(certified, replay);

  const report = {
    driftDemo: {
      method: driftRun.method.id,
      rodLength: driftRun.frames.map(f => Math.hypot(...f.position)),
      note: '显式欧拉不校正约束，杆长单调变长',
    },
    compiledPlan: { methodId: plan.methodId, substeps: plan.substeps, certified: plan.certified },
    crossRoute: angleRun ? {
      world: plan.methodId,
      manifold: 'rk4-angle',
      finalPositionDelta: Math.hypot(
        ...certified.frames.at(-1).position.map((x, i) => x - angleRun.frames.at(-1).position[i])),
      energyDelta: Math.abs(certified.frames.at(-1).energy - angleRun.frames.at(-1).energy),
    } : null,
    lossAndRecovery: {
      lostFrames: lost,
      gapSteps: gaps,
      resume,
      mergedFrameCount: merged.length,
      allPaired: merged.every(isPairedFrame),
    },
    reproducible,
    summaries: {
      euler: driftRun.summary,
      certified: certified.summary,
      angle: angleRun?.summary ?? null,
    },
  };
  await writeFile(join(outDir, 'demo-report.json'), JSON.stringify(report, null, 2));
  await writeFile(join(outDir, 'euler-wire.ndjson'), encodeStream(driftRun.frames));
  await writeFile(join(outDir, 'certified-wire.ndjson'), encodeStream(certified.frames));
  console.log('演示报告：');
  console.log(`  欧拉杆长：首帧 ${report.driftDemo.rodLength[0].toFixed(6)} → ` +
    `末帧 ${report.driftDemo.rodLength.at(-1).toFixed(6)}（应明显 >1）`);
  console.log(`  编译选择：${plan.methodId}，认证=${plan.certified}`);
  if (report.crossRoute) {
    console.log(`  双路线末端位置差：${fmt(report.crossRoute.finalPositionDelta)}，` +
      `能量差：${fmt(report.crossRoute.energyDelta)}`);
  }
  console.log(`  丢报 ${lost.length} 帧，缺失主步 ${gaps.join(',') || '无'}，` +
    `从第 ${resume.fromStep} 代检查点重放恢复，合并后 ${merged.length} 帧全部配对`);
  console.log(`  复跑指纹一致：${reproducible.identical}`);
  console.log(`  完整报告：${join(outDir, 'demo-report.json')}`);
  return report;
}

async function cmdInspect(args) {
  const resultPath = resolve(args.positional[0] ?? 'out/run/result.json');
  const result = JSON.parse(await readFile(resultPath, 'utf8'));
  const kind = args.flags.kind ?? 'all';
  if (kind === 'all' || kind === 'residual') {
    console.log('主步  几何残差        切向残差        能量           累计外功       能量平衡');
    for (const f of result.frames) {
      console.log(
        String(f.step).padStart(4),
        fmt(f.geometryResidual).padStart(12),
        fmt(f.tangencyResidual).padStart(14),
        fmt(f.energy).padStart(14),
        fmt(f.externalWork).padStart(14),
        fmt(f.energyBalance).padStart(14),
      );
    }
  }
  if (kind === 'all' || kind === 'correction') {
    console.log('\n实际采用的校正量：');
    for (const c of result.corrections) {
      console.log(`  步 ${c.step} [${c.method}] 位置校正范数=${fmt(c.positionCorrectionNorm)} ` +
        `速度校正范数=${fmt(c.velocityCorrectionNorm)} 迭代=${c.iterations}`);
    }
  }
  if (kind === 'all' || kind === 'process') {
    console.log('\n本机实选数值过程：');
    console.log(JSON.stringify({ method: result.method, plan: {
      methodId: result.plan.methodId, substeps: result.plan.substeps,
      dt: result.plan.dt, tolerance: result.plan.tolerance,
      certified: result.plan.certified, guaranteeBasis: result.plan.guaranteeBasis,
    } }, null, 2));
  }
}

async function cmdReplay(args) {
  const [sourcePath, resultPath] = args.positional;
  const outDir = resolve(args.flags.out ?? 'out/replay');
  await mkdir(outDir, { recursive: true });
  const { model } = await loadModel(sourcePath);
  const original = JSON.parse(await readFile(resolve(resultPath), 'utf8'));
  const again = runSimulation(model, original.plan);
  const verdict = assertReproducible(original, again);
  await writeFile(join(outDir, 'replay-report.json'), JSON.stringify(verdict, null, 2));
  console.log(`复跑完成，指纹一致：${verdict.identical}（${verdict.fingerprint}）`);
}

async function main() {
  const { positional, flags } = parseArgs(process.argv.slice(2));
  const command = positional.shift();
  const args = { positional, flags };
  switch (command) {
    case 'compile': return cmdCompile(args);
    case 'run': return cmdRun(args);
    case 'demo': return cmdDemo(args);
    case 'inspect': return cmdInspect(args);
    case 'replay': return cmdReplay(args);
    default:
      console.log(`用法：
  node src/cli.mjs compile <模型文件> [--steps N --budget N --max-substeps N --out DIR]
  node src/cli.mjs run <模型文件> [--plan plan.json --steps N --out DIR]
  node src/cli.mjs demo [模型文件] [--steps N --out DIR]
  node src/cli.mjs inspect [result.json] [--kind residual|correction|process|all]
  node src/cli.mjs replay <模型文件> <result.json> [--out DIR]`);
  }
}

if (process.argv[1] && pathToFileURL(resolve(process.argv[1])).href === import.meta.url) {
  main().catch(err => {
    console.error('失败：' + err.message);
    process.exitCode = 1;
  });
}

export { main, parseArgs };
