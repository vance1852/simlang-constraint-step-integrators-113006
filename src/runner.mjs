// 本地执行器：按编译产物选定的数值过程推进，逐帧回传设备报告，
// 维护位置-速度配对的检查点日志与能量/外功账本。
import { matVec, vmax } from './linalg.mjs';
import { getMethod } from './integrators.mjs';

export function initState(model) {
  const { q, v } = model.initialWorld();
  const state = {
    generation: 1,
    step: 0,
    t: 0,
    q,
    v,
    generalized: null,
  };
  if (model.angleRoute) {
    state.generalized = model.angleRoute.fromWorld(q, v);
  }
  return state;
}

export function metrics(model, q, v, t) {
  const phi = model.phi(q, t);
  const J = model.jacobian(q, t);
  return {
    geometryResidual: vmax(phi),
    tangencyResidual: vmax(matVec(J, v)),
    energy: model.energy(q, v, t),
  };
}

// 主步：内部可含 substeps 个有限子步；报告始终按主步对齐。
function advanceOneStep(model, method, state, dt, substeps, tolerance) {
  const h = dt / substeps;
  let cur = state;
  let corrections = null;
  let workHalf = 0; // 梯形外功
  let pPrev = model.externalPower(cur.q, cur.v, cur.t);
  for (let s = 0; s < substeps; s++) {
    const out = method.step(model, cur, h, { tolerance });
    const tNext = cur.t + h;
    const pNext = model.externalPower(out.q, out.v, tNext);
    workHalf += 0.5 * (pPrev + pNext) * h;
    pPrev = pNext;
    if (out.generalized) cur = { ...cur, generalized: out.generalized };
    cur = { ...cur, q: out.q, v: out.v, t: tNext };
    corrections = out.info.corrections;
  }
  return { state: cur, corrections, work: workHalf };
}

// 完整运行，返回结构化结果（不做任何 I/O，便于复验与测试）。
export function runSimulation(model, plan, input = {}) {
  const method = getMethod(plan.methodId);
  const dt = plan.dt;
  const steps = plan.steps;
  const substeps = plan.substeps ?? 1;
  const tolerance = plan.tolerance ?? 1e-10;
  const precision = input.precision ?? 12;
  const state = initState(model);

  const m0 = metrics(model, state.q, state.v, 0);
  const frames = [];
  const journal = [];
  const pushFrame = (st, extra = {}) => {
    const m = metrics(model, st.q, st.v, st.t);
    frames.push({
      device: 'engine',
      kind: 'step',
      generation: st.generation,
      step: st.step,
      t: roundTo(st.t, precision),
      position: st.q.map(x => roundTo(x, precision)),
      velocity: st.v.map(x => roundTo(x, precision)),
      geometryResidual: roundTo(m.geometryResidual, precision),
      tangencyResidual: roundTo(m.tangencyResidual, precision),
      energy: roundTo(m.energy, precision),
      externalWork: roundTo(extra.work ?? 0, precision),
      energyBalance: roundTo(m.energy - (extra.work ?? 0) - m0.energy, precision),
      ...extra.frameFields,
    });
  };
  pushFrame(state);
  journal.push(checkpoint(state));

  let cumulativeWork = 0;
  const correctionLog = [];
  for (let k = 1; k <= steps; k++) {
    const { state: next, corrections, work } = advanceOneStep(
      model, method, state, dt, substeps, tolerance,
    );
    cumulativeWork += work;
    next.step = k;
    next.generation = state.generation + 1; // 每完成一代：位置与速度同代交付
    Object.assign(state, next);

    pushFrame(state, { work: cumulativeWork });
    journal.push(checkpoint(state));
    correctionLog.push({
      step: k,
      method: method.id,
      positionCorrectionNorm: roundTo(corrections.positionNorm, precision),
      velocityCorrectionNorm: roundTo(corrections.velocityNorm, precision),
      iterations: corrections.iterations,
      lambda: corrections.lambda.map(x => roundTo(x, precision)),
      positionResidual: roundTo(corrections.positionResidual ?? 0, precision),
      tangencyResidual: roundTo(corrections.tangencyResidual ?? 0, precision),
    });
  }

  const summary = summarize(model, frames, plan);
  // 运行时守护：计划里的“保证”必须由实际帧数据背书；越界即记录首个越界步，
  // 与编译期外推保证分开陈述，工程师能看到保证在何处失效。
  summary.runtimeViolations = detectRuntimeViolations(frames, plan.contract);
  return {
    modelId: model.id,
    method: { id: method.id, label: method.label },
    plan,
    frames,
    corrections: correctionLog,
    journal,
    summary,
  };
}

function detectRuntimeViolations(frames, contract) {
  if (!contract) return [];
  const violations = [];
  const checks = [
    ['geometry', f => Math.abs(f.geometryResidual), contract.geometry],
    ['tangency', f => Math.abs(f.tangencyResidual), contract.tangency],
    ['drift', f => Math.abs(f.energy - frames[0].energy), contract.drift?.value],
  ];
  for (const [name, read, limit] of checks) {
    if (limit === undefined) continue;
    const hit = frames.find(f => read(f) > limit);
    if (hit) {
      violations.push({
        contract: name,
        limit,
        observed: read(hit),
        firstStep: hit.step,
        note: `运行时第 ${hit.step} 主步越过${name}上限；编译期外推保证在此失效`,
      });
    }
  }
  return violations;
}

function roundTo(x, digits) {
  if (!Number.isFinite(x)) return x;
  return Number.parseFloat(x.toPrecision(digits));
}

// 检查点只保存可信的配对状态（q,v,gen,step,t 同时刻），恢复只能从这里继续。
export function checkpoint(state) {
  return {
    generation: state.generation,
    step: state.step,
    t: state.t,
    position: state.q.slice(),
    velocity: state.v.slice(),
    generalized: state.generalized
      ? { theta: state.generalized.theta.slice(), omega: state.generalized.omega.slice() }
      : null,
  };
}

function summarize(model, frames, plan) {
  let maxGeom = 0;
  let maxTang = 0;
  let maxEnergyDrift = 0;
  let maxBalance = 0;
  for (const f of frames) {
    maxGeom = Math.max(maxGeom, Math.abs(f.geometryResidual));
    maxTang = Math.max(maxTang, Math.abs(f.tangencyResidual));
    maxEnergyDrift = Math.max(maxEnergyDrift, Math.abs(f.energy - frames[0].energy));
    maxBalance = Math.max(maxBalance, Math.abs(f.energyBalance));
  }
  return {
    steps: frames.length - 1,
    maxGeometryResidual: maxGeom,
    maxTangencyResidual: maxTang,
    maxEnergyDrift,
    maxEnergyWorkImbalance: maxBalance,
    finalPosition: frames.at(-1).position,
    finalVelocity: frames.at(-1).velocity,
    contract: plan.contract ?? null,
    satisfied: checkContract(plan.contract, { maxGeom, maxTang, maxEnergyDrift }),
  };
}

function checkContract(contract, observed) {
  if (!contract) return null;
  const verdict = { geometry: null, tangency: null, drift: null, phaseError: null };
  if (contract.geometry !== undefined) {
    verdict.geometry = observed.maxGeom <= contract.geometry;
  }
  if (contract.tangency !== undefined) {
    verdict.tangency = observed.maxTang <= contract.tangency;
  }
  if (contract.drift !== undefined) {
    verdict.drift = observed.maxEnergyDrift <= contract.drift.value;
  }
  verdict.all = Object.entries(verdict)
    .filter(([k]) => k !== 'all' && k !== 'phaseError')
    .every(([, ok]) => ok === null || ok === true);
  return verdict;
}
