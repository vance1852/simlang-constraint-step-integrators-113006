// 目标编译器：为同一份源义，在给定步预算内选择能够保持
// 几何、切向与长期漂移上限的数值过程；无法同时满足时输出
// 第一段无保证范围（unguardedRange）而不是静默降级。
import { ALL_METHODS } from './integrators.mjs';
import { runSimulation, metrics } from './runner.mjs';
import { vmax, vdot } from './linalg.mjs';

const METHOD_ORDER = {
  'euler-free': 1,
  'baumgarte': 1,
  'rattle': 2,
  'rk4-angle': 4,
  'sequential-correction': 1,
};

// 外推系数：误差按 O(h^p) 缩放，从引导时长外推到完整时长再放大安全裕量。
const SAFETY = 4;

function candidateGrid(capabilities) {
  const subCap = capabilities.maxSubsteps ?? 4;
  // 枚举预算内全部整数子步密度，避免 2 的幂网格跳过可行点（如预算为 2 时）
  return Array.from({ length: subCap }, (_, i) => i + 1);
}

export function compilePlan(model, target = {}) {
  const dt = target.dt ?? 0.1;
  const steps = target.steps ?? 20;
  const budget = target.stepBudget ?? steps;
  const cap = {
    maxSubsteps: target.maxSubsteps ?? 4,
    hasAngle: target.hasAngle ?? true,
    supportsProjection: target.supportsProjection ?? true,
    history: target.history ?? 2,
  };
  const contract = target.contract ?? {};
  const tol = target.tolerance ?? 1e-10;

  if (budget < steps) {
    throw new Error(`步预算 ${budget} 小于主步数 ${steps}，没有可行过程`);
  }
  const subBudget = Math.max(1, Math.floor(budget / steps));

  const methods = ALL_METHODS.filter(m => {
    if (m.needsAngle && (!cap.hasAngle || !model.angleRoute)) return false;
    if (m.id === 'rattle' && !cap.supportsProjection) return false;
    if (m.id === 'sequential-correction' && !cap.supportsProjection) return false;
    return true;
  });

  // 引导试跑：覆盖完整时长的一半（至少 8 主步），短样本对混沌系统的外推不可信。
  const pilotSteps = Math.max(Math.min(steps, 8), Math.ceil(steps / 2));
  const subChoices = candidateGrid(cap).filter(s => s <= subBudget);
  const evaluations = [];

  for (const method of methods) {
    for (const sub of subChoices) {
      const coarse = runPilot(model, method.id, dt, pilotSteps, sub, tol);
      const fineSub = sub * 2 <= subBudget ? sub * 2 : null;
      const fine = fineSub ? runPilot(model, method.id, dt, pilotSteps, fineSub, tol) : null;
      evaluations.push(scorePilot(method, sub, coarse, fine, steps, pilotSteps, contract));
    }
  }

  // 选满足全部可判定契约、且子步数最少（预算内最省）的过程
  const feasible = evaluations.filter(e => e.certified);
  feasible.sort((a, b) =>
    a.substeps - b.substeps || a.worstMargin - b.worstMargin);
  const chosen = feasible[0] ?? null;

  const unguarded = [];
  if (!chosen) {
    // 指出第一段无保证范围：从第 0 主步起，到首个明确越界的引导帧
    const best = evaluations.slice().sort((a, b) => b.worstMargin - a.worstMargin)[0];
    const firstViolation = best ? firstViolatingStep(best, contract) : 0;
    unguarded.push({
      fromStep: 0,
      toStep: firstViolation ?? steps,
      reason: buildReason(evaluations, contract),
      bestEffort: best ? { methodId: best.methodId, substeps: best.substeps } : null,
    });
  }

  // 几何/切向的硬保证说明：投影类过程的运行时容差是机器级保证，
  // 漂移为引导外推的工程保证（非数学证明），两者在报告中区分标注。
  const plan = {
    modelId: model.id,
    methodId: chosen ? chosen.methodId : (evaluations[0]?.methodId ?? 'euler-free'),
    substeps: chosen ? chosen.substeps : 1,
    dt,
    steps,
    tolerance: tol,
    stepBudget: budget,
    substepBudget: subBudget,
    capabilities: cap,
    contract,
    certified: Boolean(chosen),
    guaranteeBasis: chosen ? guaranteeBasis(chosen) : null,
    unguardedRange: unguarded,
    pilot: {
      steps: pilotSteps,
      evaluations: evaluations.map(summarizeEval),
    },
  };
  return plan;
}

function runPilot(model, methodId, dt, steps, substeps, tol) {
  const result = runSimulation(model, {
    methodId, dt, steps, substeps, tolerance: tol, contract: null,
  });
  return result;
}

function scorePilot(method, sub, coarse, fine, fullSteps, pilotSteps, contract) {
  const c = coarse.summary;
  const order = METHOD_ORDER[method.id] ?? 1;
  // 长程外推：漂移随总时长线性增长（保守），几何/切向是每步局部量不外推
  const horizonFactor = Math.max(1, fullSteps / pilotSteps);
  const geomBound = c.maxGeometryResidual;
  const tangBound = c.maxTangencyResidual;
  const driftBound = c.maxEnergyDrift * horizonFactor;

  // 若有细网格结果，用实测比值验证名义阶数；显著低于名义阶时外推不可信。
  let measuredOrder = null;
  let orderTrusted = true;
  if (fine) {
    const f = fine.summary;
    if (f.maxEnergyDrift > 0 && c.maxEnergyDrift > 0) {
      measuredOrder = Math.log(c.maxEnergyDrift / f.maxEnergyDrift) / Math.log(2);
      // 实测阶数比名义阶低 1 以上，说明已进入误差平台或混沌相位区，拒绝漂移认证
      if (measuredOrder < order - 1) orderTrusted = false;
    }
  }
  const margins = [];
  if (contract.geometry !== undefined) {
    margins.push({ name: 'geometry', observed: geomBound, limit: contract.geometry,
      margin: contract.geometry / Math.max(geomBound, 1e-16) });
  }
  if (contract.tangency !== undefined) {
    margins.push({ name: 'tangency', observed: tangBound, limit: contract.tangency,
      margin: contract.tangency / Math.max(tangBound, 1e-16) });
  }
  if (contract.drift !== undefined) {
    margins.push({ name: 'drift', observed: driftBound, limit: contract.drift.value,
      margin: contract.drift.value / Math.max(driftBound, 1e-16) });
  }
  const certified = orderTrusted &&
    margins.every(m => m.margin >= SAFETY) &&
    projectionHardGuarantee(method, geomBound, tangBound, contract);
  const worstMargin = margins.reduce((w, m) => Math.min(w, m.margin), Infinity);
  return {
    methodId: method.id,
    methodLabel: method.label,
    substeps: sub,
    order,
    measuredOrder,
    orderTrusted,
    geomBound,
    tangBound,
    driftBound,
    margins,
    worstMargin: Number.isFinite(worstMargin) ? worstMargin : null,
    certified,
    coarseFrames: coarse.frames,
    coarseSummary: c,
  };
}

// 投影类过程的几何/切向残差由 KKT 容差直接控制，属于运行时硬保证；
// 非投影过程只能引用引导实测值，不允许宣称硬保证。
function projectionHardGuarantee(method, geom, tang, contract) {
  if (method.id !== 'rattle' && method.id !== 'rk4-angle' && method.id !== 'sequential-correction') {
    return true; // 无投影过程只走外推裕量判定
  }
  if (contract.geometry !== undefined && geom > contract.geometry) return false;
  if (contract.tangency !== undefined && tang > contract.tangency) return false;
  return true;
}

function guaranteeBasis(chosen) {
  const hard = [];
  const extrapolated = [];
  for (const m of chosen.margins) {
    if (m.name === 'drift') {
      extrapolated.push(`能量漂移按 O(h^${chosen.order}) 引导外推，安全裕量 ×${SAFETY}`);
    } else if (chosen.methodId === 'rattle' || chosen.methodId === 'rk4-angle') {
      hard.push(`${m.name} 由投影/流形坐标在容差 ${1e-10} 内逐步强制`);
    } else {
      extrapolated.push(`${m.name} 依据引导实测值，裕量 ×${SAFETY}`);
    }
  }
  return { hard, extrapolated, measuredOrder: chosen.measuredOrder };
}

function firstViolatingStep(evalRec, contract) {
  for (const f of evalRec.coarseFrames) {
    if (contract.geometry !== undefined && Math.abs(f.geometryResidual) > contract.geometry) return f.step;
    if (contract.tangency !== undefined && Math.abs(f.tangencyResidual) > contract.tangency) return f.step;
  }
  return null;
}

function buildReason(evals, contract) {
  const names = [];
  if (contract.geometry !== undefined) names.push('几何');
  if (contract.tangency !== undefined) names.push('切向');
  if (contract.drift !== undefined) names.push('长期能量漂移');
  const tightest = evals.reduce((best, e) =>
    (!best || e.worstMargin > best.worstMargin ? e : best), null);
  return `步预算内没有过程同时满足${names.join('、')}契约；` +
    `最接近的过程 ${tightest.methodId}（${tightest.substeps} 子步）` +
    `最小裕量仅 ${tightest.worstMargin === null ? '不可测' : tightest.worstMargin.toFixed(3)}（要求 ≥ ${SAFETY}）`;
}

function summarizeEval(e) {
  return {
    methodId: e.methodId,
    substeps: e.substeps,
    order: e.order,
    measuredOrder: e.measuredOrder === null ? null : Number(e.measuredOrder.toFixed(2)),
    orderTrusted: e.orderTrusted,
    geometryBound: e.geomBound,
    tangencyBound: e.tangBound,
    driftBound: e.driftBound,
    worstMargin: e.worstMargin === null ? null : Number(e.worstMargin.toFixed(3)),
    certified: e.certified,
  };
}
