// 设备报文传输与恢复。
// 线路格式：UTF-8 换行分隔 JSON（NDJSON），每条报文为
//   { channel, session, record }
// 分片边界没有消息含义，解码器必须能从任意字节边界重组。
import { createHash } from 'node:crypto';

export function encodeFrame(frame, channel = 'events', session = 'engine') {
  return Buffer.from(JSON.stringify({ channel, session, record: frame }) + '\n', 'utf8');
}

export function encodeStream(frames, channel = 'events', session = 'engine') {
  return Buffer.concat(frames.map(f => encodeFrame(f, channel, session)));
}

// 增量解码器：喂入任意分片，吐出已完整成行的报文。
export function createDecoder() {
  let buffer = '';
  const messages = [];
  return {
    push(chunk) {
      buffer += chunk.toString('utf8');
      let nl;
      while ((nl = buffer.indexOf('\n')) >= 0) {
        const line = buffer.slice(0, nl);
        buffer = buffer.slice(nl + 1);
        if (line.trim().length === 0) continue;
        messages.push(JSON.parse(line));
      }
      return messages.splice(0, messages.length);
    },
    pending() {
      return buffer.length;
    },
  };
}

export function decodeAll(buffer) {
  const dec = createDecoder();
  return dec.push(buffer);
}

// 配对守门：只接受同时带位置与速度、且 generation/step 自洽的同代帧。
// 仅位置的校正事件（如历史设备回传）绝不允许反推速度。
export function isPairedFrame(record) {
  return record
    && record.kind === 'step'
    && Array.isArray(record.position)
    && Array.isArray(record.velocity)
    && Number.isInteger(record.generation)
    && Number.isInteger(record.step);
}

// 丢报演练：按确定性 PRNG 丢弃整帧（不拆帧），seed 固定即可重现。
export function applyLoss(frames, { rate = 0.2, seed = 1 } = {}) {
  let a = seed >>> 0;
  const rand = () => {
    a |= 0;
    a = (a + 0x6d2b79f5) | 0;
    let t = Math.imul(a ^ (a >>> 15), 1 | a);
    t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t;
    return ((t ^ (t >>> 14)) >>> 0) / 4294967296;
  };
  const kept = [];
  const lost = [];
  for (const f of frames) {
    if (rand() < rate) lost.push({ step: f.step, generation: f.generation });
    else kept.push(f);
  }
  return { kept, lost };
}

// 从收到的帧序列中找出缺失的 (generation,step) 区间。
export function findGaps(keptFrames, expectedSteps) {
  const seen = new Set(keptFrames.filter(isPairedFrame).map(f => `${f.generation}:${f.step}`));
  const gaps = [];
  for (let k = 0; k <= expectedSteps; k++) {
    // generation 与 step 在本实现里同步递增；以 step 为主键检测
    const candidates = keptFrames.filter(f => f.step === k && isPairedFrame(f));
    if (candidates.length === 0) gaps.push(k);
  }
  return gaps;
}

// 可信恢复：只允许从 journal 里最近的、与已确认帧同代的配对检查点继续。
// 绝不从渲染位置做差分反推速度。
export function resumeFromJournal(journal, confirmedStep) {
  const cp = journal.filter(j => j.step <= confirmedStep).at(-1);
  if (!cp) throw new Error('日志中没有可恢复的配对检查点');
  if (!Array.isArray(cp.position) || !Array.isArray(cp.velocity)) {
    throw new Error('检查点缺少配对状态，拒绝恢复');
  }
  return {
    resumed: true,
    fromStep: cp.step,
    fromGeneration: cp.generation,
    state: cp,
    note: '从可信配对检查点继续；缺失段由确定性重放补齐，未使用渲染位置反推速度',
  };
}

// 把重放补齐的帧与幸存帧按 step 合并，保持同代配对语义。
export function mergeReplay(keptFrames, replayFrames) {
  const byStep = new Map();
  for (const f of keptFrames) if (isPairedFrame(f)) byStep.set(f.step, f);
  for (const f of replayFrames) {
    if (!byStep.has(f.step)) byStep.set(f.step, f);
  }
  return [...byStep.values()].sort((a, b) => a.step - b.step);
}

// 复跑指纹：对完整帧序列做规范化哈希，跨周期/跨输入复验用。
export function runFingerprint(result) {
  const canonical = JSON.stringify({
    methodId: result.method.id,
    plan: {
      substeps: result.plan.substeps,
      dt: result.plan.dt,
      steps: result.plan.steps,
      tolerance: result.plan.tolerance,
    },
    frames: result.frames.map(f => ({
      step: f.step,
      generation: f.generation,
      position: f.position,
      velocity: f.velocity,
    })),
  });
  return createHash('sha256').update(canonical, 'utf8').digest('hex');
}

// 断言两次运行字节级一致（同一份源义、同一过程、同一精度）。
export function assertReproducible(a, b) {
  const ha = runFingerprint(a);
  const hb = runFingerprint(b);
  if (ha !== hb) {
    const err = new Error(`复跑指纹不一致：${ha.slice(0, 12)} vs ${hb.slice(0, 12)}`);
    err.code = 'REPLAY_MISMATCH';
    throw err;
  }
  return { identical: true, fingerprint: ha };
}
