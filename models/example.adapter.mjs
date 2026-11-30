// JS 适配模块样例：外部模型只需导出 toParsed()，返回与 DSL 同构的规约。
// 该文件是“被导入的资料”，由 import-model.mjs 按 file URL 单独加载。
export function toParsed() {
  const num = value => ({ type: 'num', value });
  return {
    id: 'js-adapter-pendulum',
    dimension: 2,
    bodies: [{
      name: 'p',
      mass: 2,
      q0: [num(1.5), num(0)],
      v0: [num(0), num(0.6667)],
    }],
    anchors: [{ name: 'origin', pos: [num(0), num(0)] }],
    constraints: [{ type: 'rod', radius: 1.5, a: 'origin', b: 'p' }],
    gravity: 0.5,
    forces: [],
    work: { kind: 'none' },
    energyExpr: null,
    angleBodies: ['p'],
    observes: [],
    bounds: {
      geometry: 0.001,
      tangency: 0.001,
      drift: { value: 0.02, steps: 30 },
    },
  };
}
