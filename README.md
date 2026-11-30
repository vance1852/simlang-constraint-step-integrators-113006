# 多体运动约束语言的有界积分与长程复验

研究台用合成的球与细杆演示循环运动。直接对位置、速度各推进一小步而不处理约束，
杆长会逐步变长；事后硬把位置拉回约束面又会注入虚假速度与能量。本仓库用 Node.js
与纯标准库 JavaScript 实现一套覆盖**运动规约 → 目标编译 → 本地执行 → 丢报恢复 →
跨周期复验**的框架，可导入新的有限机械模型在同一口径下比较。

## 目录结构

```
src/
  linalg.mjs        稠密线代：Cholesky、带选主元高斯消元、耦合 KKT 求解
  dsl.mjs           运动规约解析器（动力项/完整约束/切向观察/能量与界）
  model.mjs         力学模型：质量阵、力项、约束 Φ 与雅可比 J、角度广义坐标路线
  integrators.mjs   数值过程：显式欧拉、Baumgarte、RATTLE、逐约束校正（对照）、角度 RK4
  compiler.mjs      目标编译器：步预算内引导试跑、阶数外推、保证判定与无保证范围
  runner.mjs        执行器：子步推进、逐帧度量、能量/外功账本、配对检查点日志
  transport.mjs     NDJSON 报文、确定性丢报演练、可信恢复、复跑指纹
  import-model.mjs  外部模型导入（DSL/JSON/JS 适配模块）与结构校验
  cli.mjs           命令行：compile / run / demo / inspect / replay
models/             内置与示例模型（单摆、双摆、受驱单摆、JSON/JS 导入样例）
test/               node:test 测试（36 项）
fixtures/           既有合成资料与回环报文（保持原有交换约定）
```

## 规约语言

语句以分号结束，`#` 起为注释。可声明：

- 动力项：`body ... mass ... at ... with velocity ...`、`gravity g`、`force ... on ... vector (...)`
- 完整约束：`rod radius r between a and b`（Φ = |rₐ−r_b|² − r² = 0，全局耦合求解）
- 速度切向：`observe norm(p)=r and dot(p,p.velocity)=0`
- 能量/外功：`energy <expr>`（缺省取 T+V）、`work none | work external`
- 角度坐标路线：`angle-coord ...`（仅杆链树可自动导出）
- 界：`bound geometry|tangency|phase-error <= x`、`bound energy-drift <= x over n steps`

`origin` 是隐式原点 (0,0)，因此 `fixtures/program.txt` 无需显式 anchor 声明。

## 数值过程与“不能逐条校正”的立场

| 过程 | 几何/切向 | 能量行为 | 用途 |
| --- | --- | --- | --- |
| `euler-free` | 不保证，杆长单调变长 | 漂移 | 暴露问题的对照基线 |
| `baumgarte` | 反馈稳定，无硬保证 | 可能注入能量 | 对照 |
| `rattle` | KKT 容差级硬保证 | 辛二阶，长期漂移有界 | 世界坐标主过程 |
| `sequential-correction` | 逐条杆独立投影 | 能量行为更差 | **仅对照，不能作为耦合模型成立的证据** |
| `rk4-angle` | 流形内推进，机器精度 | 四阶，长期可能 secular 漂移 | 受约束坐标主过程 |

RATTLE 的位置步用**全耦合 KKT 牛顿投影**一次性满足全部约束，再按 Anderson (1983)
把动力学乘子纳入速度半步；测试验证其能量误差呈二阶收敛、无重力长期能量有界。
双摆（两条耦合杆）的测试表明逐约束校正的能量漂移显著大于全局求解。

## 目标编译与保证口径

`compile` 在给定主步预算内枚举全部候选（方法 × 子步数），用覆盖半程的引导试跑测量
几何、切向残差与能量漂移，按名义阶数外推并要求安全裕量 ×4：

- 几何/切向：投影类与流形类过程由容差逐步强制，标注为**硬保证**；
- 能量漂移：引导外推的**工程保证**，并附实测阶数，显著低于名义阶时拒绝认证；
- 预算内无过程同时满足契约时，输出 `unguardedRange`，指出第一段无保证的主步区间与原因，
  绝不静默降级；
- 执行器另有**运行时守护**：实际帧数据越过契约上限时记录首个越界步，
  与编译期外推保证分开陈述（混沌系统的外推可能失准，这一点由测试显式覆盖）。

## 设备报告、丢报与可信恢复

每个主步回传一帧：步时间、同代配对的位置与速度、几何/切向残差、能量、累计外功、
能量平衡量，以及**真正采用的校正量**（位置/速度校正范数、迭代数、拉格朗日乘子）。
线路格式为 UTF-8 NDJSON，分片边界无消息含义，解码器可从任意字节边界重组。

丢报演练使用确定性 PRNG（固定 seed 即可重现）。恢复只允许从 journal 中最近的
**配对检查点**（位置与速度同时刻、同 generation/step）继续，缺失段由确定性重放补齐；
缺少速度的检查点会被拒绝，绝不从渲染位置差分反推假速度。

## 复跑与复验

每次运行对方法、步长、子步、容差与全部帧做规范化 SHA-256 指纹。同一份源义与计划
独立重放必须字节级一致；改任一参数指纹即变。工程师可用 `inspect` 查看残差、累计能量、
能量-外功平衡与本机实选数值过程，用 `replay` 在另一周期或另一输入上复跑。

## 命令

```bash
node --test                                  # 全部 36 项测试
node src/cli.mjs demo                        # 端到端演示（漂移/编译/双路线/丢报/复验）
node src/cli.mjs compile <模型> [--steps N --budget N --max-substeps N]
node src/cli.mjs run <模型> [--plan plan.json --steps N]
node src/cli.mjs inspect [result.json] [--kind residual|correction|process|all]
node src/cli.mjs replay <模型> <result.json>
```

## 导入新的有限机械模型

支持三种资料形态，导入后走同一条建模与执行管道，可直接与基准模型比较漂移：

- DSL 文本（`.txt`/`.dsl`）；
- JSON 规约（`.json`，结构见 `models/example.model.json`）；
- JS 适配模块（`.mjs`，导出 `toParsed()`，见 `models/example.adapter.mjs`）。

资料按绝对 `file://` URL 单独加载并做结构校验，不把资料目录加入解析路径。

## 既有交换约定

`fixtures/program.txt` 保存源声明，`fixtures/records.json` 保存合成设备记录，
`fixtures/wire.json` 保存两次 TCP 连接的十六进制分片；`manifest.json` 保存原件
SHA-256。`node input.mjs` 仍可查看输入摘要，原有五个测试保持不变。
