# Feynman v1 工作计划

| 项目 | 内容 |
|---|---|
| 状态 | 草稿，待用户审阅 |
| 日期 | 2026-11-26 |
| KadanoffBaym 起始基线 | `c9155a1`（path 依赖，跟随最新 main） |
| 适用范围 | v1，共 16 个阶段（P0–P15） |

本文件是 Feynman 的唯一工作计划。所有能力边界和技术选型都已由用户逐条确认；需要修改时先改本文件，再改代码。

---

## 1. 项目定位

Feynman 是一个独立的 Rust 库，做非平衡多体微扰论计算：在 Kadanoff–Baym 轮廓上自洽地求解格林函数方程。它以 KadanoffBaym 为数值积木（容器、卷积、Dyson 与 VIE2 时间步进），自己实现模型、近似、自洽循环和观测量。

迁移后 KadanoffBaym 的定位不变：通用数值内核加一个最小的 DMFT 引擎。KadanoffBaym 里现有多体微扰论示例暂时保留，Feynman 只把它们当作对照参考，不照搬。

## 2. 能力边界（已确认）

### 2.1 范围内

| 方面 | 内容 |
|---|---|
| 晶格表示 | 实空间有限团簇；k 空间平移不变晶格。两种都支持 |
| 晶格结构 | 任意维度、任意 Bravais 格子加基矢、均匀 k 网格 |
| 多带 | 轨道与自旋并入同一个方阵指标，含 k 分辨的多能带 `h_k(t)`；不做 SU(2) 约化 |
| 团簇规模 | 实空间团簇总轨道数（含自旋）不超过 24 |
| 相互作用 | 在位 `U`；非局域密度-密度 `V_ij`；标准 Kanamori（`U`、`J`，`U' = U − 2J`） |
| 近似 | Hartree-Fock、二阶 Born、GW、T 矩阵 pp、T 矩阵 ph、Migdal |
| 求解模式 | 自洽与 one-shot。one-shot 以无相互作用 `G0` 为基点，Matsubara 部分也一次性 |
| Holstein | k/q 分辨的晶格自洽 Migdal；Hubbard-Holstein（2B 加 Migdal 相加，不含交叉图）；`g(q)` 与声子色散 `Ω_q` |
| 驱动 | `h(t)`、`U(t)`、`g(t)` 的淬火与斜坡；电场（Peierls 代入）；`μ(t)` |
| 电场约定 | `A(t)` 只进色散，相互作用顶角按动量守恒近似 |
| 初态 | 热平衡（Matsubara 轴） |
| 时间网格 | 均匀步长，积分阶数 1–5 |
| 观测量 | 密度、动量分布、双占据数、自旋分辨密度；动能、势能、总能量及守恒诊断；k 空间总电流与实空间键电流；含非对角分量的谱函数；声子数、声子能量、声子谱 |
| 并行 | k 空间按 k 点多线程（`std::thread`）；实空间团簇单线程 |
| 示例程序 | 团簇淬火（HF/2B/GW/TPP/TPH）；k 空间 GW 加激光脉冲；晶格 Holstein Migdal；Hubbard-Holstein；多轨道 Kanamori 团簇 |

### 2.2 范围外

- FLEX。
- QTT/TCI 路线。
- parquet、顶角修正、三阶以上微扰。
- DMFT 与杂质求解器。
- 开放体系：电极、热库、输运。
- 第一性原理接口。
- 非热初态；自适应步长；稳态（NESS）求解。
- 自动费曼图生成。
- checkpoint 与断点续算；后处理或绘图脚本。
- 矩形（非方阵）分量。

### 2.3 目标规模

用户目标是“中等”：`nt` 约 1000–2000，或 32×32 到 64×64 动量点。目标机器是工作站，内存不超过 64 GB，核心不超过 16。v1 的实际上限见 6.4 节。

## 3. 技术选型与工作方式（已确认）

| 方面 | 决定 |
|---|---|
| 依赖 | 零外部依赖，全部自研；只依赖 `kadanoffbaym` |
| 对 KadanoffBaym 的依赖 | path 依赖，两个仓库并排；跟随最新 main |
| 数值内核 | Dyson/VIE2 调用库；泡与动量求和自写；其余卷积（关联能量、声子方程里的 `D0∗Π`）调用库 |
| `util/` | 不使用。它是给 KadanoffBaym 的 tests 和 examples 用的 |
| 改库 | 往 KadanoffBaym 加任何东西都要先说明理由并取得批准。v1 不需要改库 |
| 许可证 | GPL-3.0-or-later |
| 代码组织 | 单 crate：lib + tests + 单一入口二进制 `feynman` |
| 子命令 | 按模型划分：`cluster`、`lattice-gw`、`holstein`、`hubbard-holstein`、`kanamori`；近似写在配置里 |
| 配置 | TOML，自写解析器 |
| 输出 | 观测量为纯文本表格；双时函数按配置保存选定分量，用 `kadanoffbaym::io` 写 |
| 泡的形式 | 矩阵乘积 `P_ij = −i Σ_k G_ik G_kj` |
| 自洽循环 | 自己实现；校正迭代带收敛判据、最大次数上限和可选混合 |
| 库 API | 面向用户，要稳定；公开可插拔的自能 trait |
| 代码规范 | edition 2024；`#![forbid(unsafe_code)]`；clippy 严格，警告即错误；4 空格缩进；代码与注释用英文 |
| 错误处理 | 输入校验失败用断言 panic |
| 线程 | 默认自动检测核心数，可在配置里指定；结果只要求与线程数无关到舍入误差 |
| 测试 | quick 与 release 两档 |
| 验收 | 守恒律与解析极限；自带小型 Lanczos 精确对角化；提交 quick 档数值金标准。与 KadanoffBaym 示例的输出只做手动或开发脚本对照，不进自动测试 |
| 文档 | 英文 README 与 rustdoc；`docs/theory/` 下每种近似的英文理论推导；本计划用中文 |
| 包元数据 | 包名 `feynman`；作者沿用 KadanoffBaym 的 `Cargo.toml` |
| 版本管理 | 在 `../Feynman` 本地 git 仓库；不自动提交；v1 不配 CI |
| 推进节奏 | 每个阶段完成后停下，给出改动清单和测试证据，等用户验收 |

## 4. 架构

### 4.1 模块划分

```
feynman/
  Cargo.toml
  LICENSE
  rust-toolchain.toml
  src/
    lib.rs
    config/          自写 TOML 解析器、类型化配置、profile 合并
    model/           lattice、cluster、drive、vertex
    greens.rs        GreenSet
    kernels/         矩阵泡、逐点乘积、动量求和的累加核
    approximation/   trait SelfEnergy；hf、born2、gw、tpp、tph、migdal
    driver/          Matsubara、启动步、预估-校正传播、one-shot
    threading.rs     按 k 点的 std::thread 并行
    observables/     density、energy、current、spectrum、phonon
    output/          纯文本表格
    ed/              小型精确对角化
  src/bin/feynman.rs 单一入口
  configs/           示例 TOML
  tests/             集成测试与数值金标准
  scripts/           与 KadanoffBaym 对照用的开发脚本
  docs/
    plan.md          本文件（中文）
    theory/          英文理论推导
```

### 4.2 核心抽象（草案，P1 定稿）

- **`GreenSet`**：每个 k 点（或 q 点）一套 `ContourGreen` 的容器。提供 `KPointIdx`、`QPointIdx` 两种索引，以及动量运算 `k − q (mod 网格)`。统一 KB 步与库步的换算：KB 步 `n` 对应库步 `n − 1`，`0` 代表 Matsubara。
- **`trait SelfEnergy`**：所有近似的统一接口，用户可以实现自己的近似。大致提供三个入口：
  - 在给定步更新瞬时项（Hartree-Fock），写入 `h_eff(t)`；
  - 在给定步写出自能的两时部分（第 `n` 行与第 `n` 列），输入是当前的 `GreenSet`；
  - 在 Matsubara 部分变化时让近似重置自己的缓存。
- **驱动**：对任意 `SelfEnergy` 实现通用的三段循环：
  1. Matsubara 自洽：`Σ^M[G^M]` 与 `dyson_mat` 交替迭代，带混合；
  2. 启动步：`n = 1..k+1`，迭代调用 `dyson_start`，直到各步变化小于阈值；
  3. 传播：`extrapolate_timestep` 作预估；校正循环里更新瞬时项、重算 `Σ`、调用 `dyson_timestep_ws`；按前后两次 `G` 的距离判敛，受最大次数限制，可选线性混合。
- **工作区**：每个被求解对象各有一个 `DysonWorkspace` 或 VIE2 工作区；Matsubara 块变化时 reset。
- **团簇指标约定**：`idx = (site × n_orb + orb) × 2 + spin`。

### 4.3 约定

- 符号与 `i` 因子以库的 `bubble1`、`bubble2` 文档为准（已对照 NESSi 逐点验证）。每种近似在各自的理论文档里写出完整方程后再实现。
- 泡一律用矩阵乘积形式。只有二阶 Born 的在位 `U` 情形是逐点乘积，因为那里的顶角本来就是对角的。
- 与 KadanoffBaym 示例的逐点对照只在泡形式相同的情形成立：单格点、零跃迁，以及二阶 Born。

## 5. 阶段计划

每个阶段结束时都执行同一套检查：`cargo fmt --check`、`cargo clippy --all-targets -- -D warnings`、`cargo test`、release 档的 `cargo test --release`。下文各阶段的“验收”指在这套检查全绿之外还要满足的条件。

### P0 骨架、配置、输出与入口

- **任务**
  - 工程文件：`Cargo.toml`（包名 `feynman`、版本 0.1.0、edition 2024、作者 `Li Huang <huangli@caep.cn>`、`license = "GPL-3.0-or-later"`、依赖 `kadanoffbaym = { path = "../KadanoffBaym" }`、release profile 与 clippy 配置沿用 KadanoffBaym）；`rust-toolchain.toml`（stable）。
  - `src/lib.rs` 模块树，`#![forbid(unsafe_code)]`。
  - `config/`：TOML 子集解析器。支持表头、点分键、注释、字符串、整数、浮点、布尔、单行数组、行内表、表数组。类型化配置结构，`[profile.quick]` 与 `[profile.release]` 合并。缺键和类型错误要报出完整键路径。
  - `output/`：`write_table`，数值用 `kadanoffbaym::io::fmt_g17`，拒绝非有限值，临时文件加 rename 的原子写。
  - `src/bin/feynman.rs`：子命令 `cluster | lattice-gw | holstein | hubbard-holstein | kanamori`；全局选项 `--profile`、`--threads`、`--output-dir`。本阶段子命令只解析配置并打印摘要。
- **验收**：构建通过；解析器覆盖全部语法的单元测试；缺键、类型错误、重复键的报错测试；`feynman cluster <toml>` 能解析并打印配置摘要。
- **依赖**：无。

### P1 容器与自洽驱动

- **任务**：`GreenSet`；`SelfEnergy` trait；三段自洽循环；工作区管理；日志事件（阶段、步、迭代序号、误差）。用一个 `Σ = 0` 的空近似和一个给定 `Σ` 的测试近似来验证驱动。
- **验收**：`Σ = 0` 时驱动的结果与库的自由解逐分量一致到 10⁻¹²（多组参数，quick 与 release）；收敛判据、最大次数、混合三种行为各有单元测试。
- **依赖**：P0。

### P2 团簇模型、HF 与基础观测量

- **任务**
  - `model/cluster.rs`：格点、轨道、自旋到方阵指标的映射；跃迁表；在位能；`U_i(t)`、`V_ij(t)`、`μ(t)` 作为 `TimeFunction`。
  - `model/drive.rs`：阶跃、线性斜坡、光滑 sin² 斜坡。
  - `approximation/hf.rs`：Hartree 与 Fock 作为瞬时项写入 `h_eff(t)`。
  - `observables/`：各格点、轨道、自旋的密度；双占据数；动能、势能、总能量；粒子数与能量的守恒诊断。
- **验收**：`U = V = 0` 时与自由传播一致；粒子数守恒；驱动结束后总能量守恒；单格点 Hubbard 原子的 HF 结果与自洽解析解一致。
- **依赖**：P1。

### P3 团簇 2B 与精确对角化模块

- **任务**
  - `approximation/born2.rs`：在位 `U` 的二阶自能，显式自旋，用自写的逐点乘积核。
  - `ed/`：零依赖的小型精确对角化，支持格点数不超过 4 的自旋 Hubbard 团簇；给出密度、双占据数和选定格林函数分量。
  - `docs/theory/born2.md`。
  - quick 档金标准：2 格点链淬火。
  - `scripts/`：与 KadanoffBaym `chain_2b` 对照的开发脚本。
- **验收**：弱耦合标度（关联自能正比于 `U²`）；`U = 0` 回到自由解；驱动结束后粒子数与能量守恒；2 格点 Hubbard 的密度与双占据数与精确对角化一致；金标准回归通过；开发脚本报告与 `chain_2b` 的最大偏差。
- **依赖**：P2。

### P4 自写核

- **任务**
  - `kernels/bubble.rs`：矩阵泡 `P_ij = −i Σ_k A_ik(t,t') B_kj(t',t)`，覆盖 mat、ret、lmix、less 四个分量，按步写入行与列。
  - `kernels/hadamard.rs`：逐点乘积与按步累加，附带清零单步的操作。
  - `kernels/sum.rs`：动量求和的累加核。结果直接写入目的 k 点的行与列，不克隆轮廓函数。
  - 线程安全：核函数只接受不交叉的借用，并提供按目的 k 分块的入口。
- **验收**：对随机的 3×3、4×4 复双时函数，矩阵泡与“库的 `bubble1`、`bubble2` 逐元素循环求和”一致到 10⁻¹⁴；逐点乘积与累加核和朴素循环一致；8 线程并发调用的结果与单线程一致；记录与克隆式求和相比的基准数字。
- **依赖**：P1。可以与 P2、P3 并行。

### P5 团簇 GW

- **任务**：`approximation/gw.rs`。矩阵泡调用 P4 的核；W 的方程 `(1 − P·V) W = P·V` 用库的 VIE2 求解，瞬时相互作用的处理方式参照 `chain.rs` 与 `gw` 示例；`Σ = i G W`。为非局域 `V_ij` 预留接口。`docs/theory/gw.md`；金标准；与 `chain_gw` 对照的开发脚本。
- **验收**：单格点极限正确；守恒律；与 `chain_gw` 在单格点、零跃迁下逐点一致到 10⁻¹⁰；金标准回归通过。
- **依赖**：P3、P4。

### P6 团簇 TPP 与 TPH

- **任务**：`approximation/tpp.rs`（粒子-粒子对泡与梯子方程，通道符号为正）与 `approximation/tph.rs`（粒子-空穴泡与梯子方程，通道符号为负）；梯子方程都调用库的 VIE2。`docs/theory/tpp.md`、`tph.md`；金标准；与 `chain_tpp` 对照的开发脚本。
- **验收**：守恒律；弱耦合标度（`U²` 项与 2B 一致，`U³` 项与梯子展开一致）；与 `chain_tpp` 在形式相同的情形下逐点一致；金标准回归通过。
- **依赖**：P5。

### P7 非局域 V_ij

- **任务**：`model/vertex.rs`。把在位 `U` 与非局域 `V_ij` 统一成一个密度-密度型顶角矩阵；把 HF、2B、GW、TPP、TPH 改为经由顶角矩阵收缩。更新理论文档；金标准。
- **验收**：`V = 0` 时与 P3–P6 的结果逐位一致；只有 `V` 时守恒律成立；弱耦合标度正确；金标准回归通过。
- **依赖**：P6。

### P8 多轨道 Kanamori

- **任务**：顶角扩展到标准 Kanamori 的四类项（在位 `U`、`U'`、自旋翻转 `J`、对跃迁 `J`）；HF、2B、GW、TPP、TPH 全部支持。`docs/theory/kanamori.md`；金标准。
- **验收**：单轨道时与 Hubbard 的结果一致到 10⁻¹²；`J = 0` 时退化为密度-密度型，与 P7 的路径一致；弱耦合标度；守恒律；1–2 格点乘 2 轨道的小团簇与精确对角化一致；金标准回归通过。
- **依赖**：P7。

### P9 k 空间晶格模型（单线程）

- **任务**
  - `model/lattice.rs`：Bravais 格矢、基矢与轨道、倒格矢、均匀 k 网格与权重；由跃迁项（格矢与轨道矩阵元）构造 `h_k(t) = Σ_R t_R exp(i(k − A(t))·R)`。
  - Peierls 相位：高斯包络正弦脉冲 `E(t)`，`A(t) = −∫E dt`，积分用 Gregory 权重。
  - `V(q)` 与 `U(q)`。
  - k 空间的 HF、2B、GW；观测量 `n_k(t)`（按自旋与轨道）、总电流的 plain 与 peierls_corrected 两种、能量。
  - 与 KadanoffBaym `gw` 示例对照的开发脚本。
- **验收**：2、3、4 格点周期小环（k 点数等于格点数）在 `U ≠ 0` 时与精确对角化一致；守恒律；给出与 `gw` 示例的对照报告；记录 16×16、`nt = 400` 的单线程耗时与内存；金标准回归通过。
- **依赖**：P7。

### P10 按 k 多线程

- **任务**：`threading.rs`。用 `std::thread::scope` 把 k 点分成若干块；每线程独立的工作区与缓冲；每个校正迭代后同步；跨 k 的求和按固定顺序归约；`threads` 配置项，默认取可用核心数。实空间团簇保持单线程。
- **验收**：`threads = 1` 与 `threads = N` 的结果一致到 10⁻¹²；在目标机器上记录 16×16、`nt = 400` 的实测加速比（报告值，不设硬阈值）；库调用无数据竞争（已核实库里只有两处受互斥锁保护的全局缓存）。
- **依赖**：P9。

### P11 k 空间 T 矩阵

- **任务**：k 空间的 TPP 与 TPH，动量守恒近似。更新理论文档；金标准；小环精确对角化对照。
- **验收**：守恒律；小环与精确对角化一致；多线程等价性仍然成立；金标准回归通过。
- **依赖**：P6、P10。

### P12 晶格 Holstein Migdal 与 Hubbard-Holstein

- **任务**
  - 模型扩展：Holstein 在位耦合 `g(q)`（常数或解析式）；Einstein 声子或色散 `Ω_q`。
  - `D0,q` 由库的 `green_single_pole` 逐 q 生成（前置因子按约定核对）。
  - `Π_q = −2i g² Σ_k G_k G_{k+q}`，调用 P4 的核。
  - `D_q`：方程 `[1 − D0∗Π] D = D0`，其中的卷积 `D0∗Π` 与 `Π∗D0` 调用库的 `convolution_time_step`，再用库的 VIE2。
  - `Σ_k = i g² Σ_q D_q G_{k−q}`。
  - Hubbard-Holstein：2B 与 Migdal 相加。
  - 声子观测量：声子数、声子能量、声子谱的对角分量。
  - `docs/theory/migdal.md`；金标准；1–2 格点 Holstein（声子数截断）的精确对角化。
- **验收**：守恒律；弱耦合标度（自能正比于 `g²`）；1–2 格点 Holstein 与精确对角化一致；无驱动时声子数等于玻色-爱因斯坦占有数；金标准回归通过。
- **依赖**：P10。

### P13 one-shot

- **任务**：`driver/oneshot.rs`。以无相互作用 `G0` 为基点：Matsubara 部分用 `Σ^M[G0^M]` 解一次 `dyson_mat`；实时部分用 `Σ[G0]` 走启动步与时间步。覆盖全部近似与两种晶格表示。配置项 `mode = "self-consistent" | "one-shot"`。
- **验收**：与自洽结果在弱耦合下一致到相应阶；`U = 0` 时与自由解一致；每种近似的 one-shot 路径至少有一个测试。
- **依赖**：P8–P12。

### P14 谱函数与键电流

- **任务**
  - `observables/spectrum.rs`：`A_ij(k, ω; t_avg)`，经 Wigner 变换与加窗傅里叶；支持同一 k 块内轨道间的非对角分量。
  - `observables/current.rs`：实空间团簇的键电流。
  - 声子谱复用谱函数模块。
- **验收**：非相互作用时谱峰位于 `ω = ε_k`；积分和规则 `∫A = 1` 成立到 10⁻⁶；键电流在二聚体上与精确对角化一致；金标准回归通过。
- **依赖**：P12。

### P15 收尾

- **任务**：英文 README（构建、五个示例的运行步骤、输出说明、与 KadanoffBaym 和 NESSi 的关系、规模上限表）；金标准复核（逐个确认由哪个配置生成）；与 KadanoffBaym 示例的对照表（哪些逐点一致，哪些因约定不同只有定性一致）；公开 API 的 rustdoc 补全；清理。
- **验收**：按 README 的步骤能复现五个示例；`cargo doc` 无警告；quick 与 release 两档全绿；对照表完成。
- **依赖**：全部。

### 阶段依赖图

```
P0 → P1 → P2 → P3 → P5 → P6 → P7 → P9 → P10 → P11
        │         ↑              │        └→ P12
        └→ P4 ────┘              └→ P8
P13 依赖 P8–P12；P14 依赖 P12；P15 依赖全部。
```

## 6. 横切内容

### 6.1 测试与验收

- 分档：环境变量 `FEYNMAN_TEST_PROFILE=release` 切换到 release 档，默认 quick。
- 四类测试：
  1. 守恒律与解析极限；
  2. 小体系精确对角化；
  3. 数值金标准（`tests/golden/`，quick 档，由 Feynman 自己生成；更新金标准需要用户同意）；
  4. 线程等价性。
- 建议的容差（待确认）：release 档、阶数 5 时，驱动结束后 `|ΔN| ≤ 10⁻¹⁰`、`|ΔE| ≤ 10⁻⁸`；与精确对角化一致到 10⁻⁶，并随步长收敛。quick 档相应放宽。
- 每个阶段结束：跑完整套检查，给出改动清单与测试证据，停下等验收。

### 6.2 与 KadanoffBaym 的对照

- 只通过 `scripts/` 下的开发脚本或手动运行，不进自动测试。
- 覆盖 `chain_2b`、`chain_gw`、`chain_tpp`、`gw` 四个示例，quick 与 release 参数各一组。
- 逐点一致只在泡形式相同的情形成立（见 4.3 节）。其余情形在 P15 的对照表里说明差异来源。

### 6.3 文档

- 每种近似在实现它的阶段同步写英文理论文档：二阶 Born（P3）、GW（P5）、TPP 与 TPH（P6）、非局域顶角（P7）、Kanamori（P8）、Migdal（P12）。
- 理论文档写明完整方程、指标约定、符号约定和 `i` 因子。各阶段开始实现前先把方程草案交给用户审。

### 6.4 规模与性能预期

粗估，单带、`N_τ = 400`、每次 3 轮校正、`G + Σ + W` 各一套。可能相差数倍。

| 动量点 | `nt` | 稠密内存 | 串行耗时 | 16 线程耗时 |
|---|---|---|---|---|
| 16×16 | 400 | 3.9 GB | 分钟级 | 秒级 |
| 16×16 | 1000 | 17 GB | 约 2 小时 | 约 10 分钟 |
| 16×16 | 2000 | 59 GB | 约半天 | 约 25 分钟 |
| 32×32 | 400 | 16 GB | 约 45 分钟 | 约 3 分钟 |
| 32×32 | 1000 | 69 GB | 约半天 | 约 30 分钟 |

- 内存是硬约束：64 GB 的机器上建议总用量不超过约 50 GB。因此 v1 的实用上限约为 16×16 配 `nt = 1500`，或 32×32 配 `nt = 600`。
- 多线程只缩短时间，不减少内存。
- 多轨道时内存再乘 `d²`，时间乘 `d³`。
- P9 与 P10 实测后更新本表。

## 7. 风险与对策

| 风险 | 对策 |
|---|---|
| Kanamori 在 TPP/TPH 中的自旋与顶角约定出错 | 先写理论文档并经用户审阅；用极限检验：单轨道退化为 Hubbard，`J = 0` 退化为密度-密度型 |
| 多线程正确性 | 线程等价性测试；跨 k 求和按固定顺序归约；库已核实无数据竞争 |
| k 空间结果与 KadanoffBaym `gw` 示例有差异 | Feynman 显式处理自旋，约定不同时会有因子差异；用非相互作用极限和小环精确对角化定位差异来源 |
| KadanoffBaym 的 API 仍在变化 | 记录起始基线 `c9155a1`；API 变动导致编译失败时先报告再修 |
| 中等规模的内存超过 64 GB | P9、P10 实测后更新 6.4 节；必要时缩小示例规模 |
| 二阶 Born 之外的近似没有外部参考数据 | 守恒律、弱耦合标度、精确对角化三管齐下；理论文档先审后写 |

## 8. 待细化与待确认事项

1. 子命令 `lattice-gw` 是否改名为 `lattice`。它也承担 k 空间的 HF、2B、TPP、TPH。
2. TOML 的具体字段。P0 开始前给出草案。
3. 各近似的方程与符号约定。各阶段开始前以理论文档草案的形式给出。
4. 默认参数：求解阶数、收敛阈值、最大迭代次数、Matsubara 求解方法。
5. 驱动函数的具体形状清单。目前定为阶跃、线性斜坡、sin² 斜坡、高斯包络正弦脉冲。
6. 精确对角化覆盖的模型清单与容差。
7. 开发脚本的位置与形式。目前定为 `scripts/`。
8. one-shot 对 HF 的含义。建议统一定义为“以 `G0` 的密度算一次 Hartree-Fock 势并保持不变”。
9. 6.1 节的建议容差。
10. HODLR：v1 不做。P10 完成后安排秩诊断实验，再决定是否列为 v2。

## 附录 A：HODLR 与 QTT 调研结论

- **HODLR**：保留因果时间步进，内存 `O(r·N log N)`，时间 `O(r·N² log N + r²·N²)`。文献中 `N > 1200` 才比稠密快。换算到 `nt ≤ 2000` 时时间没有收益，内存只降 4–7 倍；`nt = 400` 时没有收益。只有二阶 Born 有自洽计算的先例，GW、T 矩阵、玻色函数都没有秩数据。零依赖 Rust 自写约 3000–4500 行。
- **QTT**：全局迭代或块时间步进加 DMRG 式求解。瓶颈是每次迭代的时间，比 NESSi 慢约 10 倍。轮廓上的 T 矩阵没有先例，从不压缩 k 或轨道。零依赖自研约 1–1.8 万行。
- **结论**：HODLR 列为后期候选，先测秩；QTT 不做。

## 附录 B：KadanoffBaym 积木事实

以下事实均为读码核实，供实现时参考。

- 库是通用数值内核，不含物理。模型、近似、自洽循环都在 `examples/` 和 `util/` 里。
- `bubble1`、`bubble2` 是逐元素且覆盖写的。所以泡与动量求和要在 Feynman 内自写。
- 所有求解器要求方阵（`src/` 里有 9 处 "must be square" 断言）。轨道维度是运行时值，1、2、4、8 有快速路径。
- 预估-校正：库的 `extrapolate_timestep` 外推 `G`；自能在每次校正里由外推后的 `G` 重算。KadanoffBaym 示例的校正次数是固定的，Feynman 改为带收敛判据。
- 库里只有两处全局状态：`Integrator` 权重表缓存（`src/weights/integrator.rs:40`）和 FFT 计划缓存（`src/fourier/fft.rs:376`），都由 `OnceLock<Mutex<…>>` 保护。没有 `static mut`、`thread_local` 或 `unsafe`。按 k 多线程不需要改库。
- moving 变体只有 ret 和 less，VIE2 的 moving 版只在窗口覆盖全部历史时才等价。v1 不使用 moving。
- 可直接调用的库函数：`dyson_mat`、`dyson_start`、`dyson_timestep_ws`、`DysonWorkspace`、`vie2_mat`、`vie2_start`、`vie2_timestep_ws`、`vie2_timestep_singular`、`convolution_time_step`、`green_single_pole`、`extrapolate_timestep`、`Integrator`、`kadanoffbaym::io`。
- 参考实现（只借鉴，不照搬）：`examples/hubbard/chain.rs`（2B/GW/TPP 图元与 VIE2 梯子的调用方式）、`examples/gw/main.rs`（Peierls 相位、W 的奇异核 VIE2、电流）、`examples/holstein/model.rs`（声子 Dyson 与 Migdal）。
