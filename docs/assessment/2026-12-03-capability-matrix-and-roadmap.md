# Feynman 能力矩阵与扩展方向评估

- 日期：2026-12-03
- 评估对象：Feynman（本地 `HEAD edb99c9`，工作树含 P15 未提交改动）
- 范围：代码能力矩阵、开源同类项目对比、未来 1–3 年技术方向
- 说明：外部项目状态核查截至 2026-12-03；成本/时间为判断，不是报价

---

## 结论先行

Feynman 已经越过了“示例代码”阶段：它是一个**以验收证据为核心、在弱到中等耦合区覆盖较广的 Kadanoff–Baym 双时微扰论引擎**。它真正稀缺的地方，不只是某个单独近似，而是把“模型 × 近似 × 驱动 × 观测量 × ED/守恒验收”纵向整合在一起。

但从工程成熟度看，它仍是 **0.1.0 的研究级工具**：内存受双时函数限制、无 MPI/GPU、无 HDF5/Python、无 checkpoint、无稳态/输运/DMFT，外部逐点验证目前主要集中在 2B 和 TPP。

一句话定位：

> **Feynman 最适合做“超快非平衡关联电子/声子动力学”的可信 KB 计算引擎与参考实现，而不是一个通用 DMFT/多体平台。**

---

# 一、代码能力矩阵

## 1.1 架构分层

| 层 | 关键模块 | 实际能力 |
|---|---|---|
| 配置/入口 | `src/config`, `src/app` | 自写 TOML 子集、类型化校验、profile 合并、CLI、退出码、错误诊断带键路径与行号 |
| 模型 | `src/model` | Hubbard 团簇、Kanamori 多轨道、k 空间晶格、Holstein、Hubbard–Holstein、驱动 |
| 近似 | `src/sigma` | HF、2B、GW、TPP、TPH、Kanamori 2B、k 空间各变体、Migdal、2B+Migdal |
| 求解 | `src/driver` | Matsubara 自洽、启动块、时间传播、Anderson 加速、one-shot、残差认证 |
| 数值 | `src/greens`, `src/kernels`, KadanoffBaym | ContourGreen、bubble、sunset、exchange、VIE2、Dyson |
| 观测/输出 | `src/observables`, `src/output` | 密度、能量、电流、声子、谱函数；文本表、原子写 |
| 参考/验证 | `src/ed`, `tests`, `docs/acceptance` | 精确对角化、golden、守恒漂移、线程等价、解析极限 |
| 运行层 | `src/run` | 从类型化配置构建 model/grid/approximation/driver/observables/output |

这个分层是清楚的，`SelfEnergy` trait 也是正确的扩展点。问题不在架构混乱，而在**能力边界和工程化深度**。

---

## 1.2 模型 × 近似矩阵

| 模型 | 表示 | 支持近似 | 关键限制 |
|---|---|---|---|
| Hubbard 团簇 | 实空间稠密块，显式自旋 | HF、2B、GW、TPP、TPH | 最大 24 个自旋轨道；TPP/TPH 只支持 on-site `U`；无自旋翻转单粒子项 |
| Kanamori 团簇 | 稠密多轨道块，显式自旋/轨道 | HF、2B | 含 `U`、`U'`、`J`、spin-flip、pair-hopping；**无 GW/TPP/TPH** |
| k 空间晶格 | 动量空间，每 k 点每自旋一个块 | HF、2B、GW、TPP、TPH | 任意维度/Bravais/基矢/轨道；但 `V` 只进 HF/GW，2B 无交换项，GW 只做自旋对称形式，TPP/TPH 只支持 `U` |
| Holstein 晶格 | k/q 空间 + 单声子支 | Migdal | 逐 q 的 `Ω_q`、`g_q` 可用，但单支、只耦合元胞总密度 |
| Hubbard–Holstein | 同上 | 2B + Migdal | 两部分相加，**无 U–g 交叉图** |

几个重要不对称：

- 团簇 GW 是显式自旋的；k 空间 GW 只做自旋对称形式。
- 团簇 2B 有交换项；k 空间 2B 没有交换项。
- 团簇 TPP/TPH 与非局域 `V` 不兼容；只有 2B/GW 支持 `V`。
- Kanamori 只到 2B，不能做 GW/T 矩阵。
- Hubbard–Holstein 是“2B + Migdal 相加”，不是完整的电子-声子-电子耦合理论。

---

## 1.3 近似能力矩阵

| 近似 | 图形/通道 | 自洽/守恒 | 顶点修正 | 主要限制 |
|---|---|---|---|---|
| HF | 瞬时 Hartree–Fock | 平均场 | 无 | 无两时关联 |
| 2B | 直接项 + 交换项（团簇） | Φ-可导，守恒 | 无 | 截断在 `O(U²)` |
| GW | RPA 屏蔽 | 自洽 | **无 U³ 顶点修正** | 弱耦合；缺二阶顶点 |
| TPP | 粒子-粒子 ladder | 自洽，守恒诊断 | 含 ladder `U³` | 只支持 on-site `U` |
| TPH | 粒子-空穴 ladder | 自洽，守恒诊断 | 含 ladder `U³` | 只支持 on-site `U`；自旋对称时等价于 GW |
| Kanamori 2B | sunset 图 | 与 HF 块一起守恒 | 无 | 只有 HF/2B |
| k-HF / k-2B / k-GW / k-TPP / k-TPH | 动量空间变体 | 同团簇对应项 | 同团簇 | k-2B 无交换；k-GW 自旋对称；k-TPP/TPH 只支持 `U` |
| Migdal | 电子-声子自能 | 屏教形式下能量守恒 | 无 e-ph 顶点修正 | 单声子支；Migdal 近似 |
| Hubbard–Holstein | 2B + Migdal | 两部分之和 | 无交叉图 | 不是完整联合近似 |

核心科学判断：

- **2B** 是最稳的基线，团簇有直接项和交换项，且与 KadanoffBaym 的 `chain_2b` 逐点一致到 `2.3e-15`。
- **GW** 是自洽 RPA，但缺 `U³` 顶点修正；与 KadanoffBaym `chain_gw` 只能 report-only，因为两边自旋/极化约定不同。
- **TPP/TPH** 是 ladder 重求和，补上了部分 `U³`；TPP 与 KadanoffBaym `chain_tpp` 逐点一致到 `2.2e-15`。
- **FLEX** 没有实现，但从公式上看，FLEX 可由现有的 2B、GW、TPP、TPH 四个核重组，属于“低成本精度升级”。
- **Parquet/DΓA/dual** 需要四时量和杂质顶点，和当前双时存储架构不兼容，不建议短期投入。

---

## 1.4 数值与求解能力

**做得好的地方**

- 三阶段驱动：Matsubara 自洽 → 启动块 → 预测-校正传播。
- Matsubara 支持 Fixpoint / CG / Fourier 三种求解器。
- 自洽循环有线性混合和 Anderson 加速；传播阶段有预测-校正和可选线性混合。
- 每个阶段结束做“重算 Σ + 拷贝后重解 + 比较”的非线性残差认证。
- 四个分量 `mat/ret/less/lmix` 都求解，greater 由 ret/less 重建。
- 时间积分阶数 1–5，Gregory 权重。
- 已实现 ED 参考：Hubbard ≤4 格点、Kanamori ≤8 自旋轨道、Holstein ≤2 格点；平衡 Lehmann `G(τ)` 和淬火实时演化。
- 观测包括密度、能量、键电流/总电流、声子位移/动量/占据、时间分辨谱函数。
- 验证包括守恒漂移、ED 极限、解析极限、12 个 golden、线程逐位等价、KadanoffBaym 交叉比对。
- P15 验收记录为 399 个测试通过；代码 `#![forbid(unsafe_code)]`，零外部依赖（只依赖 KadanoffBaym）。

**硬限制**

| 类别 | 现状 |
|---|---|
| 时间网格 | 均匀步长；无自适应；只有前向实时传播 |
| 初态 | 只能是有限温度巨正则平衡态；无非热初态/关联初态 |
| 温度 | 仅有限温度；无 `T=0` 路径 |
| 空间 | 团簇最大 24 自旋轨道；k 网格均匀，无对称性约化 |
| 并行 | 仅 k 点共享内存线程；实空间团簇单线程 |
| 内存 | 双时函数 `O(N_k N_t²)`；16×16、`nt≈1000` 约 29 GB，尚未实际跑通；32×32、`nt=1000` 约 115 GB，超过 64 GB 目标 |
| 实测规模 | GW 8×8、`nt=400` 为 17.8 min/5.84 GB；4 线程 7.1 min，加速 2.51×；12×12 单线程超过 1 h、13.1 GB |
| I/O | 纯文本；无 HDF5/NetCDF；无 Python 绑定；无 MPI/GPU |
| 工程化 | 无 checkpoint/restart；无 CI；path 依赖 `../KadanoffBaym`；未发布到 crates.io |
| 观测暴露 | 谱函数、双占据、ED 只在库 API；CLI 不输出 |
| 外部验证 | 2B/TPP 逐点；GW 因约定不同只 report-only；golden 未覆盖 lattice-GW/TPH、Hubbard–Holstein、脉冲场 |

**一个关键判断**

Feynman 当前的瓶颈**不是浮点性能，而是双时函数的内存和 O(N_t³) 的历史卷积**。在 64 GB/16 核工作站上，`16×16 × nt≈1000` 已经是上限附近；`32×32–64×64` 目标在现有稠密存储下基本不可达。

---

# 二、开源生态对比

## 2.1 最接近的四个项目

| 项目 | 语言/许可 | 状态 | 核心能力 | 与 Feynman 的关系 |
|---|---|---|---|---|
| **NESSi v2.0 / libcntr** | C++ / MPL-2.0 | v2.0.0 tag 已打，GitHub latest release 仍是 v1.0.3 | 等高线 GF、2B/GW/TPP、Migdal、uMig、Nambu、MPI、HDF5、移动窗口、稳态 | 同一算法族；Feynman 经 KadanoffBaym 移植自 NESSi。NESSi 是“库 + 示例程序”，Feynman 是“类型化配置 + CLI + 驱动 + 观测量 + ED + 验收” |
| **KadanoffBaym** | Rust / GPL-3.0 | 无 GitHub release，tag 到 v0.7.11 | Dyson/VIE2、卷积、移动窗口、稳态、伪粒子、DMFT 示例 | Feynman 的数值底座；Feynman 没有暴露移动窗口/稳态/伪粒子/DMFT |
| **KadanoffBaym.jl** | Julia / MIT | v1.5.0（2026-06） | 自适应变阶 Adams、极简 API、用户自定义自能 RHS | 同一方程，定位是“自适应积分器”；Feynman 有内置近似库，但没有自适应 |
| **H-NESSi** | C++ / MIT | 2026 年新项目，CPC 327 (2026) 110256 | HODLR + DLR、多轨道、自适应 SVD、OpenMP + MPI、超导示例 | 解决 Feynman 最痛的长时/内存问题；Feynman 没有低秩压缩 |

补充：

- **NEdyson**：C++/MIT，NESSi 时间步 + 虚轴 Legendre 网格，偏研究原型。
- **KeldyshED.jl**：Julia/GPL-3.0，Keldysh 等高线上的精确杂质 GF，适合做小体系参考解。
- **G12KBA**：C++/GPL-3.0，HF-GKBA 时间线性方案，适合长时/大体系，但丢失双时信息。
- **Cheers**：KBE + GKBA 时间线性，**非开源**，只提供合作。
- **NERSC GPU KB**：Fortran + OpenACC/CUDA，2B 自能 GPU 加速 100× 量级，但**未找到公开仓库**。

---

## 2.2 相邻生态

| 类别 | 代表 | 与 Feynman 的关系 |
|---|---|---|
| DMFT / 杂质求解器 | TRIQS、w2dynamics、EDIpack、pomerol、iQIST、ALPS | 基本是平衡态 CT-HYB/ED 求解器；TRIQS 的 inchworm 公开版也明确只做平衡态。它们不是 KB 实时传播代码 |
| 开放量子系统 | QuTiP、HierarchicalEOM.jl、QuantumDynamics.jl、TeNPy、ITensor | Lindblad/HEOM/路径积分/张量网络，方法类别不同；不是双时 KB 自能计算 |
| 输运/NEGF | libnegf、Kwant、ELEQTRONeX、LibNEGF.jl、NEGF-TDP-SCBA | 多为稳态、非相互作用、或受限的含时输运；完整“相互作用 + 电极 + 瞬态 KB”在开源中仍很少 |
| 符号/自动图形 | KeldyshContraction.jl | 自动 Wick 收缩到 1PI 自能，适合做“自动费曼图生成”的长期方向，但不是当前 Feynman 的重点 |

**关键结论：**

- 如果按“同一方程族”排序，最接近的是 **NESSi、KadanoffBaym、KadanoffBaym.jl、H-NESSi**。
- 如果按“完整应用层”排序，Feynman 的 TOML/CLI/驱动/观测/ED/验收组合在开源中是比较少见的。
- 如果按“强关联/输运/DMFT”排序，Feynman 明显不在第一梯队，也不应该短期去追。

---

## 2.3 Feynman 的优势

1. **纵向整合度高**
   - 大多数开源 KB 代码是“库 + 示例”，用户要自己写驱动、观测量、输出、配置。
   - Feynman 提供类型化 TOML、CLI、run 层、观测、输出、错误诊断，开箱即用程度明显更高。

2. **KB 范围内的模型/近似覆盖面宽**
   - 团簇 + k 空间 + 多轨道 Kanamori + Holstein + Hubbard–Holstein。
   - HF/2B/GW/TPP/TPH/Migdal 都在一个代码里。
   - 驱动支持 `h(t)`、`U(t)`、`V(t)`、`J(t)`、`μ(t)`、`g(t)` 和 Peierls 场。

3. **若干组合在开源中少见**
   - 在本轮核查范围内，**没有发现同时提供 TPP + TPH 且在 k 空间的开源 KB 库**。
   - **没有发现同类开源 KB 代码提供 Kanamori 多轨道 2B（含 spin-flip/pair-hopping）**。
   - **没有发现 Hubbard–Holstein `2B + Migdal` 的同类开源实现**。
   - 这些是真实的差异化点，但要注意“未发现”不等于“绝对不存在”。

4. **验证深度是差异化**
   - 1e-12 golden、ED 参考、解析极限、守恒漂移、线程逐位等价、与 KadanoffBaym 的逐点比对。
   - 多数同类项目只有内核级单元测试或少量参考数据；Feynman 的“验收即证据”是明显优势。

5. **Rust 的安全性和零依赖**
   - `#![forbid(unsafe_code)]`、零外部依赖，在 KB 领域很少见。
   - 对长期维护、可移植性、嵌入其他 Rust 工具有利。

6. **ED 参考内置**
   - 小体系可以直接给近似做基准；这是很多 KB 代码没有的。

---

## 2.4 Feynman 的劣势

1. **没有强关联/杂质/DMFT**
   - 无 DMFT、无 NCA/OCA、无 CT-HYB、无张量网络杂质求解器。
   - 这限制了它进入强关联、Mott、超导、多轨道关联等主流问题。

2. **没有开放体系/输运**
   - 只有内建电流，没有电极自能、没有 Meir–Wingreen、没有 Landauer 输运。
   - 这是与 NEGF 生态最大的能力缺口。

3. **没有超导/自旋轨道耦合**
   - 无 Nambu 结构、无反常 Green 函数。
   - 单粒子哈密顿量自旋无关，无自旋翻转/自旋轨道项。

4. **没有顶点修正/Parquet/DΓA/FLEX/TOA**
   - GW 缺 `U³`；Migdal 无 e-ph 顶点修正。
   - 这限制了强耦合和精确基准能力。

5. **没有稳态/Floquet/非热初态**
   - 只有平衡初态 + 前向实时传播。
   - 无 NESS、无周期稳态、无关联初态。

6. **规模和 HPC 不足**
   - 无 MPI、无 GPU；团簇单线程；k 点线程是静态分块 + 每次 `std::thread::scope` 起停。
   - 内存是硬墙：16×16、`nt≈1000` 约 29 GB；32×32、`nt=1000` 约 115 GB。

7. **互操作和工程化不足**
   - 纯文本、无 HDF5、无 Python、无 crates.io 发布、无 CI、无 checkpoint。
   - path 依赖 `../KadanoffBaym`，安装和分发摩擦大。
   - GPL-3.0-or-later 对学术友好，但对商业嵌入不如 MIT/Apache 有吸引力。

8. **外部逐点验证有限**
   - 2B/TPP 与 KadanoffBaym 逐点一致；GW 因约定不同只 report-only。
   - golden 未覆盖 lattice-GW/TPH、Hubbard–Holstein、脉冲场等。

---

# 三、值得拓展的方向与技术

下面按“优先级”排序。成本估算基于 ~40k 行 Rust 代码的现状，属于判断，不是报价。

## 3.1 优先级总表

| 优先级 | 方向 | 科学/工程价值 | 成本 | 风险 | 定位 |
|---|---|---|---|---|---|
| **P0** | 接入 KadanoffBaym 已有的移动窗口/截断传播 | 直接缓解内存/时间墙 | 中低（2–4k 行） | 中：截断误差、初态关联项 | 必须做 |
| **P0** | HDF5 输出 + Python 绑定 | 采用率、跨代码基准、后处理 | 低–中（2–4k 行） | 低 | 必须做 |
| **P0** | 暴露谱函数/双占据/更多观测量到 CLI | 直接提升可用性 | 低（1–2k 行） | 低 | 高性价比 |
| **P0** | CI + checkpoint/restart + 发布 | 工程可信度 | 低–中 | 低 | 必须做 |
| **P0** | 跨代码基准 + 离散化误差条 | 验证差异化 | 低（1–2k 行） | 低 | 高性价比 |
| **P1** | TOA、FLEX、守恒 one-shot | 精度升级，复用现有核 | 低–中（每个 0.5–3k 行） | 低–中 | 中等差异化 |
| **P1** | tr-ARPES、光学电导、自旋/动量分辨输出 | 对接实验 | 中（1–3k 行） | 低 | 中等差异化 |
| **P1** | 团簇并行 + 线程池/更好的负载均衡 | 性能 | 低–中 | 低 | 工程优化 |
| **P2** | NEGF 电极/Meir–Wingreen | 新物理类别 | 中（3–6k 行） | 中：依赖移动窗口 | 中等差异化 |
| **P2** | HODLR 低秩压缩 | 长时/大体系 | 高（8–15k 行） | 高：需改库 | 长期差异化 |
| **P2** | MPI k 点分布式 | 集群扩展 | 中 | 中：与零依赖/`forbid(unsafe)` 冲突 | 按需 |
| **P2** | GPU | 大规模加速 | 高 | 高：Rust GPU 生态不成熟 | 暂缓 |
| **不建议** | Parquet、DΓA、dual fermion/boson、轮廓 QMC、张量网络杂质、全局迭代、QTT、混合精度 | — | 很高 | 很高 | 1–3 年不做 |

---

## 3.2 先解决内存/时间：移动窗口优先，HODLR 后置

**移动窗口/截断传播是最高性价比的方向。**

原因：

- KadanoffBaym 已经有 `dyson/moving.rs`、截断 VIE2、moving bubble。
- NESSi 2.0 已经把内存截断做到 `O(N_t N_c²)`、内存 `O(N_c²)`。
- Feynman 只需要在近似层提供截断版本、在残差检查里用截断核、并做 `N_c` 收敛研究。
- 风险是：Migdal 的长寿命声子、GW 的长寿命 W 可能收敛慢；截断 Dyson 不含混合初始关联项，必须量化。

**HODLR 是长期方向，但不要现在从零写。**

- Kaye & Golež 2020：`O(N³) → O(N² log N)`、内存 `O(N²) → O(N log N)`；Falicov–Kimball 262,144 步在笔记本上约 1 天、<4 GB。
- H-NESSi 2026 已经把 HODLR + DLR + MPI 做成可用实现。
- 对 Feynman 来说，正确顺序是：**先测现有 G/Σ 的 HODLR 秩**，再决定是否自研；如果秩不低，HODLR 收益有限。
- 自研成本高，且要改 KadanoffBaym 的存储布局；建议以 H-NESSi 为参考/合作对象，而不是重复造轮子。

**QTT/TCI 暂不做。**

- 2024–2026 有进展，但全局更新 KBE 的迭代次数多且不稳定；PLAN 已列为范围外。
- 每年复审一次即可。

**自适应步长暂缓。**

- KadanoffBaym.jl 的 Adams 自适应很有吸引力，但它要求非均匀网格贯穿全部求积权重，等于重写时间网格。
- 更便宜的替代是“分段均匀网格”，但优先级低于移动窗口。

---

## 3.3 互操作与采用率：HDF5 + Python + CI

这是**对采用率提升最大**的方向，技术风险最低。

建议：

1. **HDF5 输出**
   - 新增 `feynman-io` workspace 成员，`hdf5` feature。
   - 输出 schema 带版本号：模型、网格、近似、G/Σ 分量、观测量、配置哈希。
   - 如果能兼容 NESSi 的 HDF5 布局，可以直接复用它的 Python 后处理工具；但布局需要先核实。

2. **Python 绑定**
   - PyO3 0.30 + maturin 1.16 + rust-numpy 0.30。
   - 优先暴露：`resolve`、`execute`、`read_block`、`spectral_function`、`GreenSet` 只读视图。
   - 返回 NumPy 视图而不是拷贝，避免双时数组复制。
   - 不建议把整个 driver 做成 Python 回调；先做“配置 + 运行 + 读结果”的窄接口。

3. **发布与 CI**
   - 发布 `feynman` 和 `kadanoffbaym` 到 crates.io（如果许可证和作者允许）。
   - GitHub Actions：fmt、clippy、quick test、release test、doc。
   - 至少一个最小示例的 CI 冒烟测试。
   - 版本化 release notes。

4. **TOML 兼容性**
   - 当前自写 TOML 子集拒绝多行数组、字面字符串等合法 TOML。
   - 可选加 `serde` + `toml` feature，保留零依赖默认路径；或者至少提供 `feynman fmt`/转换工具。

5. **Checkpoint/restart**
   - 保存 `G`、`Σ`、当前步、配置哈希、随机种子/版本。
   - 对 `nt=1000–2000` 的长跑，这是必需功能。

---

## 3.4 观测量：从“能算”到“能对接实验”

Feynman 已经有很好的双时数据，但暴露不够。建议优先加：

1. **tr-ARPES**
   - 现有 Wigner 谱函数加探测窗权重即可。
   - 公式直接作用于双时 `G(k,t,t')`；k 空间晶格天然支持。
   - 输出：`A(k, ω, t_probe)`，带探测包络和能量/动量分辨。

2. **光学电导**
   - 计算双时流-流关联，Kubo 公式。
   - 先做线性响应，再做泵浦-探测；加 f-sum rule 检查。
   - 这是 KB 相对 GKBA 的优势领域。

3. **双占据**
   - 库里有 `double_occupancy` / `double_occupancy_total`，但 CLI 不输出。
   - 直接加到 `density.txt` 或独立文件，成本极低。

4. **自旋/动量分辨输出**
   - 当前 lattice 的 `density.txt` 对自旋求和；建议增加自旋分辨和 k 分辨文件。
   - 对磁性、自旋动力学、自旋极化输运都必要。

5. **和则/守恒运行时诊断**
   - 当前 drift 是事后诊断；建议增加：
     - 连续性方程残差（密度变化 vs 电流散度）；
     - FDT 有效温度；
     - 谱函数求和规则；
     - 光学电导 f-sum。
   - 这些比单纯 drift 更能说明“结果是否可信”。

6. **ED 子命令**
   - `feynman ed` 可以直接给小型基准，不需要用户写 Rust。
   - 不是核心，但对教学/验证很有用。

---

## 3.5 近似升级：TOA/FLEX/守恒 one-shot 最划算

**建议做：**

1. **TOA（三阶）**
   - 与 2B 同阶的卷积成本。
   - 文献显示小 `U` 下 TOA/FLEX 往往比 GW 更准；非半满时 TOA 尤其好。
   - 需要写三阶核，但可以复用现有 bubble/sunset 结构。

2. **FLEX**
   - 公式上 FLEX 可由现有 2B、GW、TPP、TPH 四个核重组：
     `FLEX = -2·G_2B + G_sGW + G_Tpp + G_Tph`。
   - 这是“低成本、高可见度”的升级，因为四个核都已经有了。
   - 需要仔细处理自旋/通道因子和双重计数。

3. **守恒 one-shot**
   - 当前 one-shot 明确不守恒，drift 约 `7e-2`。
   - PRX 13, 031026 (2023) 指出：Φ-可导自能即使在另一输入 `G` 上求值，只要与同一输入 `G` 卷积，仍可守恒。
   - 也就是说，把 one-shot 的碰撞积分写成 `G0 Σ[G0] G0` 形式，可能用很小代价得到“守恒 one-shot”。
   - 这是一个很有吸引力的差异化功能：比自洽快得多，又不像当前 one-shot 那样 drift 很大。

4. **非平衡 TPSC（ later ）**
   - 带和则约束和 Mermin–Wagner，适合磁性/弱耦合强关联。
   - 但每个时间步要做多维 Newton 求根 + BSE，成本高；建议在 TOA/FLEX 之后再考虑。

**不建议短期做：**

- Parquet、DΓA、dual fermion/boson：需要四时量或杂质顶点，和当前双时存储不兼容。
- 轮廓 QMC：动力学符号问题未解。
- 张量网络杂质求解器：进展快，但有 `|U| t_max` 等硬限制，且 DMFT 是另一个项目。
- 全局迭代 KB 求解器：作者自己说还不能与时间步进竞争。

---

## 3.6 开放体系/输运：有吸引力，但必须先有移动窗口

输运是最能扩展问题类别的方向，但也是最容易失控的方向。

建议的最小路径：

1. **电极自能抽象**
   - 新增 `LeadSelfEnergy` 或 `Bath` trait，把 `Σ_lead(t,t')` 作为可插拔项。
   - 先做宽带宽限（WBL）和平衡电极；再做有限带宽。
   - Dyson 结构不变，`Σ = Σ_int + Σ_lead`。

2. **Meir–Wingreen 电流**
   - 先做时间依赖的 Meir–Wingreen，再做稳态极限。
   - 需要处理 `t=0` 接入电极的瞬态和初始关联项。

3. **前置条件**
   - 移动窗口/截断传播必须先做，否则长瞬态会把内存吃光。
   - 需要 FDT/电流守恒/规范不变性的运行时诊断。

4. **风险**
   - 与 PLAN 的“开放体系”范围外条款冲突，需要先改 PLAN。
   - 完整“相互作用 + 电极 + 瞬态 KB”在开源中只有 Cheers（非开源）；这是一个真实空白，但也是硬骨头。

---

## 3.7 HPC：先团簇并行，再 MPI，GPU 最后

1. **团簇并行**
   - 当前团簇单线程；d=8 的 Kanamori 2B 约 7.5 s，d=24 会更久。
   - 可以用 `rayon` 或现有 chunk 机制并行矩阵块/矩阵乘。
   - `faer` 0.24 是纯 Rust 的稠密线代，适合替代手写小块乘法。

2. **线程池**
   - 当前每个相位 `std::thread::scope` 起停线程，静态连续分块。
   - 改成持久线程池 + 动态任务队列，减少 spawn 开销和负载不均。
   - 这是低风险优化，不需要改算法。

3. **MPI**
   - k 点分布式是自然的；NESSi/H-NESSi 已经证明可行。
   - Rust 的 `mpi` (rsmpi) 0.8.2 可用，但需要 libclang/libffi，且与“零依赖/`forbid(unsafe_code)`”冲突。
   - 建议做成可选 feature 或独立 `feynman-mpi` crate，核心保持安全/零依赖。

4. **GPU**
   - NERSC 的 KB GPU 结果显示 2B 自能可加速 100× 量级，但碰撞积分只有 15–19×（访存受限）。
   - Rust GPU 生态仍不成熟：CUDA Rust 自述“early-stage / expect bugs”，`std::offload` 仍是 nightly 实验。
   - 本机无 GPU，目标又是工作站；建议暂缓，只做“内核纯函数化、批量历史 API”的准备。

5. **混合精度**
   - 没有找到 KB/NEGF 的可靠收益证据；高阶求积和长时累积对舍入敏感。
   - 不建议做计算端降精度；如果要做，优先输出端 ZFP 压缩。

---

## 3.8 验证与 UQ：把“验收”做成外部可信度

Feynman 的差异化是“验收即证据”，可以进一步强化：

1. **跨代码基准**
   - 复现 Joost et al. 2026（CPP）的 2B/GW 淬火对比：KBE、GKBA、NEGF-QF vs DMRG。
   - 这是现成的外部基准，能直接证明 Feynman 在中短时的可靠性。

2. **FDT 有效温度**
   - 对无驱动系统，从 `G^</G^R` 提取有效温度，判断是否热化。
   - 比单纯 drift 更有物理意义。

3. **和则/Ward 恒等式**
   - 谱函数求和规则、光学电导 f-sum、粒子数和则。
   - Ward 恒等式在 KB 中数值检验不成熟；可以作为探索项，不要承诺。

4. **离散化误差条**
   - 对 `h`、`order`、`ntau` 做加倍/减半，报告误差条。
   - 这比单一 golden 更能说明“数值可信”。

5. **CI 中的小基准**
   - 把 2B/TPP 的 KadanoffBaym 逐点比对放进 CI（如果依赖可用）。
   - golden 只在 owner 同意下再生，但可以每日跑一次只读比对。

---

# 四、建议路线图

## 0–12 个月：把“可用/可信/可扩展”补齐

1. **移动窗口/截断传播**
   - 接入 KadanoffBaym 的 moving Dyson/VIE2/bubble。
   - 对 2B、GW、TPP、Migdal 做 `N_c` 收敛研究。
   - 用现有全传播结果和 golden 做回归。

2. **HDF5 + Python**
   - `feynman-io`（HDF5 feature）+ `feynman-py`（PyO3/maturin）。
   - 先支持配置、运行、读 G/Σ/观测量。
   - 输出 schema 版本化。

3. **观测量暴露**
   - CLI 输出双占据、谱函数、自旋/k 分辨密度。
   - 加 tr-ARPES 探测窗和光学电导原型。

4. **工程化**
   - CI、checkpoint/restart、crates.io 发布、release 流程。
   - 线程池/负载均衡；消除每步完整轮廓拷贝和 `Integrator::new` 的重复分配。

5. **验证**
   - 复现 Joost 2026 的 2B/GW 基准。
   - 加 FDT 有效温度、和则、离散化误差条。

## 12–36 个月：按需求选择 1–2 条主线

- **主线 A：长时/大体系**
  - HODLR 可行性探针 → 与 H-NESSi 合作/参考 → Rust 实现。
  - MPI k 点分布式。
  - GPU 仅在出现明确集群/GPU 用户时启动。

- **主线 B：物理广度**
  - TOA、FLEX、守恒 one-shot、TPSC。
  - NEGF 电极/Meir–Wingreen。
  - Nambu 超导、自旋轨道耦合（按用户需求）。

- **主线 C：实验对接**
  - tr-ARPES、光学电导、泵浦-探测、自旋/动量分辨谱。
  - 与实验组的数据格式/工作流对接。

---

# 五、总体建议

1. **不要试图把 Feynman 做成通用 DMFT 平台。**
   - DMFT/杂质求解器是另一个项目，成本和风险都很高。
   - Feynman 的优势在“双时 KB + 弱到中等耦合 + 超快动力学 + 验收证据”。

2. **短期最高 ROI 是互操作和观测量，不是新近似。**
   - HDF5 + Python + CI + checkpoint + 谱函数/双占据输出，会显著提升采用率和可验证性。
   - 这些工作不改变物理，风险低。

3. **中期最值得做的物理升级是 TOA/FLEX/守恒 one-shot。**
   - 它们复用现有核，成本可控，能明显提升精度和功能。
   - Parquet/DΓA/dual/QMC 不建议在 1–3 年内碰。

4. **长期真正的瓶颈是内存，不是浮点。**
   - 移动窗口先做；HODLR 后置；QTT 暂缓。
   - 如果目标是 32×32–64×64 k 点，必须走低秩压缩/分布式，而不是只靠多线程。

5. **如果目标是开源采用率，优先解决“安装/数据/脚本”三件事。**
   - crates.io 发布、HDF5、Python、CI、示例 notebooks。
   - 当前 path 依赖、纯文本、无 Python，是采用率的最大摩擦。

---

## 证据与不确定性

- 代码事实来自本地 `HEAD edb99c9`（P15 收尾，工作树有未提交改动）；行号与模块以当前工作树为准。
- 外部项目状态核查日期为 2026-12-03；部分仓库的 release/tag 信息不完整，尤其是 NESSi v2.0 的 tag 与 GitHub release 不一致、H-NESSi 的发布 tag、ITensorMPS 的当前版本。
- “未发现某能力”只代表本轮核查范围，不代表绝对不存在；尤其是 TPH、Kanamori 2B、Hubbard–Holstein 的“稀缺性”应表述为“在已核查的开源项目中未发现”，而不是绝对断言。
- 成本/时间估算为判断，不是报价；HODLR 和 NEGF 输运的估算不确定性最大。

**主要依据：** Feynman `README.md`、`PLAN.md`、`docs/theory/`、`docs/acceptance/`；NESSi 2.0（arXiv:2605.02606，CPC 2026）；H-NESSi（arXiv:2604.05319，CPC 327, 110256）；KadanoffBaym（Rust，v0.7.x）；KadanoffBaym.jl（v1.5.0）；TRIQS/TPRF 4.0.x；H-NESSi/Kaye–Golež HODLR 工作；Joost et al. CPP 2026 跨代码基准；PRX 13, 031026 (2023) 关于守恒 one-shot 的论述。
