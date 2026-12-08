# Feynman 能力矩阵复查与缺口决定（2026-12-07）

| 项目 | 内容 |
|---|---|
| 日期 | 2026-12-07 |
| 基线 | 评估时 Feynman `1eed2a9` 加未提交的 v2/v3 改动（71 个修改、75 个未跟踪文件，约 2.2 万行 Rust 改动），KadanoffBaym `9ba596d`；v2/v3 已于 2026-12-07 15:33 由负责人提交（HEAD `e1daf09`） |
| 方法 | 只读代码复查；文档、注释与既有评估一律不作证据 |
| 实测 | `env -u FEYNMAN_TEST_PROFILE cargo test`（quick 档）：645 通过、0 失败、23 忽略；release 档见 PLAN.md 第 10 节的门禁记录 |
| 后续 | v4 计划 `.omo/plans/feynman-v4-capabilities.md`；PLAN.md 第 10 节 |

---

## 结论先行

Feynman 的“模型 × 近似 × 驱动 × 观测量 × 验收”纵向整合在弱到中等耦合区已经完整：五个子命令、18 种近似组合、18 类观测量、29 个 golden，quick 档全绿。v2/v3 之后，12-04 复审列出的 28 条缺口大部分已关闭。

本轮从代码里重新读出 43 条缺口（G1–G43），v4 方案评审中又发现 1 条（G44，补在 A 类表里），分五类：

1. **已交付功能内部的洞（30 条）**：最重的是辅助 VIE2 没有收敛判据、运行失败即全丢、两粒子量算了却看不到、没有 Zeeman 项导致自旋分辨观测量空转。
2. **库里现成但没接的（3 条）**：移动窗口与稳态求解、线性代数与随机数例程、`from_dos`。
3. **测试与工程（8 条）**：release 档的 golden 检查空转、误差表只写不断言、慢测试、scripts 不在任何构建里。
4. **流程（1 条）**：四天的 v2/v3 成果没有进版本库。
5. **计划范围外的大项**：负责人决定本轮全部不纳入。

负责人逐组做了决定（第四节）：第 1–8 组几乎全做，计划外项目维持范围外。

---

## 一、取证方式

- `src/driver/*`、`src/greens.rs`、`SelfEnergy` trait、命令行入口、`run::execute`、`run/lattice.rs`、各 `mod.rs` 逐行读过；其余约 3.8 万行由 8 个并行代理分片清点，每条结论带 `文件:行号`。
- 下文证据栏里的 ★ 表示该条我亲自回到代码核对过；没有 ★ 的行号来自分片清点（代理逐行读过并引用了代码行），没有逐条复读。
- 两轮提问之后，为写计划又核对了 PLAN.md 全文、v3 方案文件、`tests/born2.rs` 与 `tests/kanamori_third.rs` 的相关用例、TOML 裸字规则，以及 KadanoffBaym 的 `dyson`/`vie2`/`from_dos` 签名。

## 二、能力矩阵（代码现状）

### 2.1 模型层

| 模型 | 表示 | 代码支持 | 代码里的硬限制 |
|---|---|---|---|
| `[cluster]` | 实空间稠密块，指标 `(site·n_orb+orb)·2+σ` | 任意 sites/orbitals；在位能、`i<j` 实跳跃（可带键矢量）、`U_i(t)`、非局域 `V_ij(t)`、`μ(t)`；驱动靶 `onsite.i/hopping.k/u.i/v.k/mu`；5 种驱动形状 step/linear/sin2/pulse/periodic；Peierls 脉冲 | 自旋轨道总数 ≤ 24 ★（`model/cluster.rs:66`）；键矢量只用第一笛卡尔分量 ★（`model/cluster.rs:537`） |
| `[kanamori]` | 同上 | `U, U', J`、轨道间跳跃、`v` 键 | 同一 site 两轨道的 `U'/J` 取平均（`model/kanamori.rs:229-230`）；不接受 `field` ★（`config/cluster.rs:344`） |
| `[lattice]` | 动量空间，Γ 心均匀网格，每 k 每自旋一个 `n_orb×n_orb` 块 | 任意维数、任意非奇异格矢、基矢位置、每 site 轨道数 ≥ 1；`[lattice.field]` 高斯包络正弦脉冲 | 全 BZ 无对称约化 ★（`greens.rs:65-129`）；脉冲只沿第一笛卡尔轴 ★（`model/lattice.rs:633`）；固定 2 自旋 ★（`greens.rs:31`） |
| `[holstein]` | lattice + 每 q 一支声子 | `ω_q`、`g_q` 逐点可给 | 只耦合元胞总密度；`u/v` 必须为 0；`ω` 不可驱动 ★（`config/cluster.rs:84-99`） |
| `[hubbard-holstein]` | 同上 | `U`（2B）+ 声子（Migdal）+ `U g²` 交叉图 | 不接受 `v`；声子不能与 GW/梯子/FLEX/TOA 组合 ★（`config/holstein.rs:45-50`） |

共同限制：初态只有有限温平衡巨正则；没有任何自旋相关的单粒子项；实跳跃；运行层写死自旋块布局（团簇 Dense、晶格 Diagonal ★，`run/grid.rs:73-75, 139-141`）。

### 2.2 近似层

证据：`run/approximation.rs:94-141, 222-240` ★，`config/cluster.rs:74, 78`、`config/lattice.rs:29`、`config/holstein.rs:45, 50` ★。

| | hf | 2b | gw | tpp | tph | flex | toa | migdal | 2b+migdal | +cross |
|---|---|---|---|---|---|---|---|---|---|---|
| cluster | ✓ | ✓ U,V | ✓ U,V | ✓ U；V 走对基 | 同 tpp | ✓ 仅 U、单轨道/site | 同 flex | – | – | – |
| kanamori | ✓ | ✓ 满顶角 | ✓ 只屏蔽密度部分 | ✓ 满顶角 | ✓ 对角密度梯级 | ✓ pp+ph(满核) −2·2B，无独立密度道 | ✓ pp+ph 截断链 −2·2B | – | – | – |
| lattice | ✓ U,V | ✓ U,V | ✓ U,V（自旋平均泡 ★） | ✓ U；V 走对基 | 同 tpp | ✓ 仅 U、每元胞单轨道 | 同 flex | – | – | – |
| holstein | – | – | – | – | – | – | – | ✓（`D` 由裸泡泡重整 ★） | – | – |
| hubbard-holstein | – | 作 2B 部分 | – | – | – | – | – | 作 Migdal 部分 | ✓ | ✓ |

one-shot 对任意近似可用（`driver/oneshot.rs:137` ★），基点固定为自由传播子。

### 2.3 求解器层（全部 ★）

| 能力 | 状态 | 证据 |
|---|---|---|
| Matsubara 解法 | fixpoint / cg / fourier 可配；后两者没有任何集成测试 | `driver/context.rs:53-59` |
| Matsubara 自洽环 | 线性混合 + Anderson | `solve.rs:180-231` |
| 启动块 | 不动点，无混合无加速 | `solve.rs:282-318` |
| 传播 | 预测-校正，不动点 + 可选线性混合 | `solve.rs:360-412` |
| 残差检查 | 每个被接受的 stage/step 多算一次 Σ 和一次 Dyson 解，不可关闭 | `solve.rs:421-456` |
| 方程残差 | `dyson_residual`/`vie2_residual` 已实现，生产路径不调用 | `residual.rs:258, 421` |
| 并行 | 按 block 静态分块，每个并行区重新 spawn；团簇恒单线程 | `threading.rs:38-119` |
| 网格与续算 | 固定步长、全历史；无 checkpoint、无热启动 | `solve.rs` 全篇 |

### 2.4 观测量与输出

18 个名字，支持矩阵见 `config/observables.rs:230-279` ★；单轨道限制作用于 `tr_arpes`/`self_energy`/`tr_pes`（以及 lattice 类的 `quasiparticle`）；`ldos`/`dos`/`quasiparticle` 只取一个探针步 ★（`config/observables.rs:186-197`）。标准输出 `density/energy/current/phonon.txt` 与 `[output]` 的 G 块/元素；输出只有 17 位文本表，文件里没有有效配置。

### 2.5 数值核与对 KadanoffBaym 的使用

自写核是逐元素标量循环，矩阵乘与 FFT 用库的；唯一依赖是 `kadanoffbaym`。库的移动窗口（`dyson_moving_timestep`、`vie2_moving_timestep`）、稳态（`dyson_steady`）、`linalg::{eigh, mat_inv, expm}`、`math::rng`、`from_dos` 在 `src/` 里零引用 ★。

### 2.6 精确对角化参考

Hubbard ≤ 4 site（可含 `V`）、Kanamori ≤ 8 自旋轨道（无 `V`）、Holstein ≤ 2 site ★；Jacobi 实对称；巨正则；Lehmann `G(τ)` 与淬火到常量哈密顿量后的 `G^R(t,t')`。只被 tests 与 scripts 使用。

### 2.7 验证覆盖

每个“模型 × 近似”组合都有守恒律用例；有限耦合的 ED 阈值覆盖 lattice 7 种近似、Kanamori gw/tpp/tph、Migdal/Hubbard-Holstein；29 个 golden 都有测试读取（但只在 quick 档比对）；与 KadanoffBaym 示例的对照只在 `scripts/`。

## 三、缺口清单

### A. 已交付功能内部的缺口

| 编号 | 缺口 | 证据 |
|---|---|---|
| G1 | 辅助 VIE2 没有收敛判据：`NFIXPOINT = 12` 硬编码，`vie2_mat` 不返回状态，`SolveError` 在 `src/` 里没有构造点，所有 `Result` 都是 `Ok`；模块说明里“辅助求解残差超限即报错”不存在 | ★ `ladder.rs:52, 219-230, 240`；`sigma/mod.rs:21-22` |
| G2 | `run.drift_n` 以 t=0 为基准，文档与 README 写的是相对 `N^M`；启动块造成的 `N(0) − N^M` 不进任何诊断量 | ★ `run/lattice.rs:64, 72, 159`；`run/execute.rs:39-41` |
| G3 | 驱动目标键不存在时被静默丢弃；驱动的 `t0/t1`、场的 `width` 没有范围校验 | ★ `config/cluster.rs:433-438`；其余分片清点 |
| G4 | 摘要不回显 `method`、容差、`mix`、`anderson`；摘要与报告在运行结束后才打印，失败时 stdout 为空 | ★ `config/typed.rs:409-423`；`app/feynman.rs:129-145` |
| G5 | FDT 定不出温度让整个运行以退出码 3 结束 | `run/observables.rs:397-400` |
| G6 | 两粒子量（χ、T、W、Π、D）在近似的私有工作区里，不可输出 | ★ `sigma/core.rs:24-72`；`ladder.rs:101-115` |
| G7 | `Σ(t,t')` 不可输出：`[output]` 只写 G 的块/元素 | ★ `run/output.rs:45-80` |
| G8 | 输出文件没有元数据：表头只有列名，有效配置不落盘 | ★ `run/output.rs:29-38` |
| G9 | 残差检查不可配置，传播段每步至少多一次 Σ 求值和一次 Dyson 解 | ★ `solve.rs:421-456`；`typed.rs:224-246` 无对应键 |
| G10 | 失败即全丢：输出在求解完成后才写 | ★ `run/lattice.rs:53-60, 110` |
| G11 | 启动块与传播步没有 Anderson；Kanamori GW 的误差表测试要把 `mats_tol` 放宽到 1e-12 | ★ `solve.rs:291-318, 378-412`；`tests/kanamori_ladder.rs:660-661` |
| G12 | 并行只在 block 层：团簇恒单线程，每个并行区重新 spawn | ★ `threading.rs:69-84` |
| G13 | 驱动为每个 GreenSet 持有 `g/sigma/g_old/g_res` 四份 | ★ `solve.rs:150-171` |
| G14 | 光场只有沿第一笛卡尔轴的高斯包络正弦脉冲 | ★ `model/lattice.rs:60-75`；`model/cluster.rs:537` |
| G15 | 声子频率 `omega` 不能驱动 | ★ `config/cluster.rs:84-99`；`model/holstein.rs:158` |
| G16 | 没有 Zeeman 项：`n↑ ≡ n↓`，`spin_density` 与自旋分辨的 `momentum_density` 空转 | ★ `src/` 无 zeeman/magnetic 命中；`observables/density.rs:21-23` |
| G17 | `greens::spin_layout`/`SpinStructure` 是死代码：运行层写死布局 | ★ `run/grid.rs:73-75, 139-141`；`greens.rs:354` |
| G18 | Kanamori 的 `U'/J` 取两轨道平均，不能指定 pair 专属值 | `model/kanamori.rs:229-230` |
| G19 | 满核 ph 梯子 `KanamoriTPHFull` 不能单独选；FLEX 的密度道问题理论文档已有结论（满核 ph 梯子自带密度环，再加 GW 会重复计数） | ★ `run/approximation.rs:116-124`；`docs/theory/kanamori-third-order.md:138-148` |
| G20 | one-shot 的基点固定为自由传播子 | ★ `oneshot.rs:17-19, 145` |
| G21 | `ldos`/`dos`/`quasiparticle` 每次运行只能取一个探针步 | ★ `config/observables.rs:186-197` |
| G22 | 动量分辨谱要求每元胞恰一个轨道 | ★ `config/observables.rs:270-279` |
| G23 | 谱只有实时 Wigner：`window ≤ t ≤ nt − window`，Hann 窗写死，没有 Matsubara 轴平衡谱 | ★ `spectrum.rs:152-166`；`config/observables.rs:316-328` |
| G24 | 光学电导只沿第一轴、只到 RPA、Drude 权重只对自由参考输出、团簇不可用 | ★ `model/lattice.rs:531, 549`；`run/observables.rs:763-767, 770-773` |
| G44 | 自由多带晶格的光学电导把反磁项全部写进零频行：运行层对任何定态自由晶格都减去 `K`，而自由二聚体（两带）的解析 Drude 权重是 0、正规部分携带 `K`（2026-12-07 v4 方案评审中发现，归入 G24 的修法） | ★ `run/observables.rs:770-773`；`observables/optical.rs:506-510` |
| G25 | 热路径分配：`k−q`、`−q` 的索引每次调用都重建网格并分配 Vec，在 Migdal 的 (k,q) 双重循环里每步每块调用 | ★ `kpoint_hf.rs:86-100`；`migdal.rs:866-869`；`model/lattice.rs:351` |
| G26 | 只用对角元素的谱观测量也对全部 `d²` 个元素做 FFT；选了 k 子集时仍算所有 k | 分片清点（`run/observables.rs`） |
| G27 | ED 的 Jacobi 100 轮不收敛时静默返回 | ★ `ed/jacobi.rs:24-60` |
| G28 | 方程残差工具不进二进制；报告不含迭代次数与耗时；二进制只打印 Residual 事件 | ★ `residual.rs:258, 421`；`app/feynman.rs:124-128` |
| G29 | lattice 带 V 的 2B 交换项是 `O(N_k³)` | ★ `kpoint_born2.rs:575-602` |
| G30 | cluster/lattice 的 FLEX、TOA 只对“每 site 单轨道、仅 U”成立 | `flex.rs:70`、`toa.rs:338`、`kpoint_flex.rs:75-82`、`kpoint_toa.rs:147-155` 与各自的拒绝单测 |

### B. 库里现成、Feynman 没接的能力

| 编号 | 缺口 | 证据 |
|---|---|---|
| G31 | 移动窗口与稳态求解 | ★ `KadanoffBaym/src/dyson/moving.rs:78`、`src/vie2/moving.rs:67`、`src/dyson/steady.rs:71`、`src/math/extrap.rs:336`；`src/` 无 moving/steady 命中 |
| G32 | 手写重复：`ed/jacobi.rs`、`model/lattice.rs:683`、`driver/anderson.rs:141` 各自写实数线性代数，5 个核测试文件各自写 LCG | 分片清点 |
| G33 | `from_dos`/`from_dos_steady` 未用 | ★ `KadanoffBaym/src/equilibrium/dos.rs:172` |

### C. 测试与工程

| 编号 | 缺口 | 证据 |
|---|---|---|
| G34 | release 档下 golden 检查直接 `return`，`*_converges` 用例只跑不断言 | ★ `tests/born2.rs:423-426, 467-472` |
| G35 | 约 9 处 ED 误差表只写表不断言，阈值只在验收文档里 | 分片清点；`tests/tpp.rs:289`、`tph.rs:289`、`toa.rs:949` 的 `approximation_error_tables` ★ |
| G36 | 没有用例的路径：`cg`/`fourier` 解法、`configs/scale` 的 12 个配置、退出码 3 的其他原因 | ★ `tests/` 对 `MatsubaraSolver::Cg/Fourier`、`configs/scale` 无命中 |
| G37 | quick 档 `kanamori_third::t1` 单测 113 s，约占整个 quick 门禁三分之一 | ★ 实测 |
| G38 | `scripts/` 是 6 个独立 crate，不在任何 workspace；util 代码 5 份重复；`ed-vs-nqist` 用绝对路径 | ★ `scripts/ed-vs-nqist/Cargo.toml:7-8` |
| G39 | CLI 只有 4 个选项，没有 `--help`/`--version`/`--opt=value`；退出码 3 靠错误消息前缀判断 | ★ `app/feynman.rs:59-106, 149` |
| G40 | 无 CI、无 Makefile/just、无 bench | ★ 仓库无 `.github` |
| G41 | 评估时 v2/v3 的全部成果未提交（2026-12-07 15:33 已提交到 `e1daf09`，这一半已消除）；PLAN.md 未反映 v2/v3（由 V13 修订） | ★ `git status`、`git log` |

### D. 计划范围外的大项

移动窗口、稳态/NESS、checkpoint 与断点续算、HDF5/Python、CI、非平衡初态/T=0/固定粒子数、开放体系、自适应步长、MPI/GPU、DMFT/parquet、QTT（PLAN.md 2.2）。复跳跃/SOC、多轨道晶格 `U'/J`、Hubbard-Holstein 扩展、声子顶角修正、声子与 GW/梯子组合、ED 扩展属于“要新理论或改计划”的方向。

## 四、负责人决定（2026-12-07）

第一轮（10 组提问）：

| 组 | 做 | 不做 |
|---|---|---|
| 1 健壮性 | G1、G2、G3、G5、文档漂移 | — |
| 2 报告与输出 | G6、G7、G8、G4、G28 | — |
| 3 求解器 | G10、G9、G11、G12、G13 | — |
| 4 性能 | G25、G26 | G29 |
| 5 模型 | G16 Zeeman、G14 自定义光场、G15 声子频率驱动、时间表驱动、G18、G17 | 杂质/库模型（第二轮取消）、复跳跃/SOC、多轨道晶格 `U'/J`、Hubbard-Holstein 扩展 |
| 6 近似 | G20、G19（只补 `tph-full` 可选）、G30 | 声子顶角修正、声子与 GW/梯子组合、ED 扩展 |
| 7 观测量 | G21、G22、G23、G24（第二轴与团簇；顶角修正与 Drude） | 补充观测量（熵、热流、`k` 分辨电流、晶格 continuity、Holstein 能量拆分） |
| 8 测试与工程 | G34、G35、G36、G37、G38、G39 | G32（用库替换手写实现） |
| 9 计划外 | — | 全部维持范围外（含 G31） |
| 10 落盘 | 评估文档 + 更新计划 | — |

第二轮（写计划前的四个分叉）：

- v4 计划沿 v2/v3 的做法写到 `.omo/plans/feynman-v4-capabilities.md`，PLAN.md 只加摘要与指针（第 10 节）。
- 杂质/库模型取消。背景：库的轮廓 Dyson 求解器只接受 `h(t)`，没有显式 `G0` 的入口，`from_dos` 给出的 bath 自由传播子不能直接使用；可行路线是把 bath 作为外加自能，负责人决定本轮不做。
- Kanamori FLEX 不加独立的密度道（`kanamori-third-order.md` 第 5 节已论证满核 ph 梯子自带密度环），只让 `tph-full` 可以单独选。
- 计划写完并经 Oracle 与 Momus 按阻塞项范围审过后停下，等负责人看过再开工；开工前由负责人先提交 v2/v3。

## 五、如实记录的近似误差与未核实项

- release 档门禁、README 的规模与内存表在本轮取证时没有复测；四门禁在计划落盘后补跑，结果记在 PLAN.md 第 10 节。
- 没标 ★ 的行号来自分片清点，要据此动手前先读对应文件。
- Kanamori 与 V 键同时存在时的梯子没有数值验证（代码里允许，测试里没有）。
- Kanamori 原子上两条梯子从 `U = 1` 起落后于 2B（`U = 2` 的 `E_int` 误差：2B +15%，GW +3.1%，TPP/TPH +32%，PLAN.md 第 9 节），本轮没有改变这一结论。
