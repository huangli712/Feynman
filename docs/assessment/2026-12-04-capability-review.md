# Feynman 能力矩阵复审与缺口清单

- 日期：2026-12-04
- 复审对象：Feynman（本地 `HEAD 1eed2a9`，工作树含 v2 观测与近似扩展 S0–S18 的 98 个未提交路径；KadanoffBaym `9ba596d`）
- 范围：v2 之后的代码能力矩阵、缺口清单、补充建议
- 说明：本文取代 `2026-12-03-capability-matrix-and-roadmap.md` 第一部分（代码能力矩阵）中已过时的行；该文的开源对比与路线图部分本次未复审。成本与优先级是判断，不是报价。
- 方法：四份只读盘点（近似覆盖、观测量与输出、驱动/模型/ED、测试/配置/文档），其中影响决策的断言由复审者直接读代码核对。文中带行号的证据均经直接核对；未经逐行核实的条目列在 3.7 节。

---

## 结论先行

v2 之后，Feynman 的“模型 × 近似 × 观测量”比 2026-12-03 的矩阵宽了一截：FLEX 与 TOA 进了团簇（TOA 也进了晶格），Kanamori 与带 V 键的团簇有了梯子通道，十三类观测量经 `[observables]` 接到了命令行。

剩下的缺口分两类。

1. **已交付功能内部的洞**：不支持的组合在构造期才 panic，`[holstein]` 静默忽略 `u`/`v`，输出里的双占据是 Wick 值，若干对 ED 的比较只有报告没有阈值，三处文档漂移。这些改动小，建议先补（N2–N5）。
2. **矩阵里整格的空**：晶格 FLEX（已确认实现），Kanamori 的 FLEX/TOA，晶格 V 键的梯子通道，电子-声子近似只有 Migdal，ED 没有实时双时格林函数。其中能用现有积木拼出的列为 W1–W8。

---

## 一、2026-12-03 矩阵之后已关闭或已过时的项

| 旧矩阵的陈述 | 现状 | 证据 |
|---|---|---|
| Kanamori 只有 HF、2B，无 GW/TPP/TPH | 已交付 `hf`、`2b`、`gw`、`tpp`、`tph` | `src/config/cluster.rs:63` |
| 团簇 TPP/TPH 与非局域 `V` 不兼容 | 已交付对基形式，按 `has_v()` 分支 | `src/sigma/tpp.rs:94`、`src/sigma/tph.rs:101` |
| FLEX 没有实现 | 团簇 FLEX 已交付 | `src/config/cluster.rs:59`、`src/sigma/flex.rs` |
| （旧矩阵未列）TOA | 团簇与晶格均已交付 | `src/sigma/toa.rs`、`src/sigma/kpoint_toa.rs` |
| 谱函数、双占据只在库 API，CLI 不输出 | 十三类观测量经 `[observables]` 输出 | `src/config/observables.rs`、`src/run/observables.rs` |
| “守恒 one-shot”属低成本精度升级 | v2 S0 契约评审判定候选方程不成立，S10 取消；现有 one-shot 未动 | `docs/acceptance/v2-contracts.md` 1.3 |
| k 空间 GW 只做自旋对称形式 | 已过时：它解显式自旋磁化率 | `docs/assessment/2026-12-04-lattice-flex-audit.md` 第 3 节 |
| 团簇 2B 有交换项，k 空间 2B 没有 | 指的是 V 键：交换项只在非局域 `V` 下存在，`U`-only 时两者相同 | `src/sigma/born2.rs:25-27`、`tests/lattice.rs:151-179`（R3，`G` 与 `Σ` 差 ≤ 1e-10） |

数量变化：golden 12 → 27，测试 399 → 544（v2 收口时两档门禁）。

---

## 二、现状矩阵

### 2.1 模型 × 近似

名字表：`CLUSTER_APPROXIMATIONS = hf, 2b, gw, tpp, tph, flex, toa`（`src/config/cluster.rs:59`）；`KANAMORI_APPROXIMATIONS = hf, 2b, gw, tpp, tph`（`src/config/cluster.rs:63`）；`HOLSTEIN_APPROXIMATIONS = migdal`、`HUBBARD_HOLSTEIN_APPROXIMATIONS = 2b+migdal`（`src/config/holstein.rs:45-48`）。

| 近似 | Hubbard 团簇 | 团簇 + V 键 | Kanamori 团簇 | k 空间晶格 | Holstein | Hubbard-Holstein |
|---|---|---|---|---|---|---|
| `hf` | ✓ | ✓ | ✓ | ✓（含 V） | – | 经 2b 部分 |
| `2b` | ✓ | ✓ | ✓ | ✓（有 V 则 panic） | – | 组合的一部分 |
| `gw` | ✓ | ✓ | ✓ | ✓（含 V） | – | – |
| `tpp` / `tph` | ✓ | ✓（对基） | ✓ | ✓（有 V 则 panic） | – | – |
| `flex` | ✓ | panic | 配置拒绝 | 无 | – | – |
| `toa` | ✓ | panic | 配置拒绝 | ✓（有 V 则 panic） | – | – |
| `migdal` | – | – | – | – | ✓ | – |
| `2b+migdal` | – | – | – | – | – | ✓（无交叉图） |

“panic”指配置校验通过后、构造近似时断言失败：`src/sigma/kpoint_born2.rs:85`、`kpoint_ladder.rs:261`、`kpoint_toa.rs:146`、`flex.rs:70`、`toa.rs:338`、`hubbard_holstein.rs:86`；`src` 内没有 `catch_unwind`。

### 2.2 观测量 × 模型

支持规则在 `ObservableKind::supports`（`src/config/observables.rs:171-186`）；单轨道门槛 `needs_single_orbital`（`src/config/observables.rs:189-197`）管 `quasiparticle`、`tr_arpes`、`dos_t`、`optical_conductivity` 四类。

| 观测量 | 团簇 / Kanamori | 单带晶格 | 多轨道晶格 | Holstein | Hubbard-Holstein |
|---|---|---|---|---|---|
| `spin_density`、`ldos`、`dos`、`fdt_temperature` | ✓ | ✓ | ✓ | ✓ | ✓ |
| `double_occupancy` | ✓ | ✓ | ✓ | – | ✓ |
| `momentum_density` | – | ✓ | ✓ | ✓ | ✓ |
| `continuity` | ✓ | – | – | – | – |
| `quasiparticle`、`tr_arpes`、`dos_t`、`optical_conductivity` | – | ✓ | – | ✓ | ✓ |
| `phonon_occupation`、`phonon_spectrum` | – | – | – | ✓ | ✓ |

### 2.3 驱动、模型与 ED

- 驱动形状三种：`step`、`linear`、`sin2`（`src/model/drive.rs:8-27`）。晶格另有 Peierls 脉冲场，只沿第一笛卡尔轴（`src/model/lattice.rs:60`、`:726`）。
- ED 三个参考：Hubbard 团簇 ≤ 4 站（`src/ed/hubbard.rs:33-35`）、Kanamori ≤ 8 自旋轨道、Holstein ≤ 2 站；提供密度、双占据、Matsubara `G(τ)` 与淬灭到常数哈密顿量后的实时演化（`src/ed/mod.rs:8-19`）。
- 初态只有 Matsubara 平衡态；均匀网格、full history。

---

## 三、缺口清单

### 3.1 近似覆盖

1. 晶格 FLEX 缺。可行性审计见 `docs/assessment/2026-12-04-lattice-flex-audit.md`。
2. Kanamori 没有 FLEX/TOA（`KANAMORI_APPROXIMATIONS` 无此二名）。
3. 晶格非局域 V 的 `2b`/`tpp`/`tph`/`toa` 通道未交付（构造期 panic，见 2.1）。
4. 电子-声子只有 Migdal；Hubbard-Holstein 固定为 `2b+migdal`，没有交叉图，也不能与 GW、梯子、FLEX、TOA 组合（`src/config/holstein.rs:45-48`）。
5. 晶格各近似对多轨道元胞是逐轨道对角的，没有 `U'`/`J` 和轨道间耦合。

### 3.2 模型、驱动、ED

6. 驱动只有阶跃、线性、`sin2` 斜坡（`src/model/drive.rs:17-27`）；高斯脉冲只有晶格的 `[lattice.field]`，且只沿第一笛卡尔轴（`src/model/lattice.rs:60`）；没有周期驱动；团簇没有 Peierls 相位。
7. 声子每 q 一支，只耦合元胞总密度，没有多支和轨道分辨耦合。
8. ED 只有 Matsubara `G(τ)` 和淬灭到常数哈密顿量的 `ρ(t)`（`src/ed/mod.rs:17-19`）：没有实时双时 G，不能基准化含时驱动；Hubbard ED 不含 V 键（`HubbardModel` 只有 `eps`、`hopping`、`u`、`mu`，`src/ed/hubbard.rs:39-54`）；Holstein ED 只到 2 站局域 Einstein。
9. 初态只有 Matsubara 平衡态；仅有限温；均匀网格、full history。

### 3.3 观测量与输出

10. 自能 `Σ(t,t')` 从不输出：`components` 只写 `G`（`src/run/output.rs:40-45`，调用点 `src/run/cluster.rs:145`、`lattice.rs:146`、`holstein.rs:269`）；`quasiparticle.txt` 只给峰处 3 个数。
11. 非对角谱函数只在库 API：`Spectrum::rows`（`src/observables/spectrum.rs:103`）在 `src` 与 `tests` 中没有调用者。
12. `double_occupancy.txt` 是 Wick/HF 值，不是关联双占据（`src/observables/density.rs:36-46` 的文档自己写明 "not of a correlated trajectory"）；关联值 `E_U/U` 仅库 API（`src/observables/density.rs:48-55`）。
13. `tr_arpes` 是 `A(k,ω,t)`，没有占据因子和探测包络；占据分辨谱只在 FDT 内部算（`fdt_peaks(a, less, …)`，`src/observables/diagnostics.rs:64`）。
14. Drude 权重只对定态自由参考写（`src/run/observables.rs:395-415`，`free.then(...)`）；相互作用晶格的低频权重不输出，驱动谱不随窗口收敛；f-sum 权重算了不写。
15. 单轨道门槛挡住了代码已支持的组合：多轨道晶格的 `dos_t`、`optical_conductivity`（两者在代码里是迹，`src/observables/ldos.rs:87-106`），团簇的 `dos_t` 与 `Z`（`src/config/observables.rs:189-197`）。团簇光学电导是真缺（没有键流 Kubo 泡）。
16. 已算不写的小量：Holstein `density.txt` 只有 `t, n_cell` 两列（`src/run/holstein.rs:207-208`），没有 `n_k`（晶格有，`src/run/lattice.rs:109-114`）；每模 `⟨x_q²⟩`、`⟨p_q²⟩`；FDT 峰表（`fdt_peaks` 只在定温内部调用，`src/run/observables.rs:260`）；声子谱只有一个探针步（表头 `q, omega, A`，`src/run/observables.rs:386`）。
17. 能量没有 Hartree/关联拆分，也没有 k、位点、自旋分辨。

### 3.4 健壮性

18. 不支持的组合能通过配置校验，然后在构造期 panic（见 2.1）。
19. `[holstein]` 里非零的 `u`、`v` 被静默忽略：`src/run/holstein.rs:131-135` 只构造 Migdal，`src/sigma/migdal.rs` 从不读它们；配置文档只写了 “the Hubbard-Holstein table sets it”（`src/config/holstein.rs:18`），没有检查。
20. FDT 定不出温度会让整个运行失败，一个诊断量是致命的（现行契约，`docs/acceptance/v2-contracts.md` 5.1）。
21. FLEX/TOA 只拦 V 和 Kanamori（`src/sigma/flex.rs:70`、`toa.rs:338`），多轨道、只有 `U` 的团簇能通过，而理论只在单带下成立。`has_kanamori()` 的判据是 “多于一个轨道且 `U'` 或 `J` 非零”（`src/model/cluster.rs:290-297`）。

### 3.5 验证

22. 自动测试里对 ED 的硬断言集中在 `U = 0` 与弱耦合：`U = 0` 的 `G^M`、`ρ^M`、`n(t)`（如 `tests/lattice.rs:259-296` 的 R2、各 `zero_interaction_matches_ed_and_the_free_solution`），以及弱耦合的误差指数与低阶系数（`tests/flex.rs`、`tests/toa.rs`、`tests/flex_sign.rs`）。有限耦合的 ED 误差表只写表、不断言：R7（`tests/lattice.rs:510-517`）、R15、H5（`tests/holstein.rs:345-355`）、H10 只断言偏差有限（`tests/holstein.rs:861`）、`approximation_error_tables`。阈值只存在于验收文档里，靠人工核对。
23. `tests/holstein.rs:787-790` 的 H9 容差是 1.0，注释写 “to be calibrated”，断言形同虚设。
24. golden 覆盖不全：晶格 TOA 没有守恒用例，也没有 golden；Kanamori GW/TPP/TPH、Hubbard-Holstein、晶格 GW/TPH/HF/TOA、团簇 HF、脉冲场都没有 golden。
25. 12 个 scale 配置不进测试（`tests/` 中没有对 `configs/scale` 的引用）；TOA/FLEX/HF/晶格 2B 没有规模基准；16×16、`nt≈1000` 从未跑通；v1 golden 是 quick 档的数，release 档跳过（`tests/tph.rs:396-403`）。

### 3.6 文档漂移

26. `docs/acceptance/v2-index.md:35-36` 写“每个观测量文件一个线程等价用例”，实际只有 `tests/tr_arpes.rs`（S5-4、S6-3）与 `tests/optical.rs`（S14-4）有。
27. `src/sigma/kpoint_ladder.rs:22` 的 `T = Q + s Q U T` 备注与代码相反（已记为 `docs/theory/toa.md` 评审要点 2，未改）。
28. `src/config/cluster.rs:173`、`src/run/cluster.rs:10` 仍写 Kanamori 只有 hf/2b。

### 3.7 未核实项

- Kanamori 与 V 键同时存在时的梯子没有数值验证。
- Migdal 对多轨道元胞是否可用没有读代码确认。
- 七个测试文件的检查类型只按测试名判定。

---

## 四、建议

### 4.1 必要（已交付功能内部的缺口）

| 编号 | 内容 | 对应缺口 |
|---|---|---|
| N1 | 晶格 FLEX | 1 |
| N2 | 不支持的组合改成配置期诊断；`[holstein]` 的 `u`/`v` 非零报错 | 18、19 |
| N3 | 关联双占据进输出，现有 Wick 值改名或注明 | 12 |
| N4 | 补晶格 TOA 的守恒用例与 golden；校准 H9；补线程等价用例或改索引表述；修三处文档漂移 | 23、24、26、27、28 |
| N5 | FLEX/TOA 加单轨道断言 | 21 |

### 4.2 值得补（现有积木可拼，成本中低）

| 编号 | 内容 | 对应缺口 |
|---|---|---|
| W1 | 自能谱 `ReΣ`/`ImΣ(k,ω)` 的输出 | 10 |
| W2 | 占据分辨谱与探测包络，即真正的光电子强度 | 13 |
| W3 | 解除多轨道 `dos_t`/`optical_conductivity` 的门槛；团簇 `dos_t` 与位点分辨的 `Z` | 15 |
| W4 | 已算未写的量：Holstein `n_k`、每模 `⟨x²⟩`/`⟨p²⟩`、FDT 峰表、时间分辨声子谱、能量的 Hartree/关联拆分与分辨 | 16、17 |
| W5 | 有限耦合的 ED 阈值：4 站环上晶格各近似对 ED、Kanamori 梯子、Migdal 对 ED Holstein | 22 |
| W6 | 耦合量的脉冲与周期驱动；团簇的 Peierls 相位 | 6 |
| W7 | ED 的实时双时 G 与含 V 键的 Hubbard ED | 8 |
| W8 | Kanamori TOA/FLEX、晶格 V 的梯子通道、Hubbard-Holstein 交叉图。三项各自需要理论文档和一轮评审，成本较高 | 2、3、4 |

### 4.3 计划明确的范围外（要改计划才考虑）

移动窗口/截断传播、checkpoint/restart、HDF5/Python、CI、非热初态、自适应步长、稳态、开放体系、SOC/Nambu、TPSC、DMFT/parquet/DΓA、QTT/GPU/MPI。

### 4.4 负责人的决定（2026-12-04）

- 实现 N1–N5 与 W1–W8。
- 本报告先落盘。
- 缺口 20（FDT 致命）未表态，维持现行契约，不在本批改动。

---

## 附：核对记录

直接读代码核对过的断言与位置：

| 断言 | 位置 |
|---|---|
| 六处 `!…has_v()` 断言；`src` 内无 `catch_unwind` | `kpoint_born2.rs:85`、`kpoint_ladder.rs:261`、`kpoint_toa.rs:146`、`flex.rs:70`、`toa.rs:338`、`hubbard_holstein.rs:86` |
| `[holstein]` 只构造 Migdal；所有 Holstein 运行要求 `nt ≥ 2` | `src/run/holstein.rs:121-135` |
| `double_occupancy` 是 2×2 自旋块的行列式；`double_occupancy_total = e_u / u` | `src/observables/density.rs:36-55` |
| 观测量的模型支持与单轨道门槛 | `src/config/observables.rs:171-224` |
| `has_kanamori()` 的判据 | `src/model/cluster.rs:290-297` |
| `dos_rows` 对所有对角元求和 | `src/observables/ldos.rs:87-106` |
| 驱动三种形状 | `src/model/drive.rs:8-47` |
| Peierls 脉冲只沿第一笛卡尔轴 | `src/model/lattice.rs:60`、`:726` |
| ED 的范围与输出 | `src/ed/mod.rs:8-19`、`src/ed/hubbard.rs:33-54`、`RealTimeEvolution`（`hubbard.rs:344-357`） |
| `Spectrum::rows` 无调用者 | `src/observables/spectrum.rs:103` |
| `components` 只写 `G` | `src/run/output.rs:40-45` |
| Drude 行只对自由参考写 | `src/run/observables.rs:414` |
| Holstein `density.txt` 无 `n_k`，晶格有 | `src/run/holstein.rs:207-208`、`src/run/lattice.rs:109-114` |
| 声子谱表头无 `t` 列 | `src/run/observables.rs:386` |
| R2 只在 `U = 0` 对 ED；R7 只写表 | `tests/lattice.rs:259-296`、`:504-569` |
| H5 只写表；H10 只断言偏差有限 | `tests/holstein.rs:345-494`、`:861` |
| H9 容差 1.0 | `tests/holstein.rs:787-790` |
| golden 是 quick 档的数 | `tests/tph.rs:396-403` |
| `tests/` 不引用 `configs/scale` | 全目录检索 |
| golden 数 27 | `tests/golden/` |
