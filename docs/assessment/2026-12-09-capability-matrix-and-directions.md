# Feynman 能力矩阵与改进方向（2026-12-09）

| 项目 | 内容 |
|---|---|
| 日期 | 2026-12-09（评审）；2026-12-14（落盘，附现状对照） |
| 基线 | 评审时 Feynman `1c5d646`（`main`，工作树干净），KadanoffBaym `9ba596d` |
| 方法 | 只读代码复查，一切以实际代码为准；带 ★ 的条目是评审时亲自读码或用 release 二进制实测的，带 ○ 的是探查代理的清点、未逐条复核 |
| 取证范围 | 评审没有运行测试套件（它会重写 `docs/acceptance/approximation-error/` 的误差表），没有改动仓库；性能数字凡未注明都是文档值 |
| 后续 | v5 计划 `.omo/plans/feynman-v5-robustness-and-fills.md`（结论编号 N1–N15 见其附录 A）；PLAN.md 第 11 节；`docs/acceptance/v5-index.md` |
| 本文档 | 第一至四节是评审报告的原文，原样存档（当时只在会话里交付，按负责人 2026-12-14 的决定落盘）；第五节是 2026-12-14 补的现状对照，不属于原文 |

---

以下为原文（2026-12-09）。

---

# Feynman 能力矩阵与改进方向（HEAD `1c5d646`，KadanoffBaym `9ba596d`）

基线：`main` @ `1c5d646`，工作树干净；`cargo fmt --check`、`cargo clippy --all-targets -- -D warnings`、`cargo doc --no-deps` 干净。本轮没有改动仓库任何文件，探针都写在 `/tmp/opencode` 下。

**取证方式与可信度标记**
- ★ 我本轮亲自读码或用 release 二进制实测。
- ○ 子代理逐行清点并给出 `文件:行号`，我没有逐条复核。抽查了约 25 条，除下面第三节 D 组的两条外全部相符。
- 性能数字凡未注明，都是 README / PLAN.md 的文档值，我没有复测。

---

## 一、能力矩阵

### 1.1 模型 × 近似（25 个 `approximation` 名）

分派表 `src/run/approximation.rs:100-150`（cluster/kanamori）、`:255-273`（lattice）、`src/run/holstein.rs:157-175`；名单 `src/config/cluster.rs:75, 80-81`、`src/config/lattice.rs:29`、`src/config/holstein.rs:51, 56`。★

| `approximation` | cluster | kanamori | lattice | holstein | hubbard-holstein |
|---|---|---|---|---|---|
| `hf` | ✓ | ✓ | ✓ | – | – |
| `2b` | ✓ U, V | ✓ 全顶点 | ✓ U, V | – | 作 `2b+migdal` 的一部分 |
| `gw` | ✓ U, V | ✓ 只屏蔽密度部分 | ✓ U, V（显式自旋） | – | – |
| `tpp` | ✓（有 V 走 pair 基） | ✓ 全顶点 | ✓（同左） | – | – |
| `tph` | ✓ | ✓ 密度对角梯级 | ✓ | – | – |
| `tph-full` | – | ✓ | – | – | – |
| `flex` | ✓ 仅在位 U | ✓ 全核 | ✓ 仅在位 U | – | – |
| `toa` | ✓ 仅在位 U | ✓ | ✓ 仅在位 U | – | – |
| `migdal` | – | – | – | ✓ | 作 HH 的一部分 |
| `2b+migdal` | – | – | – | – | ✓ |
| `2b+migdal+cross` | – | – | – | – | ✓ |

- **模式与近似正交**：每个 ✓ 都接受三种模式，即自洽、one-shot（自由传播子上）、one-shot（`base` 指向同模型另一近似的自洽解）。`src/run/execute.rs:178-200` ○
- **唯一的模式级例外**：`response = "conserving"` 只允许自洽模式。`src/config/typed.rs:974-995` ○
- **结构拒绝**（配置层先报，exit 1）：
  - lattice 的 `toa`/`flex` 遇非局域 V（★ 实测）。
  - lattice 的 `tpp`/`tph` 遇 `2r = 0` 自键。
  - cluster/kanamori 的 `flex`/`toa` 遇 `v`。
  - hubbard-holstein 遇 V。
  - holstein 的 `migdal` 遇被驱动的 `u`/`v`。`src/config/typed.rs:1181-1227, 1303-1328` ○
- `src/` 中没有 `todo!` 或 `unimplemented!`。○

### 1.2 模型层

| | 表示与几何 | 相互作用 | 含时项 | 硬限制 |
|---|---|---|---|---|
| `[cluster]` | 实空间稠密块，显式自旋；任意 sites × 每格点统一 orbitals | `U_i(t)`、`V_ij(t)` 密度-密度 | `onsite.i`、`hopping.k`、`u.i`、`v.k`、`mu`、`zeeman.i`；Peierls 脉冲（需键矢量 `r`） | 自旋轨道 ≤ 24（`src/model/cluster.rs:68` ★） |
| `[kanamori]` | 同上 | Kanamori 全顶点加 V 键；**`J' ≡ J`**（`src/model/kanamori.rs:202-278` ○） | 另有 `up.i`、`j.i` | 不接受 `field` |
| `[lattice]` | 动量空间；任意维、任意 Bravais 格子加基矢；Γ 心均匀 k 网格，无对称约化 | `U_a(t)`、`V(q)`；**没有 Kanamori**（`src/model/lattice.rs:322-363` ★） | 同 cluster；光场为高斯正弦或采样表，线偏振单方向 | 两个自旋通道解耦 |
| `[holstein]` | lattice 加每 q 一支声子 | `g_q(t)` 耦合元胞总密度；`Ω_q(t) = Ω_{−q}(t) > 0` | 另有 `g(.i)`、`omega(.i)` | 单支、谐振；`u`/`v` 被拒 |
| `[hubbard-holstein]` | 同上 | U（2B）加声子（Migdal），可选 cross（`U g²`） | 同上 | 不接受 V |

- **驱动**：`step | linear | sin2 | pulse | periodic | table`；每个耦合至多一个驱动。`src/model/drive.rs:18-45, 192-204` ○
- **不能表达的**：自旋翻转、SOC、内禀复跃迁；偏移网格；晶格上的多轨道相互作用；独立的 `J'`；多声子支与非谐性；每个耦合多于一个驱动；Peierls 场本身作为驱动；非热初态。○
- **初态**：只有 Matsubura 轴上的热平衡态。○

### 1.3 求解器

- **三段循环** `src/driver/solve.rs`：
  - Matsubara 循环：线性混合加可选 Anderson。
  - 启动块：纯定点迭代，**没有混合也没有加速**（`:422-449` ★）。
  - 传播：`k` 阶外推预测加校正循环；`step_anderson` 的历史每步清空（`:510` ★）。
- **默认值**（`--dry-run` 实测 ★）：`mats_tol`、`start_tol`、`step_tol` 为 `1e-10`；`residual_tol` 为 `1e-8`；`residual_stride` 为 1；`mix` 为 0.5；`anderson` 为 5；`step_mix` 为 1；`step_anderson` 为 0；`method` 为 `fixpoint`。
- **Matsubara 解法**只有 `fixpoint | cg | fourier`；修正次数与容差不可配。○
- **残差门**：`residual_tol` 同时充当三处非线性残差门和近似内部辅助 VIE2 解的门。○
- **one-shot**：对任意近似通用，不做残差检查。○
- **并行**：`std::thread::scope`，静态分块，每个并行区重新起线程；团簇与 `threads = 1` 内联；观测量完全没有并行。○
- **不存在的**：checkpoint/续算、自适应步长、非均匀网格、卷积缓存、内存估算、库的 moving/steady 变体。○

### 1.4 观测量 × 模型

20 个名字，支持矩阵在 `src/config/observables.rs:270-306`。○

| 观测量 | cluster | kanamori | lattice | holstein | HH |
|---|---|---|---|---|---|
| `spin_density`、`ldos`、`dos`、`quasiparticle`、`fdt_temperature`、`dos_t`、`optical_conductivity`、`matsubara_spectrum`、`two_particle` | ✓ | ✓ | ✓ | ✓ | ✓ |
| `double_occupancy`、`energy_terms` | ✓ | ✓ | ✓ | – | ✓ |
| `double_occupancy_total` | ✓ | – | ✓ | – | – |
| `continuity` | ✓ | ✓ | – | – | – |
| `momentum_density`、`tr_arpes`、`self_energy`、`tr_pes` | – | – | ✓ | ✓ | ✓ |
| `phonon_occupation`、`phonon_spectrum`、`phonon_fluctuation` | – | – | – | ✓ | ✓ |

- 标准文件 `density`、`energy`、`current`、`phonon` 每步输出；组件文件可导出 `G` 与 `Σ` 的块或元素。
- 所有谱学类只在探针步、只在窗口上、几乎只取对角元。
- 光学电导默认是 RPA bubble；Drude 行只对定态自由且能带解耦的 lattice 写出，cluster 永不写。
- `two_particle` 只给辅助块的 Wigner 变换，`hf` 和 `2b` 下被拒。

### 1.5 验证覆盖（三档）

| 档 | 内容 | 证据 |
|---|---|---|
| 对标独立参照 | `U = 0` 对 ED（1e-9 ~ 1e-10）；弱耦合误差阶数对 ED（2B/GW/TPP/TPH 为 `u³`，FLEX/TOA 为 `u⁴`）；三阶系数对 ED；动量空间与实空间团簇逐元素相等（1e-10）；驱动器对库直接调用；conserving 响应二阶系数对精确 Lehmann 核 | `tests/toa.rs:710-811`、`tests/optical.rs:965-1074` ○ |
| 回归锁 | 49 个 golden 全部由代码自己的 27 个 ignored 写入器生成；有限耦合的"ED 阈值"是 1.5× 或 3× 已测误差 | ○ |
| 只检查守恒或能跑通 | `examples`、`scale`、`cli`；光学 f-sum 只记录；`tr_pes` 淬火和规则只记录 | ○ |

测试总数 843（812 通过加 31 ignored）是文档值，我没有运行测试套件，原因见第四节末。

**没有被独立参照验证的**：○
- 非局域 V 的全部近似只验证了 ∝ `V²`，没有对 ED 的展开系数（`tests/vertex.rs:396-411`）。
- FDT 只在无相互作用体系上验证（`tests/observables.rs:686-699` ★）。
- `tr_arpes` 的集成测试全在自由环上（`tests/tr_arpes.rs` 无 `u ≠ 0` ★）。
- 含时 Zeeman 驱动、`up.i` 驱动、`pulse` 形状没有物理级测试。
- Kanamori TPH 淬火不收敛时测试直接 `continue`（`tests/kanamori_ladder.rs:582-597` ★）。
- KadanoffBaym 示例与 nQIST 的外部对照只存在于文档，脚本输出目录被 git 忽略。

### 1.6 对 KadanoffBaym 的使用

- 用到 52 个条目、12 个模块，全部经 `use` 引入；没有 `kadanoffbaym::util`。○
- 完全未触及的三个求解器族：○
  - 滑动窗口：`MovingGreen`、`dyson_moving_timestep`、`vie2_moving_timestep`。
  - 稳态：`SteadyGreen`、`dyson_steady`、`from_dos_steady`。
  - 赝粒子（NCA）。
- 其他未用项：`from_dos`、`vie2_timestep_singular`、`response_convolution`、`wigner_slices`、`linalg::{eigh, expm, mat_inv}`。○
- 库示例里 Feynman 不能复现的：全部 Bethe 格子 DMFT、Falicov-Kimball、Holstein DMFT / Nambu / uMig、Anderson 杂质稳态。○

---

## 二、本轮新核实的问题

**A. 行为（release 二进制实测 ★）**

1. **声子表上 `response = "conserving"` 静默不输出。** `[holstein]` 与 `[hubbard-holstein]` 上配置通过、退出码 0，但没有 `optical_conductivity.txt`、没有 `run.file` 行、没有报错。同样的配置放在 `[lattice]` 上正常执行（`run.optical_probe_solves = 10`）。原因：`src/run/observables.rs:236-241` 对 conserving 返回空文件表，等 `write_probed` 来写；`src/run/holstein.rs` 全文只有 `probe_solves: 0`（`:464`），从不调用探针。
2. **团簇自旋轨道上限只在运行期失败。** 13 个格点通过 `--dry-run`，实跑才以退出码 3 失败（`invalid model: the number of spin-orbitals 26 exceeds the maximum 24`），不是文档约定的"配置错误 = 退出码 1"。
3. **同一 target 的第二条 drive 被静默忽略。** 追加一条 `u.0` 驱动后，`density.txt` 与 `energy.txt` 和单驱动逐字节相同，无任何诊断。
4. **单 site-orbital 的 lattice 无法驱动 `zeeman.i`**（报 `drive of zeeman.i needs one zeeman per site-orbital`）；`g.i`、`omega.i` 在单 q 点时同理。○
5. **TOML 拒绝混合数组**，如 `u = [0.0, 1]` 报 `array elements must have the same type, found float and integer`。
6. **`quasiparticle` 的 `omega_max` 不只是输出截断**，它限定峰搜索：取 `0.01` 时静默给出 ω = 0 处的 Z 和 Σ（1.0101 / 0.969），与不截断时（1.0188 / 0.925）不同，无提示。`src/observables/spectrum.rs:91-100` ★
7. **示例配置只定义 `release` 预设**，`--profile quick` 在所有示例上报错退出 1；基础文件本身就是 quick 网格。

**B. 代码层（★ 我读过）**

8. **`dos` 与 `dos_t` 是同一个量**：同样的计算、同样的表头 `t omega A`（`src/run/observables.rs:532-548` 与 `:972-988`）。
9. **kernels 的死导出**：`hadamard_step`、`sum_*`、`bubble1_pairs`、`bubble2_pairs` 在全仓库（含 tests、scripts）没有调用方，只有自身单测（`src/kernels/mod.rs:27-31`）。
10. **收敛度量未归一**：`distance_at` 是对各时间块的 Frobenius 范数求和再对块取最大（KadanoffBaym `algebra/properties.rs:131-157, 321-328`；`src/driver/solve.rs:44-54`）。同一个 `1e-10` 在 `ntau = 400` 下对应的单元素精度比 `ntau = 24` 严约 16 倍。这与 README 记录的"细 Matsubara 网格上启动回路的舍入底 1.7e-13 ~ 3e-13"以及 12×12 基准停摆（下条）机制相符；这是推断，没有实测。
11. **Migdal 构造函数不读 `u`/`v`**（`src/sigma/migdal.rs` 无相关引用），库 API 用户会得到静默忽略；只有配置层会报错。
12. **线程等价测试**头注释写 "agree bit for bit"，断言却是 `≤ 1e-12`（`tests/threading.rs:9-13` 对 `:213-219`）。
13. **热路径**：`screen_bonds` 是串行循环且在循环内分配（`src/sigma/kpoint_born2.rs:488-518`）；`exchange_bonds` 是 `O(nk³)`（`:575-604`）。后者是你此前否决的 G29。

**C. 文档与代码不符**

14. README 第 619–620 行的玻色轮廓数"Migdal: seven, Hubbard-Holstein: nine"已过期：Migdal 实为 8 个玻色集加 1 个胞周期副本（`src/sigma/migdal.rs:124-159` ★）。
15. README 第 657 行的"12 x 12 … > 1 h … 13.1 GB"没有说明那次运行没有完成；`docs/acceptance/p9-cases.md:90-95` 如实记着"step 195 of 400 after 34.5 min，校正回路停在该步的舍入底"。★
16. `src/driver/mod.rs:45-48` 写"每线程一个 `DysonWorkspace`"，代码是每块一个（`src/driver/solve.rs:488-490`）。★
17. 其他措辞过期 ○：TPP/TPH 的"只有 Hartree 项"（代码加的是含 Fock 的整个 HF 块）；`KPointFlex` 的文档；`hubbard_holstein.rs` 称 cross 只支持单轨道；`ldos`/`dos` 的文档表头漏了 `t`。

**D. 被我推翻的两条子代理结论**

- "`[lattice.field]` 的 `width` 不校验正性"是错的：`src/config/typed.rs:2045-2051` 有检查，实测 `width = 0` 报 `expected width > 0` 并退出 1。
- "`quasiparticle` 在 `omega_max` 过小时以 NaN 写文件失败"没有复现，实际行为见 A6。

---

## 三、改进方向建议

标签：【新】本轮新发现，【曾否决】你在 `docs/assessment/2026-12-07-…` 第四节、PLAN.md 2.2 与第 10 节、`v4-index.md` 1.6 已经决定不做。

### 优先级 1【新，小】补上"要了却不给"和"配错却不报"

1. **声子表上的 conserving 响应**。先在配置层拒绝（一条诊断，exit 1），消除静默空操作；再决定是否作为一个小阶段实现。探针机制对 `dyn SelfEnergy` 通用，Holstein 的 run 函数只是没有接上。
2. **配置层前移校验**：
   - 团簇自旋轨道上限。
   - 重复 drive 目标。
   - 单 site-orbital 的 `.i` 目标。
   - `KPointMigdal::new` 对 `u`/`v` 断言。
3. **TOML 的 float 数组接受整数字面量**。`u = [0.0, 1]` 是很自然的写法。
4. **对齐文档**：上面 C 组各项，加一句 `omega_max` 对 `quasiparticle` 的语义。

### 优先级 2【新，中】把"守恒"从叙述变成可回归的性质测试

现在的守恒证据是漂移阈值（`1e-5` ~ `1e-3` 量级）加连续性残差，测试金字塔主体是自生成的 golden。建议加一层便宜的性质测试，对全部近似统一跑：

5. **关联平衡态上的恒等式**：2B / GW 二聚体与 Kanamori 原子的自洽平衡解应当满足
   - 时间平移不变（不同探针步的谱相同）。
   - FDT。
   - 谱求和规则。
   - 自能矩。

   `fdt_temperature` 的诊断对象已存在。它是峰拟合，宽谱会落进 5 类失败之一，所以建议另加一个不依赖拟合的 FDT 残差。
6. **V 键近似的弱耦合 ED 指数**（`HubbardModel::with_v` 已支持）。
7. **用 ED 的双时 `G^R`**（`RealTimeEvolution::green_retarded`，目前无集成测试使用）验证相互作用轨迹上的 `tr_arpes` / `tr_pes` / `ldos` 内容。
8. **把 KadanoffBaym 与 nQIST 的外部参照落成可复跑的检查**，例如极小的入库参考表加 ignored 测试。
9. **清理已知容忍**：Kanamori TPH 不收敛的 `continue` 至少显式登记为缺口；线程等价的文字与断言取其一致。

### 优先级 3【新，中】规模：内存预检与削减每个 k 点的轮廓数

计划的"第一优先"是 16×16 配 `nt ≈ 1000`，至今没有跑过。按 README 自己的计数（GW、梯子、Migdal、Hubbard-Holstein 每个 k 点 13 条轮廓）与唯一完整的大规模实测（8×8、400/400、5.84 GB，README 第 656 行）外推，内存随 `B = (nt+1)(nt+2) + (ntau+1)(nt+2)` 线性放大：

- 16×16、`nt = 1000`、`ntau = 400` 时 GW 约 100 GB，远超 64 GB 的目标机器。
- 50 GB 预算内 16×16 的 GW 只到 `nt ≈ 650–700`。

这是我用文档数字做的外推，不是测量。

10. **`--dry-run` 打印内存估算并做预检**。公式已核实，PLAN.md 第 7 节本来就要求"分配前预检"，现在只存在于手写表里。
11. **削减每个 k 点的玻色集**。每省一条标量轮廓集，在该规模下省约 5.75 GB。可查的候选：
    - Migdal 的闭式自由传播子 `D0`。
    - 仅用于能量的关联集。
    - 胞周期副本。

### 优先级 4【新，中】收敛的稳健性

12. **归一化收敛度量**，让容差不随 `ntau`、块尺寸漂移。它可能是细网格触底与 12×12 停摆的共同原因，值得先做一次对照实测。
13. **启动块加混合或 Anderson**。现在 Kanamori GW 在 RPA 极点附近的停滞只能靠放宽 `mats_tol` 绕过。
14. `residual_stride = 1` 让每个传播步多一次 Σ 求值加一次 Dyson 解。保留为可调项即可，不建议改默认。

### 优先级 5【新，中】并行的便宜部分

15. **动态取块**：D5 里"只做便宜部分"的选项（作用域线程内动态领块、小栈）没有测过，针对的是已测得的 12–19% 不均衡。
16. **探针求解相互独立**，可跨源步与正负号并行；代价是并发时内存成倍，需要权衡。
17. **热路径去分配**、pair 基的三角函数查表、`sunset` 的元组循环移出时间循环、`screen_bonds` 并行化。

### 优先级 6【新，小】观测量

18. **等时磁化率 `χ_q(t,t)` 时间序列**：直接读辅助块对角，不占额外内存，是判断失稳方向的现成诊断。
19. **选定非对角元素的谱**：`wigner_elements_shaped` 已被 `two_particle` 使用。
20. **合并 `dos` 与 `dos_t`**。

### 优先级 7【曾否决】只列出供你重新权衡

这些需要新理论或改计划，我不建议在没有新目标时重启。若只挑两项，我选动量空间的 Kanamori（多轨道晶格是非平衡 MBPT 最有用的地方）和 checkpoint（小时级运行的廉价保险，现在失败只留 `failure.txt`）。

- 动量空间的 `U'`/`J`。
- SOC 与复跃迁。
- 声子顶角修正，声子与 GW/梯子组合。
- 移动窗口与稳态。
- checkpoint 与续算。
- 自适应步长。
- 线程池（D5）。
- 库矩阵乘（D4）。
- k 空间带 V 的 2B 交换项降阶（G29）。

### 我的综合建议

按 1 → 2 → 3 推进。优先级 1 消除静默错误，半天到一天。优先级 2 的性价比最高，它让"守恒近似"成为回归保护的性质，也是后续任何性能改造的安全网。优先级 3 直接决定计划的第一优先目标能否在这台机器上跑起来。

---

## 四、说明与未覆盖项

- **没有运行测试套件**。它会重写 `docs/acceptance/approximation-error/` 下的误差表，超出只读探索的范围；需要的话我可以补跑 quick 与 release 两档。
- **没有修改仓库**，结束时 `git status` 为空。
- **规模数字**全部是外推或文档值；16×16 从未实测。
- **未逐条复核的子代理结论**已用 ○ 标出。若要据此动手，先读对应行。
- **没有把报告写进仓库**。如果你希望像 12-07 那次一样留档，我可以存成 `docs/assessment/2026-12-09-capability-matrix-and-directions.md`。

---

以上为原文。以下为 2026-12-14 补的现状对照。

---

## 五、现状对照（2026-12-14，V26 之后）

本节不在原文里。v5 的十七个阶段（V15–V26，加上插入的 V15b、V23b、V21b、V20b 与负责人命令的 V25b）已全部完成，V26 的门禁是 quick 与 release 两档均 931 通过 / 0 失败 / 35 忽略。下表逐条给出原文每一项的现状；“第 n 节”指 `docs/acceptance/v5-index.md` 的节号。

### 5.1 能力矩阵的变化（原文第一、二节）

- 近似名从 25 个增加到 31 个。`[hubbard-holstein]` 新增 `gw+migdal`、`tpp+migdal`、`tph+migdal` 及各自的 `+cross`（V25：电子部分换成 GW 或梯子，声子一侧停在 Migdal 水平）。`[lattice]` 的七个名字另接受 Kanamori 列表 `up`、`j`、`jp` 及其按对列表（V24：每个 k 点上是同一 site 的 Kanamori 顶点，`tpp` 以整个顶点为梯格）。`[hubbard-holstein]` 不再一概拒绝 `V`：不带 `+cross` 的名字按其电子部分在 `[lattice]` 上的规则接受，带 `+cross` 的名字接受 site-orbital 到自身的键（V21、V21b、V25）。
- 模型层：`[kanamori]` 的 `J'` 可以不等于 `J`（`jp`、`jp_pair`，V21）；`[lattice]` 有了 Kanamori（动量空间，V24）。
- 观测量从 20 个名字增加到 21 个：`equal_time`（等时两粒子关联，V20）。`self_energy` 与 `tr_pes` 也可用于 cluster 与 kanamori 表（V20）；`double_occupancy_total` 在 `[hubbard-holstein]` 上可用（V20），带键 `v` 时在 cluster、lattice 与不带 `+cross` 的 Hubbard-Holstein 名字上可用（相互作用能按道分解，V20b）；报告行 `run.drift_sz`（全部模型，V20）；`two_particle` 与 `equal_time` 在声子表上给通道即取电子部分的两粒子块（V25b）。
- 求解器：`--dry-run` 给出峰值内存的估算，`--memory-budget` 做预检（V18）；每个 k 点的轮廓数减少（V23、V23b，README 的 Scale limits 有削减前后的实测峰值）；每个线程一个 `DysonWorkspace`（V23b）；估算计入两粒子观测量（`two_particle`、`equal_time`）在首次调用时物化的块（V27）。原文列出的其余“不存在的”项（checkpoint 与续算、自适应步长、非均匀网格、卷积缓存、移动窗口与稳态变体）维持范围外。

### 5.2 原文第二节的问题

| 条目 | 现状 | 交付于 |
|---|---|---|
| A1 声子表上的 conserving 响应静默无输出 | 先在配置层拒绝，随后实现：声子表走探测路径，每个源都解 | V15、V19（第 1、5 节） |
| A2 团簇自旋轨道上限只在运行期失败 | 配置层报错，退出码 1 | V15（第 1 节） |
| A3 重复的驱动目标被静默忽略 | 配置层报错 | V15（第 1 节） |
| A4 单 site-orbital、单 q 点的 `.i` 目标不可用 | 接受 | V15（第 1 节） |
| A5 TOML 拒绝 `u = [0.0, 1]` | 接受（整数与浮点算同一类数值）；PLAN.md 附录 C.1 与 README 的语法段于 V26 对齐 | V15、V26（第 1 节） |
| A6 `quasiparticle` 的 `omega_max` 限定峰搜索 | 语义写进文档（README 的 `quasiparticle` 行）；代码未改 | V15（第 1 节） |
| A7 示例配置只定义 `release` 预设 | V28：29 个带 `release` 预设的示例各加 `quick` 预设（四个键取基础网格的值），`--profile quick` 退出 0，与不带选项的运行相同（摘要为 `profile = quick`）；5 个最小输入与 12 个 `scale/` 配置不加 | V28（第 19 节） |
| B8 `dos` 与 `dos_t` 是同一个量 | 维持范围外 | – |
| B9 kernels 的死导出 | 维持范围外 | – |
| B10 收敛度量未归一 | 维持范围外 | – |
| B11 Migdal 构造函数不读 `u`/`v` | `KPointMigdal::new` 校验 U 与 `u`、`v` 键 | V15（第 1 节） |
| B12 线程等价测试的注释与断言不一致 | 文件头注释已对齐（`agree to 1e-12`）；`tests/threading.rs` 第 190 行一处用例的注释仍写 “bit for bit”，断言是 `<= 1e-12`；V27 把该用例的注释对齐为同一措辞（第 18 节） | V15、V27（第 1、18 节） |
| B13 热路径 | 维持范围外（`exchange_bonds` 的 `O(nk³)` 即 G29）；V23b 让 `screen_bonds` 只构造用到的屏蔽块，是内存削减，不改复杂度 | – |
| C14 README 的玻色轮廓数过期 | 已对齐；V26 用当前二进制的 dry run 复核：GW 18、梯子 12、Migdal 13、`2b+migdal` 15、带交叉图 29（含驱动的 6 个，单线程） | V15，其后 V23、V23b、V25、V26 |
| C15 README 的 “12 x 12 … > 1 h … 13.1 GB” 未说明未完成 | 已写明 “not completed（step 195 of 400 after 34.5 min）” | V15（第 1 节） |
| C16 `src/driver/mod.rs` 称每线程一个 `DysonWorkspace` | 文字先对齐，随后实现每线程一个（`docs/theory/threading.md` 第 3 节更正） | V15、V23b（第 11 节） |
| C17 其他过时措辞 | 已对齐 | V15（第 1 节） |
| D 被推翻的两条 | 无需处理 | – |

### 5.3 原文第 1.5 节里没有被独立参照验证的条目

| 条目 | 现状 | 交付于 |
|---|---|---|
| 非局域 `V` 的近似只验证到 `V²` | 带 `V` 的弱耦合指数对 ED（二聚体与 Kanamori 原子） | V16 (c)（第 2 节） |
| FDT 只在无相互作用体系上验证 | 点态 FDT 残差（参考谱先做 FDT 再采样加窗）与时间平移不变性，用于 2B、GW 二聚体与 Kanamori 原子；自能的 FDT | V16、V17 (b)（第 2、3 节） |
| `tr_arpes` 只在自由环上验证 | 谱观测量在相互作用轨迹上对 ED 的 `G^R` | V17 (a)（第 3 节） |
| 含时 Zeeman 驱动、`up.i` 驱动、`pulse` 形状没有物理级测试 | 未变，不在 v5 范围 | – |
| Kanamori TPH 不收敛即 `continue` | 在 `tests/kanamori_ladder.rs` 里显式登记为已容忍的不收敛 | V17 (d)（第 3 节） |
| 线程等价测试的注释与断言 | 见 5.2 的 B12 | V15 |
| KadanoffBaym 示例与 nQIST 的外部对照只存在于文档 | 三个 KadanoffBaym 对照脚本有 `--check` 模式（对归档输入复跑并与记录的偏差比较）；nQIST 的对照脚本不在其中 | V17 (c)（第 3 节） |

### 5.4 原文第三节的改进方向

| 方向 | 现状 | 交付于 |
|---|---|---|
| 1 声子表上的 conserving 响应 | 配置层先拒绝，再实现 | V15、V19 |
| 2 配置层前移校验（团簇上限、重复驱动、`.i` 目标、Migdal 构造函数） | 全部前移 | V15 |
| 3 TOML 的浮点数组接受整数字面量 | 接受 | V15 |
| 4 对齐文档（C 组与 `omega_max` 的语义） | 已对齐 | V15 |
| 5 关联平衡态上的恒等式（时间平移不变、FDT、求和规则） | 点态 FDT 残差、时间平移不变性、谱求和规则与自能的 FDT 是可回归的性质测试（`tests/properties.rs`）；自能矩未单独成项 | V16、V17 (b) |
| 6 `V` 键近似的弱耦合 ED 指数 | `tests/vertex.rs` 的 X、X-K | V16 (c) |
| 7 用 ED 的双时 `G^R` 验证谱观测量 | `tests/spectral_ed.rs`，并带进 `tr_arpes` 套件 | V17 (a) |
| 8 外部参照落成可复跑的检查 | 三个对照脚本的 `--check` | V17 (c) |
| 9 清理已知容忍 | 不收敛显式登记；线程等价的注释（余一处，见 B12） | V17 (d)、V15 |
| 10 `--dry-run` 的内存估算与预检 | 摘要的 `memory.*` 四行与 `--memory-budget` | V18 |
| 11 削减每个 k 点的玻色集 | 胞周期副本只在基矢位置不同处分配；Migdal 的能量关联集改为每步对角记录；步内临时集每线程一个缓冲；`gw` 的磁化率求解后生成；`D0` 未削减（为保持逐位不变） | V23、V23b（第 9、11 节） |
| 12 归一化收敛度量 | 维持范围外 | – |
| 13 启动块加混合或 Anderson | 不在 v5 范围 | – |
| 14 `residual_stride` | 未改，保持可调 | – |
| 15–17 并行的便宜部分、探针求解并行、热路径去分配 | 维持范围外（线程池 D5、库矩阵乘 D4） | – |
| 18 等时磁化率的时间序列 | `equal_time` | V20 |
| 19 选定非对角元素的谱 | 不在 v5 范围 | – |
| 20 合并 `dos` 与 `dos_t` | 维持范围外 | – |
| 优先级 7：动量空间的 `U'`/`J` | 可行性文档 `docs/theory/kpoint-kanamori.md` 与第一期实现 | V22、V24 |
| 优先级 7：声子与 GW/梯子组合 | 六个组合名 | V25 |
| 优先级 7 的其余八项（SOC 与复跃迁、声子顶角修正、移动窗口与稳态、checkpoint 与续算、自适应步长、线程池、库矩阵乘、k 空间带 `V` 的 2B 交换项降阶 G29） | 维持范围外 | – |

原文之外，负责人把 A 档的补全项列入 v5 并已交付：cluster 与 kanamori 表的 `self_energy`、`tr_pes`，全部模型的 `run.drift_sz`，Hubbard-Holstein 的 `double_occupancy_total`（V20）；Kanamori 的 `J'` 与带 `v` 的 Hubbard-Holstein（V21）；带键交叉图的同自旋交换图（V21b）；带键的 `double_occupancy_total`（V20b）。另有两处小修（V15b）与声子表上的两粒子观测量（V25b）。

原文的综合建议“按 1 → 2 → 3 推进”即负责人 2026-12-09 定的顺序，其后是 A 档、动量空间的 `U'/J` 与声子与 GW/梯子的组合（PLAN.md 第 11 节）。

### 5.5 原文第四节

“没有把报告写进仓库”一条自本文档起不再成立。“没有运行测试套件”一条：v5 每个阶段都以 quick 与 release 两档收尾，V26 的两档均为 931 通过 / 0 失败 / 35 忽略。
