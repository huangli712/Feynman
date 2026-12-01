# P2 验收用例表（团簇模型、HF 与基础观测量）

本表按 PLAN.md 第 6.1 节的格式写成，是 P2 的第一项任务。每条用例写明测试过滤名、输入、近似与通道、参考、比较的分量、范数、时间区间、阈值或“仅报告”。标记“待校准”的阈值在用作硬性验收之前先记录校准依据，然后冻结。

## 测试档

测试档由环境变量 `FEYNMAN_TEST_PROFILE=release` 选择，默认 quick。测试档只选择数值参数集。

| 参数 | quick | release |
|---|---|---|
| `nt` / `ntau` | 20 / 24 | 40 / 64 |
| `tmax` / `beta` | 1.0 / 5.0 | 2.0 / 5.0 |
| 步长 `h` | 0.05 | 0.05 |
| 积分阶数 `order` | 2 | 4 |
| 迭代设置 | Matsubara/start 阈值 1e-13、`step_tol = 1e-12`、最大次数 500/200/200、`mix = 1`（解析参考用例 D、G 用 `mix = 0.5`）、`step_mix = 1`、`residual_tol = 1e-10` | 同左 |

用例 D、D'、E、B、C、B' 在两档上都按 `order = 2` 与 `order = 4` 各跑一遍。

## 公共输入

- 初态：热平衡（Matsubara 轴），费米统计。系综为巨正则，化学势 `mu` 由 `SolverContext` 固定给出，是求解器使用的 `mu`。
- 模型：单轨道团簇，`eps = 0`，跃迁 `t = 1`（键 `(0, 1)`，开边界链或二聚体），在位 `U`，非局域 `V`（键 `(0, 1)`），均由用例指定。
- 驱动：`U(t)`、`V(t)` 的淬火与斜坡，跃迁 `h_ij(t)` 的斜坡，`mu(t)` 的斜坡；形状由 `model::drive` 给出（阶跃、线性、sin²）。
- 自旋：两个自旋通道显式存储，走稠密路径；P2 的模型没有自旋翻转与自旋依赖的场，密度矩阵在自旋空间块对角，`n_{i up} = n_{i down}`。
- 能量约定：物理能量是 `H_phys = H_hop + eps + H_int` 的期望值，不含 `- mu N`；`mu(t)` 只作为相对于求解器 `mu` 的对角平移进入 `h_eff`。粒子数 `N` 与 `E_phys` 在 `[N, H_phys] = 0` 下守恒（含 `mu(t)` 驱动）。
- 范数：除特别说明外都是逐元素最大绝对误差 `max |x - y|`，在写明的分量与区间上取最大。守恒量按每粒子归一：`|Delta N| / N`、`|Delta E| / N`，`N` 取漂移基点处的值。

## 测试位置

- 文件内单元测试（`#[cfg(test)] mod tests`，在所测文件底部）：`src/model/{cluster,drive}.rs`、`src/observables/{density,energy}.rs`、`src/sigma/hf.rs`，含用例 F、H、I、J、K、L；用 `cargo test --lib <过滤名>` 运行。
- 集成测试 `tests/cluster.rs`：驱动、HF 与观测量联动的用例 A–E、G、B'，走公开 API；网格与迭代设置是该文件自己的 `Grid`、`Run`（`beta = 5`），`tests/util/` 只提供 `is_release`、`max_abs_difference` 与 `ZeroSelfEnergy`；用 `cargo test --test cluster <过滤名>` 运行。
- 配置层的边界用例（F 的配置部分）在 `src/config/typed.rs` 的文件内测试与 `tests/cli.rs`，随 P2-9 的配置模式实现。

## 用例

| 编号 | 过滤名 | 输入 | 近似与通道 | 参考 | 比较的分量 | 时间区间 | 阈值 / 仅报告 |
|---|---|---|---|---|---|---|---|
| A | `tests/cluster.rs::free_limit_matches_zero_sigma` | 二聚体 `t = 1`，`U = V = 0`，`mu = 0.1`，无驱动 | HF（`Sigma_HF = 0`） | P1 的零自能近似跑同一驱动与网格 | `mat`、`ret`、`lmix`、`less` 的全部存储元素 | 整个轮廓 | ≤ 1e-12，quick 与 release（同一离散方程，差值为舍入） |
| B | `tests/cluster.rs::particle_number_conserved` | 二聚体 `t = 1`，`U: 0 -> 2` 淬火（`t = 0`），`V: 0 -> 0.5` 线性斜坡 `[0, 0.5]`，`mu = 1`；另加一例 `mu(t)` 的 sin² 斜坡 `1 -> 1.4`，`[0, 0.5]` | HF | 漂移基点：Matsubara 值 `N^M` | `N(t) = Tr rho(t)` | `[0, tmax]` | `max abs(N(t) - N^M) / N^M`：`order = 2` ≤ 5e-3，`order = 4` ≤ 1e-3（两档；截断误差，实测值见校准记录） |
| C | `tests/cluster.rs::energy_conserved_after_drive` | 同 B；驱动在 `t = 0.5` 结束 | HF | 漂移基点：驱动结束后的第一个步 `N(0.5)`、`E(0.5)` | `E_tot(t) = E_kin + E_pot`（GM 公式，HF 关联项为零） | `[0.5, tmax]` | `max abs(E(t) - E(0.5)) / N`：`order = 2` ≤ 2e-2，`order = 4` ≤ 4e-3（两档；截断误差） |
| B' | `tests/cluster.rs::conservation_drifts_refine` | B 的淬火二聚体（`mu = 1`），`V` 斜坡分别为线性与 sin²；步长 `h` 依次减半（quick：0.05、0.025；release：0.05、0.025、0.0125），`tmax` 不变 | HF | 上一步长的漂移 | `abs(dN)/N`、`abs(dE)/N`（同 B、C） | `[0, tmax]`、`[0.5, tmax]` | 每减半一次，两个漂移都至少降到上一步长的 1/6 |
| D | `tests/cluster.rs::hubbard_atom_hf_analytic` | 单格点 `t = 0`，`eps = 0`，`U` 与 `mu` 取下表四组，无驱动（初态即 HF 平衡） | HF，自旋对称分支 | 标量不动点 `n_sigma = f(U n_sigma - mu)`，`f` 为 `beta` 下的费米函数，阻尼迭代到 1e-14（与代码无关的独立求解） | Matsubara 密度 `n_sigma^M`、双占据 `d^M = n_up n_down` | Matsubara | `abs(n_sigma - ref) <= 1e-10`，`abs(d - ref) <= 1e-10`；半填充组 `mu = U/2` 要求 `d = 1/4`。实时部分：`max abs(n_sigma(t) - n_sigma^M)` 在 `[0, tmax]` 上 `order = 2` ≤ 1e-6，`order = 4` ≤ 1e-10（无驱动时密度恒定，差值为静态传播的截断误差） |
| D' | `tests/cluster.rs::hubbard_atom_quench_density_constant` | 单格点，`U: 0 -> 2` 淬火，`mu = 0.3`，`beta = 5` | HF | 初态自由值 `n_sigma(0) = f(-mu) = 0.817574476194`，`d(0) = 0.668428024123`；单格点下 `N_sigma` 各自守恒，HF 密度不随时间变 | `n_sigma(t)`、`d(t) = n_up n_down` | `[0, tmax]` | `max abs(n_sigma(t) - f(-mu))` 与 `max abs(d(t) - f(-mu)^2)`：`order = 2` ≤ 2e-3，`order = 4` ≤ 5e-6（`t = 0` 的阶跃使实时漂移比格式阶数低一阶：`O(h^2)` 与 `O(h^4)`） |
| E | `tests/cluster.rs::mu_shift_is_diagonal_and_physical` | 二聚体 `t = 1`，`U = V = 0`，`mu = 0.1`，`mu(t) = 0.1 + 0.3 step(t)`；(i) 用 HF 跑 `mu(t)`；(ii) 用零自能跑 `h(t) = h - 0.3 step(t) I`、`mu` 固定；(iii) 用 HF 跑无斜坡的 `mu = 0.1` | (i) 与 (ii) 同一离散方程；(iii) 的密度矩阵 | (i) 的四个分量对 (ii)；(i) 的 `rho(t)` 对 (iii) | 整个轮廓；(iii) 比较在 `[0, tmax]` | (i) 对 (ii) ≤ 1e-12（`order = 2`、`4`）；(i) 的 `rho(t)` 对 (iii) 逐元素之差：`order = 2` ≤ 2e-3，`order = 4` ≤ 5e-6（纯 `mu(t)` 驱动下 `[N, H_phys] = 0`，密度矩阵不变，差值为截断误差） |
| F | `src/model/cluster.rs::size_boundary` | 自旋轨道数 24、25、26 | — | PLAN 2.1：接受 24，拒绝 26；总数含自旋恒为偶数 | 构造函数的返回 | — | 24 与 26 之外：`24 -> Ok`，`26 -> Err`；计数校验层 `25 -> Err`（奇数），单独测 |
| G | `tests/cluster.rs::spin_resolved_density_reference` | 二聚体 `t = 1`，`beta = 5`，`U` 与 `mu` 取下表，无驱动 | HF，自旋对称分支 | 标量不动点 `n_sigma = (f(-1 + U n_sigma - mu) + f(1 + U n_sigma - mu)) / 2`，独立求解 | `n_{i up}^M`、`n_{i down}^M`（两个格点各自），`d_i^M` | Matsubara | ≤ 1e-10；两个格点、两个自旋的值相同 |
| H | `src/model/drive.rs::*` | 三种形状，`[t0, t1] = [0.2, 0.7]` | — | 解析定义 | 端点值、单调性、中点值 | — | `s(t <= t0) = 0`、`s(t >= t1) = 1`；线性中点 `0.5`；sin² 中点 `0.5`；`0 <= s <= 1`；步进网格上离散单调 |
| I | `src/model/cluster.rs::index_mapping` | `sites = 3`，`orbitals = 2` | — | `idx = (site * orbitals + orb) * 2 + spin` | 往返映射、越界 | — | 往返恒等；全部 `idx` 恰为 `0..12` 的一个排列；越界索引 panic |
| J | `src/observables/density.rs::double_occupancy_*` | 构造的密度矩阵 | — | 2x2 自旋块行列式的展开式 | `d_i` | — | 一般块：`rho_uu rho_dd - rho_ud rho_du`；块对角时等于 `n_up n_down` |
| K | `src/sigma/hf.rs::hartree_and_fock_terms` | 构造的 `GreenSet`（已知的 `rho`），二聚体 `U`、`V` | HF | 解析（`docs/theory/hf.md` 式 (HF)）：`h_eff_(i sigma)(i sigma) = eps_i + U n_{i, -sigma} + sum_{j != i} V_ij n_j`，`h_eff_(i sigma)(j sigma) = t_ij - V_ij rho_(i sigma)(j sigma)`（`i != j`，`rho_ab = <c^dag_b c_a>`，与 `h_eff` 同序） | `h_eff` 的全部元素 | — | ≤ 1e-14 |
| L | `src/observables/energy.rs::gm_energy_equals_hf_expectation` | 构造的 `rho`、`h`、`Sigma_HF` | HF | 直接按密度矩阵展开的 HF 期望值 | `E_kin`、`E_pot`、`E_tot` | — | ≤ 1e-12；`E_tot` 与 `(Tr[h rho] + <H_int>_HF)` 一致 |

## 用例 D、G 的参考值

费米函数 `f(x) = 1 / (1 + exp(beta x))`，`beta = 5`。用阻尼不动点迭代（`x <- (x + g(x)) / 2`，20000 步，起点 `0.5`）独立算出，与被测代码无关；只有自旋对称分支（`n_up = n_down`）。

| 用例 | 模型 | `U` | `mu` | `n_sigma` | `d = n_sigma^2` |
|---|---|---|---|---|---|
| D | 原子 | 0.5 | 0.25 | 0.500000000000 | 0.250000000000（半填充，`mu = U/2`） |
| D | 原子 | 0.5 | 0.3 | 0.538414859089 | 0.289890560487 |
| D | 原子 | 1 | 0 | 0.235501052831 | 0.055460745884 |
| D | 原子 | 0.5 | 0.5 | 0.686492042856 | 0.471271324904 |
| G | 二聚体 `t = 1` | 2 | 1 | 0.500000000000 | 0.250000000000（半填充） |
| G | 二聚体 `t = 1` | 1 | 0.3 | 0.492610186731 | 0.242664796071 |
| G | 二聚体 `t = 1` | 1 | 0 | 0.467685210839 | 0.218729456438 |
| G | 二聚体 `t = 1` | 1 | 0.5 | 0.500000000000 | 0.250000000000（半填充） |
| G | 二聚体 `t = 1` | 2 | 0.5 | 0.471341373986 | 0.222162690831 |

用例 D' 的初态自由值：`n_sigma(0) = f(-0.3) = 0.817574476194`，`d(0) = 0.668428024123`。

参考值给到 12 位小数，阈值按 1e-10 判。参数点都选在自旋对称分支稳定、唯一的区域（不动点迭代的斜率 `abs(U beta f (1 - f)) < 1`，各行为 0.62、0.62、0.90、0.54（原子）与 0.07、0.05、0.15、0.03、0.28（二聚体）），使 `mix = 1` 的 Matsubara 迭代收敛到自旋对称分支；磁化分支不作为 P2 的判据。

## 校准记录（2026-12-02，`h = 0.05`，`beta = 5`）

实测差值如下（测试在 `--nocapture` 下打印同样的数值）：

| 用例 | 量 | quick `order = 2` | quick `order = 4` | release `order = 2` | release `order = 4` |
|---|---|---|---|---|---|
| B（`mu` 固定 / sin² 斜坡） | `abs(dN)/N` | 6.2e-4 / 3.4e-4 | 1.2e-4 / 7.8e-5 | 1.3e-3 / 6.6e-4 | 1.2e-4 / 7.8e-5 |
| C（同上） | `abs(dE)/N` | 2.2e-3 / 1.1e-3 | 3.9e-4 / 3.5e-4 | 4.4e-3 / 2.2e-3 | 3.9e-4 / 3.5e-4 |
| D（四组中的最大） | `abs(n_sigma(t) - n_sigma^M)` | 3.3e-8 | 2.0e-12 | 7.7e-8 | 6.1e-12 |
| D' | 密度 / 双占据 | 1.1e-4 / 1.9e-4 | 2.1e-7 / 3.4e-7 | 2.8e-4 / 4.5e-4 | 6.8e-7 / 1.1e-6 |
| E (iii) | `max abs(rho - rho')` | 5.2e-5 | 1.3e-7 | 1.3e-4 | 4.2e-7 |

结论：

- 这些差值都是格式的截断误差，不是错误：Matsubara 轴上的量（D、G 的解析参考值）在 1e-10 内成立；实时漂移随 `h` 收敛（B'）。
- 收敛阶（B'，quick 档，`h: 0.05 -> 0.025 -> 0.0125`）：`order = 2` 时 N 与 E 的漂移每减半降 7.4–8.0 倍（三阶，`k + 1`）；`order = 4` 配 sin² 斜坡降 16–23 倍（四阶；`t = 0` 的淬火阶跃使格式降一阶）；`order = 4` 配线性斜坡只降 8 倍——线性斜坡在驱动结束处有折角（系数只 `C^0`），卷积求积跨折角降阶，与阶数无关。因此 B、C 保留线性斜坡作为最坏情形的阈值，B' 用 sin² 斜坡检验格式的固有阶数。
- 最初预设的 1e-10（B、C、D'、E 的实时部分）是解析恒等式的精度，不是离散格式的精度；已按上表冻结，阈值留 2–10 倍余量。
- `step_tol` 取 1e-12：`order = 4`、`nt = 80` 时校正迭代停在 1.5e-13 的舍入水平，1e-13 会误报不收敛。
- D、G 的 Matsubara 迭代用 `mix = 0.5`：原子 `(U, mu) = (1, 0)` 的不动点斜率 0.9，`mix = 1` 时 500 次内到不了 1e-13。
