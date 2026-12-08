# P1 验收用例表（容器与自洽驱动）

本表按 PLAN.md 第 6.1 节的格式写成，是 P1 的第一项任务。每条用例写明测试过滤名、输入、近似与通道、参考、比较的分量、范数、时间区间、阈值或"仅报告"。标记"待校准"的阈值在用作硬性验收之前先记录校准依据，然后冻结。

## 测试档

测试档由环境变量 `FEYNMAN_TEST_PROFILE=release` 选择，默认 quick。测试档只选择数值参数集。

| 参数 | quick | release |
|---|---|---|
| `nt` / `ntau` | 20 / 24 | 40 / 64 |
| `tmax` / `beta` | 1.0 / 2.0 | 2.0 / 4.0 |
| 步长 `h` | 0.05 | 0.05 |
| 积分阶数 `order` | 1–5 逐阶 | 1–5 逐阶 |
| 迭代设置（用例 A–D） | 三段阈值 1e-13、最大次数 200、`mix = 1`、`step_mix = 1`、`residual_tol = 1e-10`（Anderson 记忆长度取缺省 5，用例 G 显式取 0） | 同左 |

## 公共输入

- 初态：热平衡（Matsubara 轴），费米统计，`mu = 0.1`。
- 哈密顿量：`d = 2` 的非对易矩阵 `H(t) = Ha + a(t) Hb`，`a(t) = 0.3 cos(1.7 t)`，`Ha = [[-0.4, 0.1i], [-0.1i, 0.6]]`，`Hb = [[0.3, 0.2], [0.2, -0.2]]`（与 KadanoffBaym `tests/dyson/eom.rs` 的含时哈密顿量同形）。
- 耦合：P1 没有物理相互作用。测试近似只用两种构造：零自能 `Σ = 0`；给定自能 `Σ = 0.3 G0[Hb]`（`Hb` 的自由传播子乘 0.3，`mu_s = 0.1`）。
- 驱动：只有 `H(t)` 的含时调制；无电场、无 `mu(t)`。
- 自旋块存储：全部用例走稠密路径（`d = 2` 当作两个自旋轨道）；按自旋路径只由用例 I 检查。
- 范数：除特别说明外都是逐元素最大绝对误差 `max |x - y|`，在写明的分量与区间上取最大。

## 测试位置

- 文件内单元测试（`#[cfg(test)] mod tests`，在所测文件底部）：`src/config/*.rs`、`src/greens.rs`、`src/driver/{steps,solve,residual,event}.rs`、`src/output/table.rs`，含用例 I、L、M；用 `cargo test --lib <过滤名>` 运行。
- 集成测试 `tests/driver.rs`：驱动用例 A–H、K（走公开 API），共享输入与测试近似在 `tests/util/`（`input.rs` 公共输入与测试档，`sigma.rs` 四个测试近似）；用 `cargo test --test driver <过滤名>` 运行。
- 集成测试 `tests/cli.rs`：P0 的命令行用例与用例 J。

## 用例

| 编号 | 过滤名 | 输入 | 近似与通道 | 参考 | 比较的分量 | 时间区间 | 阈值 / 仅报告 |
|---|---|---|---|---|---|---|---|
| A | `tests/driver.rs::zero_sigma_matches_library` | 公共输入 | `Σ = 0` | 直接顺序调用库的 `dyson_mat` → `dyson_start` → `dyson_timestep_ws`（同一 `mu`、`H`、网格、方法） | `mat`、`ret`、`lmix`、`less` 的全部存储元素 | 整个轮廓 | ≤ 1e-12，阶数 1–5，quick 与 release |
| B | `tests/driver.rs::zero_sigma_converges_to_from_ham_cf` | 公共输入，`tmax` 固定为测试档的 `nt0 * h0`，`nt` 依次取 `nt0, 2 nt0, 4 nt0`，步长 `h = h0 / 1, h0 / 2, h0 / 4` | `Σ = 0` | 库的 `from_ham_cf`，`fix_hamiltonian = true`，`cf_order = 4`，同一 `mu`，同一 `h` | 四个分量的全部存储元素 | `[0, tmax]` | 误差随 `h` 细化严格单调下降；观察阶 `(log2(e1/e3)) / 2 >= 0.8 * min(order, 4)`。校准值（P1-12 冻结，`h0 = 0.05`）：quick 档 `k = 1..5` 的 `e1` 依次 6.2e-4、1.9e-5、2.4e-6、1.4e-7、2.6e-8，`e3` 依次 3.9e-5、3.2e-7、9.3e-9、1.7e-10、8.2e-12；release 档（`tmax = 2.0`、`beta = 4`）`e1` 依次 9.3e-4、3.5e-5、2.7e-6、2.9e-7、3.7e-8，`e3` 依次 5.8e-5、5.5e-7、1.1e-8、2.8e-10、9.3e-12。观察到的阶：`k = 1, 2, 3` 分别为 2、3、4（后向差分阶 `k + 1`），`k = 4, 5` 约 4.8、5.6（受参考的 `cf_order = 4` 插值限制） |
| C | `tests/driver.rs::start_and_propagation_boundaries` | `nt = order`（无传播步）与 `nt = order + 1`（恰一步） | `Σ = 0` | 同 A | 同 A | 整个轮廓 | ≤ 1e-12，阶数 1–5 |
| D | `tests/driver.rs::given_sigma_matches_library` | 公共输入，`Σ = 0.3 G0[Hb]` | 给定自能（与 `G` 无关） | 同 A，但传入同一给定 `Σ` | 同 A | 整个轮廓 | ≤ 1e-12，阶数 1–5；每段恰迭代一次即收敛 |
| E | `tests/driver.rs::reset_after_matsubara` | 公共输入，`Σ = 0` | 记录调用的测试近似 | — | `reset()` 的调用次数与时机 | — | 恰在 Matsubara 段被接受后、启动块第一次求 `Σ` 之前调用一次 |
| F | `tests/driver.rs::convergence_threshold_stops_loop` | 公共输入 | 自能按迭代序号按已知比例变化 | — | 三段各自的停止迭代与记录的误差 | — | 停在第一个 `err < tol` 的迭代，日志误差与参考值一致到 1e-15 |
| G | `tests/driver.rs::mixing_preserves_equal_time_constraints` | 公共输入，`nt = 12`，`step_mix = 0.5`、`mix = 0.5`、`anderson = 0`，最大次数均为 2 | 一个随调用次数线性增长、永不收敛的测试近似（分别卡在传播与 Matsubara 段），其余段见给定 `Σ = 0.3 G0[Hb]` | 库的 `dyson_mat`（同一 `Σ`） | 传播行两次混合后的 `ret(n,n)`、`less(0,n)` 与 `lmix(n,0)`；Matsubara 分量两次混合后的全部块 | 第一个传播行；整个 Matsubara 轴 | 混合公式 `g = mix * g_solved + (1 - mix) * g_old`：传播行 `ret(n,n) = -i`、`less(0,n) = -lmix(n,0)†` 到 1e-14；Matsubara 分量等于 `0.5 * g2 + 0.25 * g1`（`g1`、`g2` 是库对第 1、2 次调用的 `Σ` 的解）到 1e-15；两种情况都返回 `NotConverged`，带阶段、KB 步与迭代次数 2 |
| H | `tests/driver.rs::max_iterations_error_exit` | 公共输入，最大次数设为 2 | 三个不收敛的测试近似（分别卡在 Matsubara、启动块、传播） | — | 错误值 | — | 三种各返回 `NotConverged`，带阶段、KB 步、迭代序号、误差 |
| I | `greens::tests::dense_layout_uses_the_spin_orbital_index`、`greens::tests::diagonal_layout_stores_one_block_per_spin`（原 `spin_layout_paths`；判据 `spin_layout` 的真值表用例随 v4 的 V2f 于 2026-12-07 删除：布局按表示固定） | 合成网格 | — | — | 两种存储路径的块尺寸与指标往返 | — | 稠密：`idx = (site × n_orb + orb) × 2 + spin`；按自旋：每 k 点两块 `n_orb × n_orb` |
| J | `tests/cli.rs::solver_grid_violations` | 基础配置合法，预设或命令行覆盖后违规 | — | — | 退出码与诊断字段 | — | 退出码 1；诊断指向覆盖值的行；`ntau` 奇数、`ntau < order`、`nt < order` 各一例 |
| K | `tests/driver.rs::auxiliary_residual_over_limit` | 公共输入，`nt = 12` | 带辅助量的测试近似：`X` 解 VIE2 `[1 + 0.2 G] * X = G0[Ha]`，`Σ = X`，每次内层求解后检查 `vie2_residual`；Matsubara 修正次数取 0 | 同一近似取 6 次修正 | 错误值 | — | 0 次修正返回内层残差超限错误（`Inner(Matsubara, 0)`，辅助量名 `X`，消息以 `Matsubara residual` 开头、以 `exceeds residual_tol 1.000000e-10` 结尾）；6 次修正时三段的内层残差都低于 `residual_tol`，驱动通过 |
| L | `residual::tests::library_dyson_solution_residuals`、`residual::tests::library_vie2_solution_residuals`（`src/driver/residual.rs` 文件内；支持性单测 `matsubara_kernel_matches_the_library`、`perturbed_solution_has_a_large_residual`） | 公共输入 | — | 库的 `dyson()` 与 `vie2()` 的解（Matsubara 法 fixpoint；`vie2` 的核含外推的新行） | `lmix`（全部行）、`ret`（启动块左方程、传播行的内部列与最内 k 列）、`less`（传播列）、`boundary`，VIE2 的 `mat`/`ret`/`lmix`/`less`；显式 Matsubara 核 `dyson_mat_kernel` 与库的 `g0`、`F` 逐元素相等 | 整个轮廓与每个传播行 | ≤ 1e-10，阶数 1–5；扰动一个元素后 `ret`、`lmix`、`less`、`boundary` 的残差 > 1e-4 |
| M | 同 L 的两个测试在 `--nocapture` 下打印的 `dyson all` 与 `vie2 all` | 公共输入 | — | 同 L | 库自身解的误差底：Dyson 的 Matsubara 方程残差 `mat`（fixpoint 法）与启动块 `less` 的残差 `less_start`（两者不作判据） | 整个轮廓 | 仅报告：记录库自身的误差底，不作判据 |
| N | `tests/driver.rs::anderson_accelerates_the_matsubara_loop` | 公共输入，`nt = 12`，`mix = 0.5`，Matsubara 最大次数 100，启动最大次数 0（把运行截在启动块，只看 Matsubara 段） | 瞬时自能 `Σ_h = 4 ρ`（伙伴密度） | — | Matsubara 段的迭代误差序列与被接受迭代的非线性残差 | Matsubara 分量 | `anderson = 0`（纯线性混合）至少 40 次迭代（`(1 - mix)` 尾巴或不收敛）；`anderson = 5` 至多 25 次达到 `mats_tol`（实测 quick 20 次、release 18 次，约每步一个数量级），被接受迭代的残差 ≤ 1e-10，返回 `NotConverged { stage: Start, iterations: 0 }`。加速器本身见 `src/driver/anderson.rs` 文件内的单测（仿射不动点至多 `memory` 步、零残差原样返回、`memory = 0` 等于线性混合、记忆截断、带鞍点的非线性映射收敛） |

## 说明

1. 驱动的非线性残差检查用"重解缺陷"：对被接受（可能经过混合）的迭代结果，用最终的 `Σ` 再调用一次库的求解器（`dyson_mat` / `dyson_start` / `dyson_timestep_ws`），与被接受的 `G` 比较 `distance_at`。这样定义与求解器的离散方程完全一致，且不依赖 Matsubara 求解方法。用例 L 的方程残差是独立的诊断工具，在库解上验证其有效范围。
2. 残差里的 lesser 卷积按库的 Dyson/VIE2 求解器的方式合成：三个部分卷积 `incr_convolution_ret_less`、`incr_convolution_less_adv`、`incr_convolution_lmix_rmix`，对角块直取，不做起步替换（库的 `incr_convolution_less` 在 `tstp <= 2k + 2` 时把对角块取为 `-Acc^<(t,t)†`，只对严格反厄米的对角块与求解器一致；自洽迭代中的核只在截断误差意义上满足这一点，用它会报出 1e-7 量级的伪残差）。
3. 用例 M 记录的两个误差底来自库本身：Matsubara 的 Fourier 方法在频域求解，其时间域方程残差约 1e-5；启动块 `less` 分量由库的自举给出，阶数 ≥ 3 时方程残差约 1e-5–3e-5（`h = 0.05`）。它们不作为 Feynman 的判据。
