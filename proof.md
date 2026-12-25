# Technical Audit, Solver Repair, and Multi-Protocol Exponent Report: PC-1875

**Problem:** `PC-1875` — *Protocol independence of force and gap exponents in disordered hard-sphere jamming*  
**Claim:** Partial result (forensic audit of the shared `fam11` Euler-timeout false-jamming bug, repaired FIRE + downward basin-refinement solver, exact variable-volume rigidity-matrix linear-response separation, finite-size jamming densities, and size-stratified protocol-comparison MLE estimates of $\gamma$ and $\theta_e$ at $N \in \{128, 256, 512\}$ in $d = 3$). **Does not** settle the open thermodynamic- and large-dimension-limit conjecture, and does **not** claim unconditional homogeneity of $\gamma$ across protocols at all finite sizes.

---

## 1. Model Definition & Shared `fam11` Lineage Disclosure

The archived `PC-1875` simulation studies a $d = 3$ 50:50 binary mixture of frictionless repulsive spheres in a cubic periodic box of side $L$:

- Diameters: $a_i = 1.4$ for $0 \le i < N/2$ and $a_i = 1.0$ for $N/2 \le i < N$.
- Exact moments: $\bar{a} = 1.2$, $\langle a^2 \rangle = 1.48$, polydispersity $\delta = \sqrt{1.48 - 1.44}/1.2 = 1/6 \approx 0.16666667$.
- Pair contact diameters: $\sigma_{SS} = 1.0$, $\sigma_{SL} = 1.2$, $\sigma_{LL} = 1.4$.
- Packing fraction: $L = \left(\frac{\pi}{6\phi}\sum_i a_i^3\right)^{1/3} = \left(\frac{0.312\pi N}{\phi}\right)^{1/3}$.
- Harmonic overlap potential: $U = \frac{1}{2}\sum_{r_{ij} < \sigma_{ij}}[d(1 - r_{ij}/\sigma_{ij})]^2$, normalized energy $e = U/(Nd)$, exact force magnitude $f_{ij} = \frac{d^2}{\sigma_{ij}}(1 - r_{ij}/\sigma_{ij})$. (Original `solve.cpp` stores $-h/\sigma_{ij}$, differing by the constant factor $d^2 = 9$, which cancels in $f_{ij}/\langle f \rangle$.)

**Shared-code disclosure:** `data/solve.cpp.gz` (`SHA-256: e3d31828b8fff9238f5150febd5f29c07e785266803416ffdc8cb4bb9fab2346`) is **byte-identical** to the original solver audited and repaired in our sibling `fam11` submission **`PC-4645` (`#7327`)**, and shared across `PC-4645`, `PC-1875`, `PC-1876`, `PC-4466`, and `PC-6774`. The FIRE + monotonic bisection repair pattern in `data/solve_fixed.cpp.gz` adapts `PC-4645`'s audited repair and adds three `PC-1875`-specific extensions: (i) downward basin-refinement bisection to eliminate coarse-step hysteresis and land cleanly at $e \approx 10^{-12}$ ($\Delta N_c = 0$ on `81.4%` of packings), (ii) six distinct preparation protocols including an overcompressed infinite-$T$ quench/decompression branch and $N = 512$ extensions, and (iii) exact variable-volume rigidity-matrix inversion to compute contact-opening participation ratios $P_r(\alpha)$.

---

## 2. Forensic Audit of Original `PC-1875` Archive (`512/512` Replicas Invalidated)

### Archived Shards (`data/orig_results_0..3.json.gz`, 2×2 Scan of `mc_sweeps` × `inc`)

All 512/512 replicas pass basic data-integrity checks (zero NaN/Inf, `parent_e == 0.0`, exact `sum(force_counts) == contacts`, and for `N = 128`, `len(sorted_distances) == 8128` with global minimum distance `1.000000 = sigma_SS`). However, **every single replica stopped in an unjammed, sub-isostatic state**:

| Shard | `sw` | `inc` | `N` | `n` | `phi` mean ± SEM | `Z_all` | Rattlers lb (%) | `N_nr == 0` | `grad >= 1e-10` | `e` median | `parent_accept` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | 100 | 0.008 | 128 | 64 | 0.598001 ± 0.000835 | 4.811 | 79.1% | 44/64 | 0 | 4.46e-20 | 0.2291 |
| 0 | 100 | 0.008 | 256 | 64 | 0.598259 ± 0.000786 | 4.812 | 93.5% | 58/64 | 0 | 4.02e-20 | 0.2291 |
| 1 | 3000 | 0.008 | 128 | 64 | 0.612304 ± 0.000729 | 4.808 | 77.2% | 43/64 | 3 | 5.25e-20 | 0.4994 |
| 1 | 3000 | 0.008 | 256 | 64 | 0.612712 ± 0.000600 | 4.767 | 94.1% | 58/64 | 1 | 4.82e-20 | 0.4994 |
| 2 | 100 | 0.002 | 128 | 64 | 0.602040 ± 0.001141 | 4.886 | 76.7% | 43/64 | 0 | 5.47e-20 | 0.2268 |
| 2 | 100 | 0.002 | 256 | 64 | 0.600947 ± 0.000722 | 4.898 | 90.6% | 55/64 | 0 | 5.29e-20 | 0.2268 |
| 3 | 3000 | 0.002 | 128 | 64 | 0.613040 ± 0.000667 | 4.828 | 78.4% | 43/64 | 0 | 5.68e-20 | 0.4990 |
| 3 | 3000 | 0.002 | 256 | 64 | 0.613540 ± 0.000597 | 4.846 | 89.2% | 54/64 | 0 | 5.65e-20 | 0.4990 |

*(Totals: `398/512` have `N_nr == 0` / 100% rattlers; `4/512` fail `grad_rms < 1e-10`; maximum `energy_over_Nd = 1.260e-19` across all 512 replicas. Shard-level medians in `verify.py`: `4.125e-20`, `5.008e-20`, `5.334e-20`, `5.657e-20`. Note `parent_accept` rises from `0.227–0.229` at 100 MC sweeps to `0.499` at 3000 MC sweeps because `descend(30000)` leaves newly separated spheres near contact, and 100 sweeps is insufficient to equilibrate the `phi = 0.48` hard-sphere fluid.)*

### Bugs Applicable to `PC-1875`
1. **Critical — Euler-timeout false jamming (`solve.cpp` lines 82–89, 162–169):** `descend(7000)` (`dt = 0.28/d^3 ≈ 0.01037`) hits its step limit well below jamming while `e >= 1e-8` and `grad ~ 5e-5–1e-4`, triggering the jamming exit without checking `grad < gtol` or backbone rigidity. Bisection locks onto `hi`, and final `descend(80000)` relaxes the state down to `e ~ 5e-20` and `Z_all ~ 4.8`.
2. **Critical — Missing rigid-backbone / Maxwell isostaticity check (lines 163–169):** Accepts states with `N_nr = 0` or sub-isostatic contact graphs.
3. **Minor — `Box::set()` guard (line 50):** Checks `saved.size() || x[0][0] != 0` instead of `L > 0`.
4. **Minor — Non-finite check (line 27):** Checks only lowercase `":nan"` / `":inf"`.
5. **Not triggered on `PC-1875` — Verlet skin (`skin = 0.20` vs `0.1 * max(a_i)`):** For binary 1.4:1 spheres, `0.1 * 1.4 = 0.14 < 0.20`, so unlike polydisperse `PC-4645` (`0.2222 > 0.20`), the largest gap bin is not truncated. (`solve_fixed.cpp` nonetheless uses `SKIN = 0.32` and exact `O(N^2)` final loops.)

### Zero-Confound Seed-0 Forensic Proof (Exact Original `descend(30000)` + `mc(sw)` Parent)

| Shard | Seed | Orig `phi` | Orig `e` | `e` after +500k Euler | Orig `rat` | Exact-Parent FIRE `phi_j` | Shift | FIRE `e` | FIRE `grad` | FIRE `N_nr` | `delta_Nc` |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 0 | `1875000000000` | 0.600009 | 6.419e-20 | 2.831e-27 | 128 | **0.637161** | +0.037152 | 1.003e-12 | 8.641e-14 | 120 | **0** |
| 1 | `1875001000000` | 0.608009 | 3.816e-20 | 1.691e-27 | 128 | **0.641689** | +0.033680 | 1.033e-12 | 9.330e-14 | 119 | **0** |
| 2 | `1875002000000` | 0.608009 | 1.260e-19 | 7.561e-27 | 25 | **0.640300** | +0.032291 | 1.010e-12 | 7.336e-14 | 125 | **0** |
| 3 | `1875003000000` | 0.606009 | 4.359e-20 | 2.008e-27 | 128 | **0.642899** | +0.036890 | 1.006e-12 | 9.969e-14 | 122 | **0** |

Notably, even shard 2 seed 0 — which had `rattlers_lb = 25` (`N_nr = 103`) in the original archive — collapses by **7 orders of magnitude** in energy (`1.26e-19 -> 7.56e-27`, `Z = 5.016`, `rat = 26`) under continued Euler relaxation, proving the original `114/512` non-empty graphs are also unjammed transient numerical overlaps rather than jammed states.

---

## 3. Repaired FIRE Solver (`data/solve_fixed.cpp.gz`) & Six-Protocol Ensemble

Key design choices in `solve_fixed.cpp`:
1. **FIRE minimization** (Bitzek et al., *PRL* 97, 170201, 2006) with `dt_init=0.02, dt_max=0.20, f_inc=1.1, f_dec=0.5, alpha_start=0.1, f_alpha=0.99, N_min=5`, stopping only at `grad_rms < gtol = 1e-13`.
2. **Rigid-backbone Maxwell criterion:** Requires `conv && e > 1e-10 && n_nr > 4 && delta_Nc >= 0` (coarse) and `e > 1e-12` (bisection), where $\Delta N_c = N_{c,\mathrm{nr}} - [d(N_{\mathrm{nr}} - 1) + 1]$.
3. **18-step monotonic bisection + downward basin refinement:** After finding `[lo, hi]` by compression (`inc = 0.008` or `0.002`), if `hi_state.e > 5e-12`, the jammed state is monotonically decompressed inside its own basin (`18` bisection steps, resolution `<= 3e-8`) to eliminate coarse-step rearrangement hysteresis and land cleanly at $e \approx 1.01\text{--}1.03\times 10^{-12}$. This yields `0` post-bisection nudges across all `960` replicas, `grad_rms / mean_force_nr <= 4.22e-8` (8 orders of magnitude of clean weak-force dynamic range!), and **`781/960` (`81.4%`) exact Maxwell isostaticity (`delta_Nc == 0`)**.
4. **Six preparation protocols (9 shards, `960` replicas, `699,467` NR contacts, `3,814,220` NR gaps `< 1`):**
   - `orig_fast_100` (shard 0): `phi_start = 0.48`, `100` MC sweeps, `inc = 0.008` (matched seeds `0..127`).
   - `orig_fast_3000` (shard 1): `phi_start = 0.48`, `3000` MC sweeps, `inc = 0.008` (matched seeds `0..127`).
   - `orig_slow_100` (shard 2): `phi_start = 0.48`, `100` MC sweeps, `inc = 0.002` (matched seeds `0..127`).
   - `orig_slow_3000` (shards 3, 6): `phi_start = 0.48`, `3000` MC sweeps, `inc = 0.002` (matched seeds `0..127` + `N=512` extension).
   - `anneal_0565_slow` (shards 4, 7): adaptive-step hard-sphere MC compression `0.48 -> 0.565` (`1000` sweeps per `+0.005` step) + `4000` eq sweeps at `0.565`, `inc = 0.002` (`N = 128, 256, 512`).
   - `overcomp_072_dec` (shards 5, 8): infinite-$T$ random initial configuration at `phi = 0.72` → FIRE quench → monotonic decompression bisection (`dec = 0.004`, `N = 128, 256, 512`).
5. **Exact `O(N^2)` diagnostics & 0.1-dex log-histograms:** Records `gap_nr_01dex` (`floor(-10 log10 h)`), `force_nr_all_01dex`, `force_nr_buck_01dex` ($\min(z_i^{\mathrm{nr}}, z_j^{\mathrm{nr}}) = 4$), `force_nr_bmin_01dex` (weakest contact on a $z^{\mathrm{nr}} = 4$ particle), `force_nr_ext_01dex` ($\min(z_i^{\mathrm{nr}}, z_j^{\mathrm{nr}}) \ge 5$), contact pair types (`SS/SL/LL`), global Steinhardt $Q_6$, and `MSD / d_bar^2`.

### Complete Fixed Ensemble (`960/960` Converged, `0` Overlaps, `0` Post-Bisect Nudges)

| Shard | Protocol | `N` | `n` | `phi_eq` | `phi_J` (mean ± SEM) | `phi_J` comp | `Z_nr` | `iso0/n` | `dNc` [min,med,max] | `e` med | `grel` max | `Q6` mean (max) | `acc` | `MSD/a^2` | `SS/SL/LL` |
|---:|---|---:|---:|---:|---:|---:|---:|---:|---|---:|---:|---:|---:|---:|---|
| 0 | `orig_fast_100` | 128 | 64 | 0.480 | 0.637659 ± 0.000560 | 0.637790 | 5.9719 | 59/64 | [0,0,7] | 1.03e-12 | 3.96e-8 | 0.0483 (0.0669) | 0.275 | 0.037 | 0.149/0.495/0.356 |
| 0 | `orig_fast_100` | 256 | 64 | 0.480 | 0.640800 ± 0.000355 | 0.641057 | 5.9879 | 54/64 | [0,0,9] | 1.02e-12 | 3.86e-8 | 0.0349 (0.0491) | 0.293 | 0.040 | 0.157/0.493/0.350 |
| 1 | `orig_fast_3000` | 128 | 64 | 0.480 | 0.638521 ± 0.000434 | 0.638796 | 5.9727 | 56/64 | [0,0,13] | 1.02e-12 | 3.94e-8 | 0.0485 (0.0751) | 0.503 | 0.691 | 0.152/0.489/0.358 |
| 1 | `orig_fast_3000` | 256 | 64 | 0.480 | 0.641154 ± 0.000344 | 0.641310 | 5.9887 | 54/64 | [0,0,19] | 1.02e-12 | 3.86e-8 | 0.0356 (0.0515) | 0.503 | 0.695 | 0.154/0.494/0.353 |
| 2 | `orig_slow_100` | 128 | 64 | 0.480 | 0.636148 ± 0.000573 | 0.636199 | 5.9684 | 60/64 | [0,0,1] | 1.01e-12 | 4.11e-8 | 0.0468 (0.0762) | 0.288 | 0.041 | 0.154/0.498/0.348 |
| 2 | `orig_slow_100` | 256 | 64 | 0.480 | 0.639393 ± 0.000379 | 0.639495 | 5.9869 | 53/64 | [0,0,11] | 1.01e-12 | 4.02e-8 | 0.0356 (0.0518) | 0.291 | 0.041 | 0.156/0.492/0.352 |
| 3 | `orig_slow_3000` | 128 | 64 | 0.480 | 0.637485 ± 0.000478 | 0.637525 | 5.9680 | 62/64 | [0,0,2] | 1.01e-12 | 3.97e-8 | 0.0497 (0.0715) | 0.504 | 0.682 | 0.156/0.487/0.357 |
| 3 | `orig_slow_3000` | 256 | 64 | 0.480 | 0.640102 ± 0.000427 | 0.640180 | 5.9869 | 54/64 | [0,0,9] | 1.01e-12 | 3.98e-8 | 0.0353 (0.0576) | 0.505 | 0.707 | 0.155/0.491/0.354 |
| 4 | `anneal_0565_slow` | 128 | 64 | 0.565 | 0.646296 ± 0.000317 | 0.646311 | 5.9672 | 62/64 | [0,0,1] | 1.01e-12 | 4.22e-8 | 0.0474 (0.0766) | 0.285 | 0.087 | 0.142/0.490/0.368 |
| 4 | `anneal_0565_slow` | 256 | 64 | 0.565 | 0.647472 ± 0.000221 | 0.647507 | 5.9868 | 55/64 | [0,0,13] | 1.01e-12 | 3.90e-8 | 0.0353 (0.0571) | 0.291 | 0.094 | 0.148/0.487/0.365 |
| 5 | `overcomp_072_dec` | 128 | 64 | 0.720 | 0.647815 ± 0.000375 | 0.647815 | 5.9672 | 63/64 | [0,0,1] | 1.01e-12 | 4.16e-8 | 0.0518 (0.0853) | — | — | 0.150/0.488/0.362 |
| 5 | `overcomp_072_dec` | 256 | 64 | 0.720 | 0.649738 ± 0.000261 | 0.649738 | 5.9843 | 58/64 | [0,0,1] | 1.01e-12 | 4.22e-8 | 0.0337 (0.0479) | — | — | 0.151/0.487/0.361 |
| 6 | `orig_slow_3000` | 512 | 64 | 0.480 | 0.642246 ± 0.000251 | 0.642327 | 5.9979 | 27/64 | [0,1,44] | 1.01e-12 | 3.79e-8 | 0.0241 (0.0370) | 0.503 | 0.713 | 0.156/0.490/0.354 |
| 7 | `anneal_0565_slow` | 512 | 64 | 0.565 | 0.648447 ± 0.000188 | 0.648475 | 5.9948 | 31/64 | [0,1,3] | 1.01e-12 | 3.87e-8 | 0.0255 (0.0378) | 0.290 | 0.094 | 0.150/0.485/0.365 |
| 8 | `overcomp_072_dec` | 512 | 64 | 0.720 | 0.650547 ± 0.000177 | 0.650547 | 5.9942 | 33/64 | [0,0,3] | 1.01e-12 | 4.01e-8 | 0.0233 (0.0330) | — | — | 0.152/0.484/0.364 |

- **Matched-seed shifts vs original (512 pairs):** `sh=0`: `+0.039658 ± 0.001055` (`t=37.59`), `+0.042541 ± 0.000795` (`t=53.50`); `sh=1`: `+0.026217 ± 0.000824` (`t=31.81`), `+0.028442 ± 0.000691` (`t=41.18`); `sh=2`: `+0.034108 ± 0.001208` (`t=28.23`), `+0.038447 ± 0.000834` (`t=46.11`); `sh=3`: `+0.024445 ± 0.000868` (`t=28.17`), `+0.026562 ± 0.000721` (`t=36.82`).
- **Bisection-resolution check (`data/conv_check_3.json.gz`, `bisect = 20`, `N = 128`, 8 reps):** `8/8` exact `delta_Nc = 0`, `max_grad = 9.99e-14`; on the `4` matched-seed `N = 128` pairs, `max|Delta phi_j| = 9.54e-10`.
- **Intermediate search convergence:** Across all `960` replicas, only `4` intermediate bracket-search calls hit `max_fire = 400,000` (`2` in shard `6` and `2` in shard `7`, `N = 512`); all `960/960` final states converged cleanly with `grad_rms <= 1.00e-13` and `0` post-bisect nudges.
- **Finite-size shifts in `phi_J` (all 9 strictly positive):** `256 - 128` spans `+0.001176 ± 0.000386` (`anneal_0565_slow`) to `+0.003245 ± 0.000687` (`orig_slow_100`); `512 - 256` equals `+0.002144 ± 0.000495` (`orig_slow_3000`), `+0.000975 ± 0.000290` (`anneal_0565_slow`), `+0.000808 ± 0.000316` (`overcomp_072_dec`).
- **Strong protocol spread in `phi_J`:** At `N = 256`, `phi_J` varies by **`0.01034`** across protocols (`Q = 1066.55`, `df = 5`, `p < 10^{-200}`).

---

## 4. Critical Exponents, Linear-Response Separation, and Protocol Homogeneity

### Statistical Estimators
- **Binned histograms (0.1-dex width):** Exact bounded multinomial MLE maximizing $\sum_k n_k \ln q_k(\alpha)$ where $q_k(\alpha) = (b_k^{\alpha+1} - a_k^{\alpha+1})/(x_{\max}^{\alpha+1} - x_{\min}^{\alpha+1})$, avoiding log-log OLS binning bias. Primary windows: gaps $h \in [10^{-4}, 10^{-1.5}]$ (bins `15..39`), forces $f/\langle f_{\mathrm{nr}} \rangle \in [10^{-2.5}, 10^{-0.7}]$ (bins `17..34`).
- **Response-filtered forces:** Exact bounded continuous MLE on raw contact forces $f/\langle f_{\mathrm{nr}} \rangle \in [10^{-2.5}, 10^{-0.7}]$.
- **Uncertainties:** Replica **cluster bootstrap** (`B = 1000` draws resampling whole packings, preserving intra-packing correlations).

### Exact Variable-Volume Rigidity-Matrix Linear Response (`362` Exact-Isostatic `N = 128` Packings, `131,264` Contacts)
For each exact-isostatic packing ($\Delta N_c = 0$, $N_{c,\mathrm{nr}} = 3(N_{\mathrm{nr}} - 1) + 1 = m + 1$), pinning one NR particle and adding the isotropic box-dilation column $\eta = \delta L / L$ yields the square invertible matrix $M = [A \mid \mathbf{r}/\bar{r}]$ satisfying $A\,\delta\mathbf{x} + \eta\,\mathbf{r} = \delta\mathbf{h}$. Inverting $M$ by Gauss-Jordan elimination with partial pivoting (`max_res = 5.84e-14`, last-row force-balance match vs harmonic forces `force_rel_err_max = 2.51e-5`) gives the exact contact-opening displacement $\delta\mathbf{x}^{(\alpha)}$ in column $\alpha$ and its COM-subtracted participation ratio:

$$P_r(\alpha) = \frac{\left(\sum_{i \in \mathrm{NR}} |\delta \mathbf{u}_i^{(\alpha)}|^2\right)^2}{N_{\mathrm{nr}} \sum_{i \in \mathrm{NR}} |\delta \mathbf{u}_i^{(\alpha)}|^4} \in [1/N_{\mathrm{nr}}, 1].$$

**Confusion matrix at weak forces ($f/\langle f_{\mathrm{nr}} \rangle < 0.1$, threshold $P_r = 0.05$):**

| | Localized (`P_r < 0.05`) | Extended (`P_r >= 0.05`) |
|---|---:|---:|
| Structural buckler ($\min(z_i, z_j) = 4$) | 2,959 | 1,423 |
| Non-buckler ($\min(z_i, z_j) \ge 5$) | **408** | 2,509 |

*(Across all `131,264` contacts: `z=4, loc`: 6,712; `z=4, ext`: 26,457; `z>=5, loc`: 3,061; `z>=5, ext`: 95,034.)*

The **`408` weak contacts with $\min(z_i, z_j) \ge 5$ yet $P_r < 0.05$** explain directly why naive structural $z \ge 5$ filtering (`theta_ext_z5 = 0.3557 ± 0.0071`) falls short of the fullRSB value `0.42311`, while exact response filtering plateaus cleanly on it across a $4\times$ range of $P_r$ cutoffs:

- `P_r >= 0.03`: $\theta_e = 0.3980 \pm 0.0177$ (95% CI `[0.3646, 0.4326]`, `n = 11,549`, `KS = 0.0166`)
- `P_r >= 0.05`: $\theta_e = \mathbf{0.4104 \pm 0.0180}$ (95% CI `[0.3740, 0.4456]`, `n = 10,332`, `KS = 0.0168`)
- `P_r >= 0.10`: $\theta_e = \mathbf{0.4231 \pm 0.0201}$ (95% CI `[0.3824, 0.4615]`, `n = 8,604`, `KS = 0.0161`)
- `P_r >= 0.20`: $\theta_e = \mathbf{0.4244 \pm 0.0236}$ (95% CI `[0.3794, 0.4712]`, `n = 6,178`, `KS = 0.0163`)

### Conditioning Artifact in `theta_buck`, `theta_bmin`, and `theta_loc(P_r < c)`
Because the fraction of contacts touching a $z = 4$ particle rises monotonically as $f \to 0$ (from `21.9%` at $f/\langle f \rangle \approx 0.79$ to `~91%` at $f/\langle f \rangle \approx 0.002$), restricting to `buck`, `bmin` (weakest force of a $z=4$ particle), or `P_r < c` yields a *conditional* distribution $P(f \mid \mathrm{loc}) \propto P(f)\,P(\mathrm{loc} \mid f)$ that is **not** a pure power law over $[10^{-2.5}, 10^{-0.7}]$: pooled `theta_buck = -0.0588` (`chi2/dof = 5.44`), `theta_bmin = -0.2262` (`chi2/dof = 12.99`), and `theta_resp_loc` drifts monotonically from `-0.3847` (`P_r < 0.03`) to `-0.0333` (`P_r < 0.20`). By contrast, the *unfiltered* distribution (`theta_all = 0.1182 ± 0.0058`, `chi2/dof = 1.68`) reflects the localized-mode tail $\theta_{\mathrm{all}} = \min(\theta_e, \theta_\ell)$ (cf. Lerner, Düring & Wyart 2013, Charbonneau et al. 2015).

### Protocol Homogeneity Tests: Size-Stratified (Unconfounded) and Legacy Pooled

> **Important correction (Revision 1):** Pooling protocols across *unequal* system-size mixes confounds protocol with $N$: `orig_fast_100`, `orig_fast_3000`, and `orig_slow_100` contain only $N \in \{128, 256\}$, whereas `orig_slow_3000`, `anneal_0565_slow`, and `overcomp_072_dec` also include $N = 512$. Because $\gamma$ increases markedly with $N$, the pooled $\gamma$ test (`Q = 8.31`, `df = 5`, `p = 0.1401`) **cannot** establish unconditional protocol homogeneity. Below we report unconfounded **per-$N$** and **size-matched** tests and restrict our homogeneity statement accordingly.

#### Per-Size Gap Exponent $\gamma$ (Primary Window $h \in [10^{-4}, 10^{-1.5}]$, $B_{\mathrm{boot}} = 2000$, $B_{\mathrm{perm}} = 10{,}000$)

| Protocol | $N = 128$ ($\gamma \pm \mathrm{SE}$, $\chi^2/d$, KS) | $N = 256$ ($\gamma \pm \mathrm{SE}$, $\chi^2/d$, KS) | $N = 512$ ($\gamma \pm \mathrm{SE}$, $\chi^2/d$, KS) |
|---|---:|---:|---:|
| `orig_fast_100` | $0.3497 \pm 0.0111$ (`1.20`, `0.0091`) | $0.3614 \pm 0.0078$ (`0.94`, `0.0034`) | — |
| `orig_fast_3000` | $0.3549 \pm 0.0099$ (`0.78`, `0.0091`) | $0.3713 \pm 0.0072$ (`0.97`, `0.0070`) | — |
| `orig_slow_100` | $0.3558 \pm 0.0085$ (`0.65`, `0.0075`) | $0.3593 \pm 0.0075$ (`0.65`, `0.0033`) | — |
| `orig_slow_3000` | $0.3566 \pm 0.0092$ (`1.29`, `0.0113`) | $0.3634 \pm 0.0072$ (`0.92`, `0.0046`) | $0.3751 \pm 0.0058$ (`1.19`, `0.0031`) |
| `anneal_0565_slow` | **$0.3142 \pm 0.0095$** (`1.42`, `0.0078`) | $0.3557 \pm 0.0071$ (`0.62`, `0.0037`) | $0.3637 \pm 0.0043$ (`0.93`, `0.0061`) |
| `overcomp_072_dec` | $0.3392 \pm 0.0110$ (`1.18`, `0.0130`) | $0.3561 \pm 0.0066$ (`1.14`, `0.0028`) | $0.3681 \pm 0.0045$ (`0.56`, `0.0021`) |
| **All present** | **`Q = 15.07`, `df = 5`, `p = 0.0101`** (perm `p_Q = 0.0176`, LRT `G = 9.36`, `p_G = 0.0219`, `p_spread = 0.0374`) | `Q = 3.30`, `df = 5`, `p = 0.6544` (perm `p_Q = 0.6571`, LRT `G = 2.51`, `p_G = 0.6733`) | `Q = 2.51`, `df = 2`, `p = 0.2845` (perm `p_Q = 0.3088`, LRT `G = 2.04`, `p_G = 0.2696`) |
| **Exact iso ($\Delta N_c = 0$)** | **`Q = 17.00`, `df = 5`, `p = 0.0045`** | `Q = 3.84`, `df = 5`, `p = 0.5728` | `Q = 1.02`, `df = 2`, `p = 0.6021` |
| **Subsets** | `ORIG-4`: `Q = 0.26, p = 0.9673`; `NO-ANNEAL-5`: `Q = 1.93, p = 0.7479`; `COMMON-3`: `Q = 10.31, p = 0.0058` | `ORIG-4`: `Q = 1.54, p = 0.6732`; `NO-ANNEAL-5`: `Q = 2.62, p = 0.6235`; `COMMON-3`: `Q = 0.74, p = 0.6903` | — |

Key findings from the stratified $\gamma$ analysis:
- **Significant heterogeneity at $N = 128$:** All 6 protocols fail homogeneity (`Q = 15.07`, `df = 5`, `p = 0.0101`; permutation `p_Q = 0.0176`, `p_G = 0.0219`), persisting on exact-isostatic ($\Delta N_c = 0$) packings (`Q = 17.00`, `p = 0.0045`). It is driven by `anneal_0565_slow` ($\gamma = 0.3142 \pm 0.0095$), which sits **$-0.0404 \pm 0.0107$ ($z = -3.80$)** below the `ORIG-4` weighted mean (`0.3547 ± 0.0048`; individual `orig_*` range `0.3497–0.3566`). Removing `anneal_0565_slow` restores homogeneity (`Q = 1.93`, `df = 4`, `p = 0.7479`). Descriptively, at $N = 128$ `anneal_0565_slow` also exhibits the lowest `SS` contact fraction (`0.1419` vs `0.1490–0.1557`), highest `LL` fraction (`0.3678` vs `0.3480–0.3620`), highest buckler contact fraction (`0.2666` vs `0.2457–0.2526`), and smallest mean backbone (`n_nr = 120.3` vs `121.0–122.5`), alongside limited diffusion (`MSD/a^2 = 0.087`, no swaps). We do not claim a proven causal mechanism.
- **Sharp contraction at $N = 256$ and $N = 512$ (primary window), with residual sensitivity noted:** Between $N = 128$ and $N = 256$, `anneal_0565_slow` jumps by $+0.0415 \pm 0.0119$ ($z = +3.49$), reducing `anneal_0565_slow - ORIG-4` to $-0.0083 \pm 0.0080$ ($z = -1.04$, `Q = 3.30`, `p = 0.6544`). At $N = 512$ (`3` protocols), `anneal_0565_slow - orig_slow_3000 = -0.0114 \pm 0.0072$ ($z = -1.58$, `Q = 2.51`, `p = 0.2845`; exact-isostatic `Q = 1.02`, `p = 0.6021`). However, `anneal_0565_slow` remains the lowest of the three `COMMON-3` protocols at every $N$, and at `N = 512` our uncertainty (`SE = 0.0043–0.0058`) cannot exclude a residual $\sim 0.01$ offset.
- **Equal-size-mix pooled checks:** Pooling `COMMON-3` across equal mixes of $N \in \{128, 256, 512\}$ ($n = 192$ each) yields `Q = 6.74`, `df = 2`, **`p = 0.0344`** (`orig_slow_3000 = 0.3694 ± 0.0043`, `anneal_0565_slow = 0.3548 ± 0.0036`, `overcomp_072_dec = 0.3608 ± 0.0036`). Pooling `ALL-6` across $N \in \{128, 256\}$ ($n = 128$ each) yields `Q = 10.15`, `df = 5`, `p = 0.0710`. This directly confirms that unequal size mixing had artificially relaxed the original pooled $p$-value to `0.1401`.
- **Per-size window sensitivity for $\gamma$ (`Q`, `p`-value; `anneal_0565_slow` in parentheses):**

| Window | $N = 128$ (`df = 5`) | $N = 256$ (`df = 5`) | $N = 512$ (`df = 2`) |
|---|---:|---:|---:|
| `deep` $[10^{-4.5}, 10^{-2.0}]$ | `2.72`, `0.7427` (`0.2977`) | `4.50`, `0.4805` (`0.3413`) | **`8.98`, `0.0112`** (`0.3409`) |
| `wide` $[10^{-4.5}, 10^{-1.5}]$ | `10.06`, `0.0737` (`0.3113`) | `2.20`, `0.8215` (`0.3472`) | `4.71`, `0.0947` (`0.3596`) |
| `primary` $[10^{-4}, 10^{-1.5}]$ | **`15.07`, `0.0101`** (`0.3142`) | `3.30`, `0.6544` (`0.3557`) | `2.51`, `0.2845` (`0.3637`) |
| `narrow` $[10^{-3.5}, 10^{-1.5}]$ | **`22.90`, `0.00035`** (`0.3093`) | `8.53`, `0.1293` (`0.3557`) | `1.89`, `0.3879` (`0.3703`) |
| `high` $[10^{-4}, 10^{-1.0}]$ | **`11.97`, `0.0352`** (`0.3434`) | **`15.32`, `0.0091`** (`0.3676`) | **`27.66`, `9.8e-7`** (`0.3711`) |

*(In `high`, upper-tail curvature toward the first peak enters, elevating $\chi^2/\mathrm{dof}$ to $1.32$–$1.51$ at $N=512$; in `deep`, $\chi^2/\mathrm{dof} \le 1.20$ at $N=512$, where `anneal_0565_slow = 0.3409 ± 0.0066` sits below `orig_slow_3000 = 0.3691 ± 0.0077` and `overcomp_072_dec = 0.3624 ± 0.0072`. Accordingly, we **restrict** our homogeneity claim: $\gamma$ is **not** unconditionally homogeneous across all 6 protocols and sizes at $N \le 512$.)*

#### Per-Size Homogeneity for $\phi_J$ and Force Exponents ($\theta$)

| Observable | $N = 128$ (`df = 5`) | $N = 256$ (`df = 5`) | $N = 512$ (`df = 2`) |
|---|---:|---:|---:|
| `phi_J` | `Q = 735.57`, `p = 1.0e-156` (sp `0.0117`) | `Q = 1066.55`, `p = 2.3e-228` (sp `0.0103`) | `Q = 738.93`, `p = 3.5e-161` (sp `0.0083`) |
| `theta_all` | `Q = 0.71`, `p = 0.9822` | `Q = 2.82`, `p = 0.7275` | `Q = 5.92`, `p = 0.0518` |
| `theta_ext` (`z >= 5`) | `Q = 0.88`, `p = 0.9718` | `Q = 7.96`, `p = 0.1585` | `Q = 2.77`, `p = 0.2504` |
| `theta_buck` (conditional) | `Q = 3.45`, `p = 0.6309` | `Q = 4.18`, `p = 0.5241` | `Q = 3.47`, `p = 0.1766` |
| `theta_bmin` (conditional, non-PL) | `Q = 4.07`, `p = 0.5392` | `Q = 8.36`, `p = 0.1377` | **`Q = 7.89`, `p = 0.0194`** |
| `theta_e` (`P_r >= 0.05`) | `Q = 1.67`, `p = 0.8925` (wm `0.4129 ± 0.0185`) | — | — |
| `theta_e` (`P_r >= 0.10`) | `Q = 0.82`, `p = 0.9758` (wm `0.4248 ± 0.0198`) | — | — |

*(Note: at $N = 512$, `theta_all` exhibits borderline tension driven by `overcomp_072_dec = 0.0896 ± 0.0162` vs `orig_slow_3000 = 0.1336 ± 0.0166` and `anneal_0565_slow = 0.1407 ± 0.0163`, whereas `theta_ext(z >= 5)` remains homogeneous at all three sizes and linear-response `theta_e` at $N = 128$ is strongly homogeneous across all 6 protocols.)*

#### Legacy Pooled-Across-Sizes Table (Retained for Provenance Only — Do Not Use Unstratified `gamma` for Homogeneity Claims)

| Observable | Weighted Mean ± SE | Spread (max − min) | Cochran's `Q` (`df = 5`) | `p`-value |
|---|---:|---:|---:|---:|
| `phi_J` (`N = 256`) | 0.64482 ± 0.00013 | **0.01034** | **1066.55** | **`< 1e-200`** |
| `gamma` (unequal $N$ mix) | 0.36087 ± 0.00183 | 0.01453 | 8.31 | 0.1401 *(confounded)* |
| `theta_all` (unequal $N$ mix) | 0.11854 ± 0.00582 | 0.04126 | 8.12 | 0.1495 |
| `theta_ext` (`z >= 5`, unequal $N$ mix) | 0.35605 ± 0.00740 | 0.05169 | 5.45 | 0.3633 |
| `theta_buck` (conditional) | −0.05781 ± 0.00779 | 0.06094 | 7.96 | 0.1584 |
| `theta_bmin` (conditional, non-PL) | −0.22688 ± 0.00684 | 0.07448 | 16.50 | 0.0056 |
| `theta_e` (`P_r >= 0.05`, `N = 128`) | 0.4129 ± 0.0185 | 0.0699 | 1.67 | **0.8925** |
| `theta_e` (`P_r >= 0.10`, `N = 128`) | 0.4248 ± 0.0198 | 0.0519 | 0.82 | **0.9758** |

Restricting strictly to exact-isostatic packings (`delta_Nc == 0`, `781/960`) leaves every pooled estimate unchanged within `0.5 sigma`: `gamma = 0.36229 ± 0.00218`, `theta_all = 0.11954 ± 0.00740`, `theta_ext_z5 = 0.36079 ± 0.00865`.

### Finite-Size Scaling & Window Sensitivity
| `N` | `n` | `c_nr` | `gamma` | `theta_all` | `theta_ext` (`z >= 5`) |
|---:|---:|---:|---:|---:|---:|
| 128 | 384 | 139,302 | **0.3450 ± 0.0041** (`chi2/d=1.57`) | 0.1170 ± 0.0120 | 0.3593 ± 0.0161 |
| 256 | 384 | 280,511 | **0.3611 ± 0.0030** (`chi2/d=0.98`) | 0.1173 ± 0.0094 | 0.3479 ± 0.0121 |
| 512 | 192 | 279,654 | **0.3690 ± 0.0028** (`chi2/d=1.45`) | 0.1196 ± 0.0098 | 0.3617 ± 0.0122 |

Window sensitivity at `N = 512` gives `gamma` in `[0.3577, 0.3828]`: `deep [10^-4.5, 10^-2.0]: 0.3577 ± 0.0044`, `wide [10^-4.5, 10^-1.5]: 0.3666 ± 0.0025`, `primary [10^-4, 10^-1.5]: 0.3690 ± 0.0031`, `narrow [10^-3.5, 10^-1.5]: 0.3743 ± 0.0033` (`chi2/d = 1.07`, `KS = 0.0015`), `high [10^-4, 10^-1.0]: 0.3828 ± 0.0016` (includes the incipient tail curvature toward the first peak). For `force_ext_z5` (all 960), `deep [10^-3.0, 10^-0.8]: 0.3644 ± 0.0084` (`chi2/d=1.16`), `primary: 0.3557 ± 0.0072` (`chi2/d=1.36`), `wide: 0.3465 ± 0.0059`, `mid [10^-2.0, 10^-0.5]: 0.3238 ± 0.0060` (`chi2/d=5.05`).

**Marginal-stability check:** Exact infinite-$d$ fullRSB predicts $\gamma = 0.41269\ldots$, $\theta_e = 0.42311\ldots$, and $\theta_\ell = 0.17462\ldots$, saturating Wyart's bounds $\gamma \ge 1/(2+\theta_e) = 0.41269$ and $\gamma \ge (1-\theta_\ell)/2 = 0.41269$. Plugging our response-filtered $\theta_e(P_r \ge 0.05) = 0.4104$ gives RHS $= 0.4149$. Our finite-$N$ gap exponent (`0.3613` pooled, `0.3690` at `N = 512`, `0.3743` narrow window) lies **`0.041–0.054` below** that bound and climbs monotonically with $N$ (`+0.0161` from `128 -> 256`, `+0.0079` from `256 -> 512`). This directly reproduces the finite-size hierarchy reported by Charbonneau et al. (*Phys. Rev. E* 104, 014102, 2021): $g(h)$ exhibits markedly stronger finite-size suppression than $P(f)$.

---

## 5. Verified Literature Comparison

1. **P. Charbonneau, J. Kurchan, G. Parisi, P. Urbani, and F. Zamponi**, *Glass and Jamming Transitions: From Exact Results to Finite-Dimensional Descriptions*, Annu. Rev. Condens. Matter Phys. **8**, 265–288 (2017) (`arXiv:1605.03008`) — Review source where `PC-1875` is posed.
2. **G. Folena, P. Charbonneau, P. K. Morse, R. Díaz Hernández Rojas, and F. Ricci-Tersenghi**, *The geometry of jamming algorithms in the random Lorentz gas*, Proc. Natl. Acad. Sci. U.S.A. **122** (45), e2422096122 (2025) (`arXiv:2410.05784`) — Restates the algorithmic-universality / protocol question as open while finding robust universal force distributions across greedy vs reluctant volume-ascent schemes in the random Lorentz gas.
3. **P. Charbonneau, J. Kurchan, G. Parisi, P. Urbani, and F. Zamponi**, *Fractal free energy landscapes in structural glasses*, Nature Commun. **5**, 3725 (2014) (`arXiv:1404.6809`) — Exact fullRSB derivation of Gardner roughness, marginality, and jamming critical exponents.
4. **P. Charbonneau, E. I. Corwin, G. Parisi, and F. Zamponi**, *Jamming Criticality Revealed by Removing Localized Buckling Excitations*, Phys. Rev. Lett. **114**, 125504 (2015) (`arXiv:1411.3975`) — Reports exact $d = \infty$ predictions $\gamma = 0.41269\ldots$, $\theta_e = 0.42311\ldots$, and $\theta_\ell = 0.17462\ldots$, and separates localized bucklers ($Z = d + 1$ with one weak contact) from extended modes.
5. **E. Lerner, G. Düring, and M. Wyart**, *Low-energy non-linear excitations in sphere packings*, Soft Matter **9**, 8252 (2013) (`arXiv:1302.3990`) — Derives the two marginal-stability bounds $\gamma \ge 1/(2+\theta')$ and $\gamma \ge (1-\theta)/2$, reporting finite-$d$ estimates $\gamma \approx 0.38$, $\theta \approx 0.17$, $\theta' \approx 0.44$.
6. **M. Ozawa, L. Berthier, and D. Coslovich**, *Exploring the jamming transition over a wide range of critical densities*, SciPost Phys. **3**, 027 (2017) (`arXiv:1705.10156`) — Confirms isostaticity and $\gamma = 0.41269$ across a wide J-line generated via swap MC in 3D polydisperse hard spheres.
7. **P. Charbonneau, E. I. Corwin, R. C. Dennis, R. Díaz Hernández Rojas, H. Ikeda, G. Parisi, and F. Ricci-Tersenghi**, *Finite size effects in the microscopic critical properties of jammed configurations: A comprehensive study of the effects of different types of disorder*, Phys. Rev. E **104**, 014102 (2021) (`arXiv:2011.10899`) — Demonstrates universal $\gamma = 0.41269\ldots$ and $\theta_e = 0.42311\ldots$ across undercompressed and overcompressed disordered models (violated for near-crystalline packings), and proves finite-size effects are much stronger in $g(h)$ than in $P(f)$.
8. **J. Zhang, J. Si, N. Xu, and H. Tong**, *Universal Jamming Criticality and Self-Organizing Principles from Disorder to the Limit of Perfect Crystalline Order*, Phys. Rev. Lett. (2026), DOI `10.1103/lyqg-k6tk` (`arXiv:2607.17549`) — Extends disordered jamming criticality continuously toward the crystal limit away from the singular close-packed point.
9. **C. S. O'Hern, L. E. Silbert, A. J. Liu, and S. R. Nagel**, *Jamming at Zero Temperature and Zero Applied Stress: the Epitome of Disorder*, Phys. Rev. E **68**, 011306 (2003) (`arXiv:cond-mat/0304421`) — Establishes Point J, isostaticity, finite-size shifts, and the overcompressed quench protocol.
10. **P. Charbonneau, E. I. Corwin, G. Parisi, and F. Zamponi**, *Universal Microstructure and Mechanical Stability of Jammed Packings*, Phys. Rev. Lett. **109**, 205501 (2012), DOI `10.1103/PhysRevLett.109.205501` — Numerical study of universal microstructure and marginal stability across $d$.
11. **E. Bitzek, P. Koskinen, F. Gähler, M. Moseler, and P. Gumbsch**, *Structural Relaxation Made Simple*, Phys. Rev. Lett. **97**, 170201 (2006), DOI `10.1103/PhysRevLett.97.170201` — Introduces the FIRE minimization algorithm implemented in `data/solve_fixed.cpp.gz`.
12. **E. DeGiuli, E. Lerner, C. Brito, and M. Wyart**, *Force distribution affects vibrational properties in hard-sphere glasses* (arXiv title: *The force distribution affects vibrational properties in hard sphere glasses*), Proc. Natl. Acad. Sci. U.S.A. **111** (48), 17054–17059 (2014), DOI `10.1073/pnas.1415298111` (`arXiv:1402.3834`) — Studies 50:50 bidisperse 1.4:1 spheres in 2D (event-driven hard-disk compression to $p = 10^{12}$, $\phi_c \approx 0.83$, compared with 2D shear jamming in Lerner et al. 2012 and 3D overdamped hard-sphere compression in Lerner et al. 2013) and 3D (FIRE quench/decompression of soft spheres to $z_c = 6$, up to $N = 8000$ in quad precision), measuring the unfiltered weak-force exponent $\theta_f = 0.17 \pm 0.02$ independently of preparation in 2D and 3D and deducing $\theta_e = 2\theta_f/(1-\theta_f) \approx 0.41$ under marginal-stability saturation (also reporting a slightly larger $\theta_f \approx 0.22$–$0.23$ for $N = 4000$ monodisperse 3D packings).
13. **V. Babu and S. Sastry**, *Criticality and marginal stability of the shear jamming transition of frictionless soft spheres*, Phys. Rev. E **105**, L042901 (2022), DOI `10.1103/PhysRevE.105.L042901` (`arXiv:2201.09726`) — Studies 50:50 bidisperse 1.4:1 harmonic soft spheres in 2D and 3D, comparing exact single-self-stress ($N_{ss} = 1$) states prepared by isotropic compression ($\phi_j \approx 0.661$ in 3D) and athermal quasistatic shear jamming along $\phi_J < \phi < \phi_j$ ($\phi = 0.656, 0.658, 0.660$ in 3D; $\phi = 0.8485, 0.8499$ in 2D). Separating localized and extended contacts structurally via the $z = d + 1$ buckler criterion (Charbonneau et al. 2015), it finds cumulative force distributions $G(f/\langle f \rangle)$ consistent with the fullRSB values $\theta_e = 0.42311\ldots$ and $\theta_\ell = 0.17462\ldots$ identically for isotropic and shear jamming, while noting that 3D gaps are better described by $\gamma \approx 0.38$ (attributed to strong finite-size effects in $g(h)$ as in Charbonneau et al. 2021).

### What This Submission Adds to DeGiuli et al. (2014) and Babu & Sastry (2022)

1. **Forensic audit and replacement of the archived `PC-1875` (`fam11`) dataset:** Neither paper audits the archived `descend(7000)` Euler-timeout solver; we prove all `512/512` archived replicas are unjammed/sub-isostatic and release a converged, SHA-256- and tamper-verified `960`-packing replacement ensemble.
2. **Direct linear-response measurement of $\theta_e$ (and quantification of structural-filter leakage):** DeGiuli et al. (2014) deduced $\theta_e \approx 0.41$ indirectly from unfiltered $\theta_f = 0.17 \pm 0.02$ by assuming saturation of Wyart's equalities, while Babu & Sastry (2022) separated contacts using the structural $z = d + 1$ buckler criterion on cumulative distributions. We invert the variable-volume rigidity matrix $M = [A \mid \mathbf{r}/\bar{r}]$ directly on `362` exact-isostatic 3D binary 1.4:1 packings (`131,264` contacts), identify `408` weak contacts ($f/\langle f_{\mathrm{nr}}\rangle < 0.1$) with $\min(z_i, z_j) \ge 5$ that remain localized ($P_r < 0.05$) — explaining the gap between structural $\theta_{\mathrm{ext}}(z \ge 5) = 0.3557$ and response-filtered $\theta_e = 0.4104$–$0.4244$ — and explicitly diagnose the non-power-law conditioning artifact in `buck`, `bmin`, and $P_r < c$ histograms ($\chi^2/\mathrm{dof} = 5.44, 12.99$).
3. **Formal fixed-$N$, MLE-based homogeneity tests across six isotropic protocols:** Complementary to Babu & Sastry's higher-density ($\phi = 0.656$–$0.661$) isotropic-vs-shear comparison, we probe six isotropic protocols spanning $\phi_J = 0.636$–$0.651$ using bounded multinomial/continuous MLE, replica cluster-bootstrap SEs, and permutation tests stratified strictly by $N$. This exposes significant $N = 128$ heterogeneity in $\gamma$ (`anneal_0565_slow` lower by $0.040$, `Q = 15.07, p = 0.010`) and window-sensitive tension at $N = 512$ (`deep`, `high`), demonstrating that pooling across unequal $N$ mixes or relying on visual overlays can obscure finite-size protocol dependence in $g(h)$.

---

## 6. Explicit Limitations

- **Open problem not closed:** Provides finite-$N$, $d = 3$ numerical evidence only; does **not** prove or refute protocol independence in the $N \to \infty$ or $d \to \infty$ limits, nor construct an admissible counterexample protocol.
- **Finite-size protocol tension in $\gamma$ (restricted homogeneity claim):** At $N = 128$, `gamma` is significantly heterogeneous across the 6 protocols (`Q = 15.07`, `df = 5`, `p = 0.0101`; permutation `p_Q = 0.0176`), driven by `anneal_0565_slow` (`0.3142 ± 0.0095` vs `0.3497–0.3566` for the four `orig_*` protocols). While this deficit contracts sharply at $N = 256$ (`Q = 3.30, p = 0.6544`) and $N = 512$ (`Q = 2.51, p = 0.2845`) in the primary window, `anneal_0565_slow` stays lowest at every $N$, the `COMMON-3` size-matched pooled test remains significant (`Q = 6.74, p = 0.0344`), and `N = 512` retains window-sensitive tension in `deep` (`Q = 8.98, p = 0.0112`) and `high` (`Q = 27.66, p = 9.8e-7`). Our precision at $N = 512$ (`SE = 0.0043–0.0058`) cannot rule out a residual $\sim 0.01$ offset.
- **Finite size:** $N \in \{128, 256, 512\}$ remains below the $N \ge 4096$–$16384$ regime needed to saturate $\gamma \to 0.41269$ and close the $0.044$ gap to the Wyart marginal-stability bound.
- **Limited equilibration in `anneal_0565_slow` and `orig_*_100`:** `MSD / d_bar^2` equals `0.037–0.041` for `orig_*_100`, `0.087–0.094` for `anneal_0565_slow` (supercooled binary 1.4:1 without swaps), and `0.682–0.713` for `orig_*_3000`. Higher J-line densities (`phi_J > 0.66`) require longer equilibration or swap-MC-compatible polydisperse models.
- **Response analysis restricted to `N = 128`:** Dense Gauss-Jordan inversion was run on `362` exact-isostatic `N = 128` packings; extending sparse linear-response solves to `N >= 1024` would sharpen $\theta_e$ and directly measure the localized exponent $\theta_\ell$ in the far weak-force tail ($f/\langle f \rangle < 10^{-3}$) free of the crossover above $0.03$.
- **Original archive status:** `data/orig_results_0..3.json.gz` are archived strictly for auditability and provenance; their `phi` and histogram values must not be used as jammed-state measurements.
