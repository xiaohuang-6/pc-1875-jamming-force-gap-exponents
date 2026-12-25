# PC-1875: Audited Euler-Timeout Bug, FIRE Repair, Linear-Response Separation, and Multi-Protocol Force/Gap Exponents in 3D Binary 1.4:1 Hard-Sphere Jamming

Self-contained, machine-verified **partial result** for Physics Commons problem `PC-1875` (*Protocol independence of force and gap exponents in disordered hard-sphere jamming*).

> **Scope & Status:** This submission does **not** prove or refute protocol independence of $\gamma$ and $\theta_e$ in the thermodynamic ($N \to \infty$) and large-dimension ($d \to \infty$) limits. It documents and repairs the critical Euler-timeout false-jamming bug in the archived `fam11` solver (`data/solve.cpp.gz`, shared byte-identically with sibling submission `PC-4645` / `#7327`), publishes a converged FIRE + downward basin-refinement solver (`data/solve_fixed.cpp.gz`), reports **960 converged, rigid, amorphous 3D 50:50 binary 1.4:1 packings** (`N in {128, 256, 512}`, `699,467` non-rattler backbone contacts, `3,814,220` non-rattler gaps `h < 1`) across **6 preparation protocols** whose jamming densities span `Delta phi_J = 0.0103` (`Q = 1066.55`), separates localized buckling excitations from extended modes via **exact variable-volume rigidity-matrix inversion** on **362 exact-isostatic `N = 128` packings**, and measures $\gamma$ and $\theta_e$ with replica cluster-bootstrap confidence intervals.

## Key Verified Findings

1. **Critical Euler-Timeout Bug in Original `solve.cpp` (All 512 Archived Replicas Invalidated):**
   The archived solver (`data/solve.cpp.gz`, SHA-256 `e3d31828b8fff9238f5150febd5f29c07e785266803416ffdc8cb4bb9fab2346`, byte-identical to `PC-4645` `#7327` and the remaining `fam11` problems `PC-1876`, `PC-4466`, `PC-6774`) declares jamming after `descend(7000)` overdamped Euler steps finish with `energy_over_Nd >= 1e-8`, without checking gradient convergence or backbone rigidity. All **512/512** original replicas stopped in **unjammed, sub-isostatic** states: `phi = 0.5980–0.6135`, `Z_all = 4.77–4.90 < 6`, median `energy_over_Nd = 4.1e-20 – 5.7e-20`, **`398/512` with `100%` rattlers (`N_nr = 0`)**, and **`4/512` failing `grad_rms < 1e-10`**. Continuing Euler descent for `500,000` steps on seed `0` of shards `0–3` drives `energy_over_Nd` down by 7 decades to `1.7e-27 – 7.6e-27` — including shard `2` seed `0` (`rattlers_lb = 25`), proving even non-empty low-degree graphs are unjammed. (Unlike polydisperse `PC-4645`, binary 1.4:1 satisfies `0.1 * max(a_i) = 0.14 < 0.20`, so the Verlet-skin defect does not trigger here.)

2. **Repaired FIRE + Downward Basin-Refinement Solver (`960/960` Converged, `781/960` Exact Isostatic `delta_Nc = 0`):**
   Replacing Euler timeouts with converged FIRE minimization (`grad_rms < 1e-13`, Bitzek et al. 2006), 18-step monotonic bisection, downward basin refinement to `e ~ 1.0e-12` (`grad_rms / mean_force_nr <= 4.22e-8`), rigid-backbone checks (`N_nr > 4`, `delta_Nc = N_c,nr - [3(N_nr - 1) + 1] >= 0`), and exact `O(N^2)` diagnostics shifts all **512/512** matched-seed jamming densities upward by **`+0.0244` to `+0.0425`** (paired `t = 28.17` to `53.50`). Across all 6 protocols (`0` post-bisect nudges, `Q6 <= 0.0853` vs FCC `0.5745`):

| Protocol | `N` | `n` | `phi_J` (mean ± SEM) | Orig `phi` shift (`t`) | `Z_nr` | Exact `delta_Nc=0` | `Q6` mean | `gamma` (MLE, 95% CI) | `theta_ext` (`z>=5`) | `theta_e` (`P_r>=0.05`) |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| `orig_fast_100` | 128/256 | 128 | 0.637659 / 0.640800 | +0.0397 (37.6) / +0.0425 (53.5) | 5.972 / 5.988 | 113/128 | 0.048 / 0.035 | 0.3577 ± 0.0063 | 0.3435 ± 0.0252 | 0.4455 ± 0.0419 |
| `orig_fast_3000` | 128/256 | 128 | 0.638521 / 0.641154 | +0.0262 (31.8) / +0.0284 (41.2) | 5.973 / 5.989 | 110/128 | 0.049 / 0.036 | 0.3660 ± 0.0060 | 0.3275 ± 0.0235 | 0.4245 ± 0.0455 |
| `orig_slow_100` | 128/256 | 128 | 0.636148 / 0.639393 | +0.0341 (28.2) / +0.0384 (46.1) | 5.968 / 5.987 | 113/128 | 0.047 / 0.036 | 0.3581 ± 0.0058 | 0.3273 ± 0.0240 | 0.3756 ± 0.0463 |
| `orig_slow_3000` | 128/256/512 | 192 | 0.637485 / 0.640102 / 0.642246 | +0.0244 (28.2) / +0.0266 (36.8) | 5.968 / 5.987 / 5.998 | 143/192 | 0.050 / 0.035 / 0.024 | 0.3693 ± 0.0041 | 0.3790 ± 0.0161 | 0.4232 ± 0.0482 |
| `anneal_0565_slow` | 128/256/512 | 192 | 0.646296 / 0.647472 / 0.648447 | — | 5.967 / 5.987 / 5.995 | 148/192 | 0.047 / 0.035 / 0.026 | 0.3548 ± 0.0036 | 0.3631 ± 0.0141 | 0.3881 ± 0.0473 |
| `overcomp_072_dec` | 128/256/512 | 192 | 0.647815 / 0.649738 / 0.650547 | — | 5.967 / 5.984 / 5.994 | 154/192 | 0.052 / 0.034 / 0.023 | 0.3607 ± 0.0035 | 0.3552 ± 0.0154 | 0.4105 ± 0.0439 |

3. **Size-Stratified Protocol Comparisons Despite `Delta phi_J = 0.0103` (`Q = 1066.55`):**
   Because `orig_fast_100`, `orig_fast_3000`, and `orig_slow_100` contain only `N in {128, 256}` while the other 3 protocols also include `N = 512` (and `gamma` grows with `N`), the earlier pooled `gamma` test (`Q = 8.31`, `p = 0.1401`) confounded protocol with size mix and **cannot** support unconditional homogeneity across protocols. Stratified strictly by `N` (`B_boot = 2000`, `B_perm = 10,000`, primary window `h in [10^-4, 10^-1.5]`):
   - **`gamma` at `N = 128` (6 protocols, `df = 5`):** **heterogeneous** — `Q = 15.07`, **`p = 0.0101`** (perm `p_Q = 0.0176`, LRT `p_G = 0.0219`; exact-isostatic `Q = 17.00, p = 0.0045`), driven by `anneal_0565_slow` (`0.3142 ± 0.0095`, `-0.0404 ± 0.0107` below `ORIG-4`'s `0.3497–0.3566`). Excluding `anneal_0565_slow` yields `Q = 1.93, p = 0.7479`.
   - **`gamma` at `N = 256` (6 protocols, `df = 5`):** `Q = 3.30`, **`p = 0.6544`** (perm `p_Q = 0.6571`; `anneal_0565_slow = 0.3557 ± 0.0071`).
   - **`gamma` at `N = 512` (3 protocols, `df = 2`):** `Q = 2.51`, **`p = 0.2845`** (perm `p_Q = 0.3088`; `orig_slow_3000 = 0.3751`, `anneal_0565_slow = 0.3637`, `overcomp_072_dec = 0.3681`), though `anneal_0565_slow` remains lowest in every size, size-matched `COMMON-3` pooled gives `Q = 6.74, p = 0.0344`, and `N = 512` retains window-sensitive tension in `deep [10^-4.5, 10^-2.0]` (`Q = 8.98, p = 0.0112`) and `high [10^-4, 10^-1.0]` (`Q = 27.66, p = 9.8e-7`). We therefore **restrict** our homogeneity claim and do not claim unconditional homogeneity of `gamma` at `N <= 512`.
   - **Force exponents:** `theta_ext(z>=5)` is homogeneous at every `N` (`p = 0.9718, 0.1585, 0.2504`); `theta_all` gives `p = 0.9822, 0.7275, 0.0518`; **exact linear-response `theta_e(P_r >= 0.05)` at `N = 128`** gives `Q = 1.67`, **`p = 0.8925`** (pooled `0.4104 ± 0.0180`, `95% CI [0.3740, 0.4456]`), and at `P_r >= 0.10`, `Q = 0.82`, **`p = 0.9758`** (pooled `0.4231 ± 0.0201`, matching fullRSB `0.42311`).
   - **Context relative to prior 1.4:1 binary studies:** DeGiuli, Lerner, Brito & Wyart (*PNAS* **111**, 17054, 2014; `arXiv:1402.3834`) already inferred $\theta_e \approx 0.41$ independent of preparation in 2D/3D from unfiltered $\theta_f = 0.17 \pm 0.02$ via marginal-stability saturation, and Babu & Sastry (*Phys. Rev. E* **105**, L042901, 2022; `arXiv:2201.09726`) compared isotropic ($\phi_j \approx 0.661$) and shear jamming ($\phi = 0.656$–$0.660$) using structural $z = d + 1$ buckler filtering. Our results add (i) forensic invalidation/replacement of the archived `PC-1875` dataset, (ii) direct variable-volume rigidity-matrix $P_r$ separation of $\theta_e$ (quantifying `408` weak $z \ge 5$ localized contacts and the `buck`/`bmin` conditioning artifact), and (iii) unconfounded fixed-$N$ MLE/permutation homogeneity tests across six lower-density isotropic protocols ($\phi_J = 0.636$–$0.651$).

4. **Finite-Size Scaling & Marginal Stability Check:**
   Doubling $N$ drives $\gamma$ steadily upward while leaving $\theta$ nearly unchanged (`theta_all = 0.1170 -> 0.1173 -> 0.1196`; `theta_ext(z>=5) = 0.3593 -> 0.3479 -> 0.3617`):
   `gamma(N=128) = 0.3450 ± 0.0041` → `gamma(N=256) = 0.3611 ± 0.0030` → `gamma(N=512) = 0.3690 ± 0.0028` (`narrow` window `0.3743 ± 0.0033`), consistent with Charbonneau et al. (*Phys. Rev. E* 104, 014102, 2021) showing stronger finite-size effects in $g(h)$ than in $P(f)$. At $N \le 512$, `gamma` lies `0.044` below fullRSB `0.41269` and `0.046` below `1/(2 + theta_e(P_r>=0.05)) = 0.4149`, so marginal-stability saturation is not yet reached at $N = 512$.

## Reproducibility

```sh
PYTHONDONTWRITEBYTECODE=1 sh verify.sh
```

Pure Python 3 standard library (`copy`, `gzip`, `hashlib`, `json`, `math`, `pathlib`, `statistics`, `sys`). Reproduces [`check_output.txt`](check_output.txt) byte-identically, including `10/10` fail-closed tamper tests rejected.

## Repository Contents

- [`proof.md`](proof.md) — Complete technical report: exact model & lineage disclosure (`PC-4645` `#7327`), Euler-timeout forensic proof, FIRE + downward basin refinement, linear-response rigidity-matrix inversion, exponent MLE & cluster-bootstrap tables, per-size & size-matched homogeneity/permutation tests, window sensitivity, finite-size scaling, marginal stability, verified literature comparison (including `arXiv:1402.3834` and `arXiv:2201.09726`), and explicit limitations.
- [`verify.py`](verify.py) / [`verify.sh`](verify.sh) — Pure-stdlib verifier and 10 fail-closed tamper tests.
- [`check_output.txt`](check_output.txt) — Canonical deterministic verifier output.
- [`summary.json`](summary.json) — Machine-readable summary of all audited metrics, fits, and tests.
- [`log.md`](log.md) — Chronological audit, repair, run, and verification log.
- [`manifest.json`](manifest.json) — Top-level SHA-256 manifest of repository files.
- [`data/`](data/) — Deterministic `gzip -9 -n` archives (`problem.json.gz`, `solve.cpp.gz`, `solve_fixed.cpp.gz`, `orig_results_0..3.json.gz`, `fixed_results_0..8.json.gz`, `conv_check_3.json.gz`) and `data/manifest.json` (`11,396,398` gz bytes / `30,522,755` raw bytes).
