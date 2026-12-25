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

3. **Protocol Stability of Critical Exponents Despite `Delta phi_J = 0.0103` (`Q = 1066.55`):**
   Homogeneity tests across all 6 protocols (`df = 5`) show no statistically significant protocol dependence in:
   - gap exponent `gamma`: `Q = 8.31`, **`p = 0.1401`**, wmean `0.3609 ± 0.0018` (pooled all-960 `0.3613 ± 0.0019`, `chi2/dof = 2.15`, `KS = 0.0025`).
   - unfiltered weak-force exponent `theta_all`: `Q = 8.12`, **`p = 0.1495`**, wmean `0.1185 ± 0.0058`.
   - structural extended exponent `theta_ext(z>=5)`: `Q = 5.45`, **`p = 0.3633`**, wmean `0.3561 ± 0.0074`.
   - **exact linear-response extended exponent `theta_e(P_r >= 0.05)`**: `Q = 1.64`, **`p = 0.8962`**, pooled **`0.4104 ± 0.0180`** (`95% CI [0.3740, 0.4456]`); at `P_r >= 0.10`, `Q = 0.83`, **`p = 0.9750`**, pooled **`0.4231 ± 0.0201`** (matching exact infinite-$d$ fullRSB `0.42311`!).

4. **Finite-Size Scaling & Marginal Stability Check:**
   Doubling $N$ drives $\gamma$ steadily upward while leaving $\theta$ nearly unchanged (`theta_all = 0.1170 -> 0.1173 -> 0.1196`; `theta_ext(z>=5) = 0.3593 -> 0.3479 -> 0.3617`):
   `gamma(N=128) = 0.3450 ± 0.0041` → `gamma(N=256) = 0.3611 ± 0.0030` → `gamma(N=512) = 0.3690 ± 0.0028` (`narrow` window `0.3743 ± 0.0033`), consistent with Charbonneau et al. (*Phys. Rev. E* 104, 014102, 2021) showing stronger finite-size effects in $g(h)$ than in $P(f)$. At $N \le 512$, `gamma` lies `0.044` below fullRSB `0.41269` and `0.046` below `1/(2 + theta_e(P_r>=0.05)) = 0.4149`, so marginal-stability saturation is not yet reached at $N = 512$.

## Reproducibility

```sh
PYTHONDONTWRITEBYTECODE=1 sh verify.sh
```

Pure Python 3 standard library (`copy`, `gzip`, `hashlib`, `json`, `math`, `pathlib`, `statistics`, `sys`). Reproduces [`check_output.txt`](check_output.txt) byte-identically, including `9/9` fail-closed tamper tests rejected.

## Repository Contents

- [`proof.md`](proof.md) — Complete technical report: exact model & lineage disclosure (`PC-4645` `#7327`), Euler-timeout forensic proof, FIRE + downward basin refinement, linear-response rigidity-matrix inversion, exponent MLE & cluster-bootstrap tables, window sensitivity, finite-size scaling, marginal stability, verified literature comparison, and explicit limitations.
- [`verify.py`](verify.py) / [`verify.sh`](verify.sh) — Pure-stdlib verifier and 9 fail-closed tamper tests.
- [`check_output.txt`](check_output.txt) — Canonical deterministic verifier output.
- [`summary.json`](summary.json) — Machine-readable summary of all audited metrics, fits, and tests.
- [`log.md`](log.md) — Chronological audit, repair, run, and verification log.
- [`manifest.json`](manifest.json) — Top-level SHA-256 manifest of repository files.
- [`data/`](data/) — Deterministic `gzip -9 -n` archives (`problem.json.gz`, `solve.cpp.gz`, `solve_fixed.cpp.gz`, `orig_results_0..3.json.gz`, `fixed_results_0..8.json.gz`, `conv_check_3.json.gz`) and `data/manifest.json` (`11,396,398` gz bytes / `30,522,755` raw bytes).
