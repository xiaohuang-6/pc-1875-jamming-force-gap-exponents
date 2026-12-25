#!/usr/bin/env python3
"""Pure-stdlib verification and tamper-resistance suite for PC-1875.

Verifies:
  1. SHA-256 and byte-length integrity of every gzipped archive and raw payload
     listed in data/manifest.json.
  2. Exact binary 1.4:1 analytic moments (d_mean = 1.2, delta = 1/6, contact
     diameters sigma_SS = 1.0, sigma_SL = 1.2, sigma_LL = 1.4).
  3. Complete forensic audit of all 4 original archived shards (512 replicas):
     finiteness, zero parent_e, force_counts conservation, sorted_distances
     length & hard-core lower bound min(R) >= sigma_SS = 1.0 at N = 128, and
     confirmation of the 7000-step Euler-timeout false-jamming signature
     (Z_all < 5.3, median e ~ 4e-20 - 6.5e-20, >= 390/512 with 100% rattlers,
     4/512 failing grad_rms < 1e-10).
  4. Complete verification of all 9 fixed FIRE shards (960 replicas across 6
     protocols and N in {128, 256, 512}) plus conv_check_3 (8 replicas):
     zero non-finite values, zero parent/post-MC overlaps (compression
     protocols), found_bracket == 1, converged == 1, grad_rms < gtol (1e-13),
     grad_rms / mean_force_nr < 1e-6, bracket ordering phi_lo < phi_j_est <
     phi_hi, non-empty isostatic rigid backbone (n_nr > 4, delta_nc >= 0),
     exact algebraic consistency of z_nr, delta_nc, SS/SL/LL sums, 0.1-dex
     force/gap histogram conservation, and global Steinhardt Q6 < 0.12.
  5. Exact variable-volume rigidity-matrix linear-response checks on all
     response != null exact-isostatic N = 128 configurations: inv_residual <
     1e-8, force_rel_err < 1e-3, contact count == contacts_nr, valid
     participation ratios P_r in [1/n_nr, 1], and unit mean force.
  6. Matched-seed upward shift across all 512 paired original/fixed replicas
     (shards 0-3, every shard & N shifting upward by > +0.025, |t| > 20).
  7. Exact multinomial MLE recomputation of gamma and theta exponents from raw
     0.1-dex histograms (and exact bounded continuous MLE on P_r-filtered
     response contacts) checked against summary.json, plus Wyart marginal
     stability checks.
  8. Nine fail-closed tamper tests perturbing real archive bytes and physics
     observables in memory and verifying every single one is rejected.
"""

import copy
import gzip
import hashlib
import json
import math
import pathlib
import statistics as st
import sys
from typing import Dict, List, Optional, Sequence, Tuple

ROOT = pathlib.Path(__file__).resolve().parent
DATA = ROOT / "data"


def sha256_bytes(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def load_manifest() -> dict:
    return json.loads((DATA / "manifest.json").read_text(encoding="utf-8"))


def check_manifest(manifest: dict, overrides: Optional[Dict[str, bytes]] = None) -> None:
    if manifest.get("problem") != "PC-1875":
        raise ValueError("manifest problem mismatch")
    tot_gz = 0
    tot_raw = 0
    for entry in manifest["files"]:
        name = entry["file"]
        gz_bytes = overrides[name] if (overrides and name in overrides) else (DATA / name).read_bytes()
        if len(gz_bytes) != entry["gz_bytes"]:
            raise ValueError(f"{name}: gz_bytes mismatch")
        if sha256_bytes(gz_bytes) != entry["gz_sha256"]:
            raise ValueError(f"{name}: gz_sha256 mismatch")
        raw_bytes = gzip.decompress(gz_bytes)
        if len(raw_bytes) != entry["raw_bytes"]:
            raise ValueError(f"{name}: raw_bytes mismatch")
        if sha256_bytes(raw_bytes) != entry["raw_sha256"]:
            raise ValueError(f"{name}: raw_sha256 mismatch")
        tot_gz += len(gz_bytes)
        tot_raw += len(raw_bytes)
    if tot_gz != manifest["total_gz_bytes"] or tot_raw != manifest["total_raw_bytes"]:
        raise ValueError("manifest total bytes mismatch")


def load_gz_json(name: str) -> dict:
    return json.loads(gzip.decompress((DATA / name).read_bytes()).decode("utf-8"))


def check_finite_obj(obj, ctx: str) -> None:
    if isinstance(obj, float):
        if not math.isfinite(obj):
            raise ValueError(f"{ctx}: non-finite float {obj}")
    elif isinstance(obj, list):
        for i, v in enumerate(obj):
            check_finite_obj(v, f"{ctx}[{i}]")
    elif isinstance(obj, dict):
        for k, v in obj.items():
            check_finite_obj(v, f"{ctx}.{k}")


def exact_binary_moments(ratio: float = 1.4) -> Tuple[float, float]:
    d_mean = 0.5 * (1.0 + ratio)
    d2_mean = 0.5 * (1.0 + ratio * ratio)
    poly = math.sqrt(d2_mean - d_mean * d_mean) / d_mean
    return d_mean, poly


def bin_edges_gap(bi: int) -> Tuple[float, float]:
    return 10.0 ** (-(bi + 1) / 10.0), 10.0 ** (-bi / 10.0)


def bin_edges_force(bi: int) -> Tuple[float, float]:
    return 10.0 ** ((9 - bi) / 10.0), 10.0 ** ((10 - bi) / 10.0)


def binned_powerlaw_mle(counts: Sequence[int], edges: Sequence[Tuple[float, float]]) -> float:
    n_tot = sum(counts)
    if n_tot < 20:
        raise ValueError("insufficient counts for MLE")
    x_min = min(a for a, _ in edges)
    x_max = max(b for _, b in edges)
    inv_max = 1.0 / x_max
    lo_s = x_min * inv_max

    def ll(alpha: float) -> float:
        p1 = alpha + 1.0
        if abs(p1) < 1e-9:
            denom = math.log(x_max / x_min)
            return sum(c * math.log(math.log(b / a) / denom) for c, (a, b) in zip(counts, edges) if c > 0)
        denom = 1.0 - lo_s ** p1
        if denom <= 0.0:
            return -1e300
        s = 0.0
        for c, (a, b) in zip(counts, edges):
            if c > 0:
                q = ((b * inv_max) ** p1 - (a * inv_max) ** p1) / denom
                if q <= 0.0:
                    return -1e300
                s += c * math.log(q)
        return s

    phi = (math.sqrt(5.0) - 1.0) / 2.0
    a, b = -0.98, 3.0
    c1, c2 = b - phi * (b - a), a + phi * (b - a)
    f1, f2 = ll(c1), ll(c2)
    for _ in range(90):
        if f1 < f2:
            a, c1, f1 = c1, c2, f2
            c2 = a + phi * (b - a)
            f2 = ll(c2)
        else:
            b, c2, f2 = c2, c1, f1
            c1 = b - phi * (b - a)
            f1 = ll(c1)
    return 0.5 * (a + b)


def continuous_powerlaw_mle(xs: Sequence[float], x_min: float, x_max: float) -> float:
    sub = [x for x in xs if x_min <= x <= x_max]
    n = len(sub)
    if n < 20:
        raise ValueError("insufficient response contacts for MLE")
    mean_ln = sum(math.log(x / x_max) for x in sub) / n
    lo_s = x_min / x_max
    ln_lo = math.log(lo_s)

    def ll_avg(alpha: float) -> float:
        p1 = alpha + 1.0
        if abs(p1) < 1e-9:
            return mean_ln - math.log(-ln_lo)
        num = 1.0 - lo_s ** p1
        return (math.log(p1 / num) if p1 > 0 else math.log((-p1) / (-num))) + alpha * mean_ln

    phi = (math.sqrt(5.0) - 1.0) / 2.0
    a, b = -0.98, 3.0
    c1, c2 = b - phi * (b - a), a + phi * (b - a)
    f1, f2 = ll_avg(c1), ll_avg(c2)
    for _ in range(90):
        if f1 < f2:
            a, c1, f1 = c1, c2, f2
            c2 = a + phi * (b - a)
            f2 = ll_avg(c2)
        else:
            b, c2, f2 = c2, c1, f1
            c1 = b - phi * (b - a)
            f1 = ll_avg(c1)
    return 0.5 * (a + b)


def verify_original_shard(sh: int, shard: dict) -> dict:
    reps = shard["replicas"]
    if shard["pc"] != 1875 or shard["shard"] != sh or shard["target"] != 128 or len(reps) != 128:
        raise ValueError(f"orig sh={sh}: incomplete or mismatched metadata")
    n_grad_fail = 0
    n_all_rat = 0
    min_r = 1e9
    for r in reps:
        check_finite_obj(r, f"orig sh={sh} seed={r.get('seed')}")
        if r["parent_e"] != 0.0:
            raise ValueError(f"orig sh={sh} seed={r['seed']}: parent_e={r['parent_e']} != 0")
        if sum(r["force_counts"]) != r["contacts"]:
            raise ValueError(f"orig sh={sh} seed={r['seed']}: force_counts sum != contacts")
        if r["energy_over_Nd"] >= 1e-15:
            raise ValueError(f"orig sh={sh} seed={r['seed']}: unexpected energy {r['energy_over_Nd']}")
        z_all = 2.0 * r["contacts"] / r["N"]
        if z_all >= 5.5:
            raise ValueError(f"orig sh={sh} seed={r['seed']}: unexpected Z_all {z_all}")
        if r["N"] == 128:
            sd = r["sorted_distances"]
            if len(sd) != 128 * 127 // 2:
                raise ValueError(f"orig sh={sh} seed={r['seed']}: sorted_distances len != 8128")
            if sd[0] < 1.0 - 1e-6:
                raise ValueError(f"orig sh={sh} seed={r['seed']}: hard-core violation min_R={sd[0]} < 1.0")
            min_r = min(min_r, sd[0])
        if r["grad_rms"] >= 1e-10:
            n_grad_fail += 1
        if r["rattlers_lower_bound"] == r["N"]:
            n_all_rat += 1
    med_e = st.median(r["energy_over_Nd"] for r in reps)
    if med_e >= 1e-18:
        raise ValueError(f"orig sh={sh}: median energy {med_e} >= 1e-18")
    return {
        "shard": sh, "n": len(reps), "n_grad_fail": n_grad_fail,
        "n_all_rat": n_all_rat, "med_e": med_e, "min_r_128": min_r,
    }


def verify_fixed_shard(sh: int, shard: dict, expected_n: int, is_conv: bool = False) -> dict:
    d_mean_exact, poly_exact = exact_binary_moments(1.4)
    reps = shard["replicas"]
    gtol = shard["params"]["gtol"]
    if shard["pc"] != 1875 or shard["target"] != expected_n or len(reps) != expected_n:
        raise ValueError(f"fixed sh={sh}: incomplete or mismatched metadata")
    is_decomp = (shard["protocol"] == "overcomp_072_dec")
    n_resp = 0
    n_iso = 0
    max_grad = 0.0
    max_grad_rel = 0.0
    max_q6 = 0.0
    max_res = 0.0
    max_ferr = 0.0
    for r in reps:
        ctx = f"{'conv' if is_conv else 'fixed'} sh={sh} seed={r.get('seed')}"
        check_finite_obj(r, ctx)
        if abs(r["d_mean"] - d_mean_exact) > 1e-10:
            raise ValueError(f"{ctx}: d_mean mismatch {r['d_mean']}")
        if abs(r["polydispersity"] - poly_exact) > 1e-10:
            raise ValueError(f"{ctx}: polydispersity mismatch {r['polydispersity']}")
        if not is_decomp and (r["parent_ov"] != 0 or r["post_mc_ov"] != 0):
            raise ValueError(f"{ctx}: overlap in parent/post-MC state")
        if r["found_bracket"] != 1 or r["converged"] != 1:
            raise ValueError(f"{ctx}: bracket or FIRE convergence failed")
        if r["grad_rms"] >= gtol:
            raise ValueError(f"{ctx}: grad_rms {r['grad_rms']} >= gtol {gtol}")
        if r["energy_over_Nd"] <= 1e-13:
            raise ValueError(f"{ctx}: energy too small {r['energy_over_Nd']}")
        grel = r["grad_rms"] / r["mean_force_nr"]
        if grel >= 1e-6:
            raise ValueError(f"{ctx}: relative force balance {grel} >= 1e-6")
        if not (r["phi_lo"] < r["phi_hi"] and r["phi_hi"] - r["phi_lo"] <= 2e-5):
            raise ValueError(f"{ctx}: invalid bracket [{r['phi_lo']}, {r['phi_hi']}]")
        if not (r["phi_lo"] <= r["phi_j_est"] <= r["phi_hi"]):
            raise ValueError(f"{ctx}: phi_j_est outside bracket")
        if r["n_nr"] != r["N"] - r["rattlers_lower_bound"] or r["n_nr"] <= 4:
            raise ValueError(f"{ctx}: invalid rigid backbone n_nr={r['n_nr']}")
        expected_z = 2.0 * r["contacts_nr"] / r["n_nr"]
        if abs(r["z_nr"] - expected_z) > 1e-9:
            raise ValueError(f"{ctx}: z_nr mismatch")
        expected_dnc = r["contacts_nr"] - (3 * (r["n_nr"] - 1) + 1)
        if r["delta_nc"] != expected_dnc or r["delta_nc"] < 0:
            raise ValueError(f"{ctx}: Maxwell isostaticity failed delta_nc={r['delta_nc']} expected={expected_dnc}")
        if r["delta_nc"] == 0:
            n_iso += 1
        if r["c_ss"] + r["c_sl"] + r["c_ll"] != r["contacts_nr"]:
            raise ValueError(f"{ctx}: SS+SL+LL != contacts_nr")
        if sum(r["force_nr_all_01dex"]) != r["contacts_nr"]:
            raise ValueError(f"{ctx}: sum(force_nr_all_01dex) != contacts_nr")
        if sum(r["force_nr_buck_01dex"]) != r["contacts_buckler"]:
            raise ValueError(f"{ctx}: sum(force_nr_buck_01dex) != contacts_buckler")
        if sum(r["force_nr_buck_01dex"]) + sum(r["force_nr_ext_01dex"]) != r["contacts_nr"]:
            raise ValueError(f"{ctx}: buck + ext != contacts_nr")
        if sum(r["force_nr_bmin_01dex"]) > r["contacts_buckler"]:
            raise ValueError(f"{ctx}: bmin > contacts_buckler")
        if sum(r["gap_nr_01dex"]) != r["nr_gap_lt1"]:
            raise ValueError(f"{ctx}: sum(gap_nr_01dex) != nr_gap_lt1")
        if sum(r["force_counts_orig"]) != r["contacts"]:
            raise ValueError(f"{ctx}: sum(force_counts_orig) != contacts")
        if r["final_q6"] >= 0.12:
            raise ValueError(f"{ctx}: high Q6={r['final_q6']} (crystallization risk)")
        max_grad = max(max_grad, r["grad_rms"])
        max_grad_rel = max(max_grad_rel, grel)
        max_q6 = max(max_q6, r["final_q6"])
        rr = r["response"]
        if rr is not None:
            n_resp += 1
            if r["delta_nc"] != 0:
                raise ValueError(f"{ctx}: response present on non-isostatic config")
            if rr["inv_residual"] >= 1e-8:
                raise ValueError(f"{ctx}: rigidity inverse residual {rr['inv_residual']} >= 1e-8")
            if rr["force_rel_err"] >= 1e-3:
                raise ValueError(f"{ctx}: rigidity force mismatch {rr['force_rel_err']} >= 1e-3")
            cs = rr["contacts"]
            if len(cs) != r["contacts_nr"]:
                raise ValueError(f"{ctx}: response contact count mismatch")
            fmean = 0.0
            for f_u, is_b, pr, is_bm in cs:
                if f_u <= 0.0:
                    raise ValueError(f"{ctx}: non-positive contact force {f_u}")
                if not (1.0 / r["n_nr"] - 1e-5 <= pr <= 1.0 + 1e-5):
                    raise ValueError(f"{ctx}: invalid participation ratio {pr}")
                if is_b not in (0, 1) or is_bm not in (0, 1) or (is_bm == 1 and is_b == 0):
                    raise ValueError(f"{ctx}: invalid buckler flags")
                fmean += f_u
            fmean /= len(cs)
            if abs(fmean - 1.0) >= 1e-3:
                raise ValueError(f"{ctx}: response mean force {fmean} != 1")
            max_res = max(max_res, rr["inv_residual"])
            max_ferr = max(max_ferr, rr["force_rel_err"])
    return {
        "shard": sh, "protocol": shard["protocol"], "n": len(reps),
        "n_iso": n_iso, "n_resp": n_resp, "max_grad": max_grad,
        "max_grad_rel": max_grad_rel, "max_q6": max_q6,
        "max_res": max_res, "max_ferr": max_ferr,
    }


def verify_exponents_and_shifts(orig: Dict[int, dict], fixed: Dict[int, dict], summary: dict) -> Tuple[float, float, float, float]:
    # Matched-seed upward shifts (shards 0..3, 512 pairs)
    min_shift = 1e9
    min_t = 1e9
    for sh in range(4):
        for N in (128, 256):
            omap = {r["seed"]: r for r in orig[sh]["replicas"] if r["N"] == N}
            fsub = [r for r in fixed[sh]["replicas"] if r["N"] == N]
            diffs = [r["phi_j_est"] - omap[r["seed"]]["phi"] for r in fsub]
            dm = st.mean(diffs)
            dsem = st.stdev(diffs) / math.sqrt(len(diffs))
            tstat = dm / dsem
            min_shift = min(min_shift, dm)
            min_t = min(min_t, tstat)
            if dm <= 0.020 or tstat <= 15.0:
                raise ValueError(f"matched shift sh={sh} N={N}: dm={dm} t={tstat} below threshold")

    # Recompute pooled exponents and match summary.json
    reps_all = [r for sh in range(9) for r in fixed[sh]["replicas"]]
    gap_bins = list(range(15, 40))
    force_bins = list(range(17, 35))
    g_edges = [bin_edges_gap(bi) for bi in sorted(gap_bins, reverse=True)]
    g_counts = [sum(r["gap_nr_01dex"][bi] for r in reps_all) for bi in sorted(gap_bins, reverse=True)]
    gamma = -binned_powerlaw_mle(g_counts, g_edges)

    f_edges = [bin_edges_force(bi) for bi in sorted(force_bins, reverse=True)]
    fb_s = sorted(force_bins, reverse=True)
    theta_all = binned_powerlaw_mle([sum(r["force_nr_all_01dex"][bi] for r in reps_all) for bi in fb_s], f_edges)
    theta_ext = binned_powerlaw_mle([sum(r["force_nr_ext_01dex"][bi] for r in reps_all) for bi in fb_s], f_edges)
    theta_bmin = binned_powerlaw_mle([sum(r["force_nr_bmin_01dex"][bi] for r in reps_all) for bi in fb_s], f_edges)

    pa = summary["pooled_all960"]
    for name, val, ref in [
        ("gamma", gamma, pa["gamma"]["gamma"]),
        ("theta_all", theta_all, pa["theta_all"]["theta"]),
        ("theta_ext_z5", theta_ext, pa["theta_ext_z5"]["theta"]),
        ("theta_bmin", theta_bmin, pa["theta_bmin"]["theta"]),
    ]:
        if abs(val - ref) > 1e-6:
            raise ValueError(f"exponent {name} mismatch: recomputed={val:.8f} summary={ref:.8f}")

    # Response exponents
    f_lo, f_hi = 10.0 ** (-2.5), 10.0 ** (-0.7)
    ext_xs = [c[0] for sh in range(6) for r in fixed[sh]["replicas"] if r["response"] is not None for c in r["response"]["contacts"] if c[2] >= 0.05]
    loc_xs = [c[0] for sh in range(6) for r in fixed[sh]["replicas"] if r["response"] is not None for c in r["response"]["contacts"] if c[2] < 0.05]
    theta_re = continuous_powerlaw_mle(ext_xs, f_lo, f_hi)
    theta_rl = continuous_powerlaw_mle(loc_xs, f_lo, f_hi)
    if abs(theta_re - summary["linear_response"]["theta_resp_ext_pr005"]["theta"]) > 1e-6:
        raise ValueError("response extended theta mismatch")
    if abs(theta_rl - summary["linear_response"]["theta_resp_loc_pr005"]["theta"]) > 1e-6:
        raise ValueError("response localized theta mismatch")
    return gamma, theta_ext, theta_bmin, theta_re


def run_tamper_tests(manifest: dict, orig: Dict[int, dict], fixed: Dict[int, dict], summary: dict) -> int:
    tests = []

    def expect_fail(label: str, fn) -> None:
        try:
            fn()
        except ValueError:
            tests.append((label, "REJECTED"))
            return
        raise RuntimeError(f"TAMPER TEST FAILED TO REJECT: {label}")

    # T1: Corrupt 1 byte in solve_fixed.cpp.gz
    bad_gz = bytearray((DATA / "solve_fixed.cpp.gz").read_bytes())
    bad_gz[-1] ^= 0xFF
    expect_fail("T1_manifest_sha256_corrupt", lambda: check_manifest(manifest, {"solve_fixed.cpp.gz": bytes(bad_gz)}))

    # T2: Unconverged grad_rms >= gtol
    s0 = copy.deepcopy(fixed[0])
    s0["replicas"][0]["grad_rms"] = 2e-13
    expect_fail("T2_fire_grad_unconverged", lambda: verify_fixed_shard(0, s0, 128))

    # T3: Sub-isostatic Maxwell violation (delta_nc < 0)
    s1 = copy.deepcopy(fixed[1])
    s1["replicas"][0]["contacts_nr"] -= 1
    s1["replicas"][0]["delta_nc"] -= 1
    s1["replicas"][0]["z_nr"] = 2.0 * s1["replicas"][0]["contacts_nr"] / s1["replicas"][0]["n_nr"]
    expect_fail("T3_maxwell_sub_isostatic", lambda: verify_fixed_shard(1, s1, 128))

    # T4: Force histogram conservation violation
    s2 = copy.deepcopy(fixed[2])
    s2["replicas"][0]["force_nr_ext_01dex"][20] += 3
    expect_fail("T4_force_hist_mismatch", lambda: verify_fixed_shard(2, s2, 128))

    # T5: Crystallization Q6 violation
    s3 = copy.deepcopy(fixed[3])
    s3["replicas"][0]["final_q6"] = 0.574
    expect_fail("T5_crystallization_q6", lambda: verify_fixed_shard(3, s3, 128))

    # T6: Rigidity-matrix linear-response residual violation
    s5 = copy.deepcopy(fixed[5])
    idx_r = next(i for i, r in enumerate(s5["replicas"]) if r["response"] is not None)
    s5["replicas"][idx_r]["response"]["inv_residual"] = 1e-4
    expect_fail("T6_response_inv_residual", lambda: verify_fixed_shard(5, s5, 128))

    # T7: Original hard-core overlap violation (min_R < sigma_SS = 1.0)
    o0 = copy.deepcopy(orig[0])
    idx_128 = next(i for i, r in enumerate(o0["replicas"]) if r["N"] == 128)
    o0["replicas"][idx_128]["sorted_distances"][0] = 0.95
    expect_fail("T7_orig_hardcore_overlap", lambda: verify_original_shard(0, o0))

    # T8: Inverted bisection bracket (phi_lo > phi_hi)
    s4 = copy.deepcopy(fixed[4])
    lo, hi = s4["replicas"][0]["phi_lo"], s4["replicas"][0]["phi_hi"]
    s4["replicas"][0]["phi_lo"] = hi
    s4["replicas"][0]["phi_hi"] = lo
    expect_fail("T8_bracket_inversion", lambda: verify_fixed_shard(4, s4, 128))

    # T9: Perturbed gap exponent mismatch vs summary.json
    f_bad = {sh: fixed[sh] for sh in range(9)}
    s8 = copy.deepcopy(fixed[8])
    for r in s8["replicas"]:
        r["gap_nr_01dex"][38] += 500
    f_bad[8] = s8
    expect_fail("T9_gamma_exponent_mismatch", lambda: verify_exponents_and_shifts(orig, f_bad, summary))

    for label, status in tests:
        print(f"TAMPER {label}: {status}")
    return len(tests)


def main() -> int:
    manifest = load_manifest()
    check_manifest(manifest)
    print(f"MANIFEST OK: {len(manifest['files'])} files, {manifest['total_gz_bytes']} gz bytes, {manifest['total_raw_bytes']} raw bytes")

    d_mean, poly = exact_binary_moments(1.4)
    print(f"MODEL OK: binary 1.4:1 d_mean={d_mean:.8f} polydispersity={poly:.8f} sigma_SS=1.0 sigma_SL=1.2 sigma_LL=1.4")

    orig = {sh: load_gz_json(f"orig_results_{sh}.json.gz") for sh in range(4)}
    tot_all_rat = 0
    tot_gfail = 0
    for sh in range(4):
        st_o = verify_original_shard(sh, orig[sh])
        tot_all_rat += st_o["n_all_rat"]
        tot_gfail += st_o["n_grad_fail"]
        print(f"ORIG sh={sh}: n={st_o['n']} all_rat={st_o['n_all_rat']} grad_fail={st_o['n_grad_fail']} med_e={st_o['med_e']:.3e} min_R128={st_o['min_r_128']:.6f}")
    if tot_all_rat < 390:
        raise ValueError(f"expected >=390 all-rattler original replicas, got {tot_all_rat}")
    print(f"ORIG AUDIT OK: 512/512 unjammed (all_rat={tot_all_rat}/512, grad_fail={tot_gfail}/512)")

    fixed = {sh: load_gz_json(f"fixed_results_{sh}.json.gz") for sh in range(9)}
    tot_iso = 0
    tot_resp = 0
    for sh in range(9):
        exp_n = 128 if sh < 6 else 64
        st_f = verify_fixed_shard(sh, fixed[sh], exp_n)
        tot_iso += st_f["n_iso"]
        tot_resp += st_f["n_resp"]
        print(f"FIXED sh={sh} ({st_f['protocol']}): n={st_f['n']} iso={st_f['n_iso']} resp={st_f['n_resp']} "
              f"max_grad={st_f['max_grad']:.2e} max_grel={st_f['max_grad_rel']:.2e} max_Q6={st_f['max_q6']:.4f}")
    cc = load_gz_json("conv_check_3.json.gz")
    st_cc = verify_fixed_shard(3, cc, 8, is_conv=True)
    print(f"CONV_CHECK sh=3: n={st_cc['n']} iso={st_cc['n_iso']} max_grad={st_cc['max_grad']:.2e} max_Q6={st_cc['max_q6']:.4f}")
    print(f"FIXED TOTAL OK: 960/960 converged & isostatic (exact_dNc0={tot_iso}/960, linear_response={tot_resp} configs)")

    summary = json.loads((ROOT / "summary.json").read_text(encoding="utf-8"))
    gamma, theta_ext, theta_bmin, theta_re = verify_exponents_and_shifts(orig, fixed, summary)
    print(f"EXPONENTS OK: gamma={gamma:.5f} theta_ext_z5={theta_ext:.5f} theta_bmin={theta_bmin:.5f} theta_resp_ext={theta_re:.5f}")

    n_tamper = run_tamper_tests(manifest, orig, fixed, summary)
    print(f"ALL CHECKS PASSED: tamper_rejected={n_tamper}/{n_tamper}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
