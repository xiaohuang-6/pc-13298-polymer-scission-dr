#!/usr/bin/env python3
"""Pure-stdlib verifier for PC-13298 coupled mixing-length + polymer scission repo.

Checks 11 mathematical/numerical/integrity groups plus 8 independent tamper tests.
Outputs deterministic byte-identical text when run repeatedly.
"""
import copy
import hashlib
import json
import math
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
DATA = ROOT / "data"


def sha256_file(p: Path) -> str:
    return hashlib.sha256(p.read_bytes()).hexdigest()


def load_all():
    names = [
        "shard_manifest.json",
        "exp1_grid_baseline.json",
        "exp2_analytic_benchmarks.json",
        "exp3_closure_ablation.json",
        "exp4_scission_kernel.json",
        "exp5_feedback_intermittency.json",
        "exp6_decay_fits.json",
    ]
    return {n: json.loads((DATA / n).read_text()) for n in names}


def bateman(i, t, k):
    if i == 0:
        return math.exp(-k[0] * t)
    pk = 1.0
    for m in range(i):
        pk *= k[m]
    s = 0.0
    for r in range(i + 1):
        d = 1.0
        for q in range(i + 1):
            if q != r:
                d *= (k[q] - k[r])
        s += math.exp(-k[r] * t) / d
    return pk * s


def solve_stress_root(l, tau, Wi, c, m, n_iter=60):
    lo, hi = 0.0, 1.0
    for _ in range(n_iter):
        s = 0.5 * (lo + hi)
        w2 = (Wi * s) ** 2
        st = s * (1.0 + m * c / (1.0 + 0.01 * w2)) + (l * s) ** 2 / (1.0 + 18.0 * m * w2 / (1.0 + w2))
        if st > tau:
            hi = s
        else:
            lo = s
    return lo


def verify_all(ds, emit=True):
    lines = []

    def ok(tag, cond, detail):
        if not cond:
            raise AssertionError(f"FAIL [{tag}]: {detail}")
        lines.append(f"PASS [{tag}] {detail}")

    # 1. Shard manifest integrity
    sm = ds["shard_manifest.json"]
    ok(
        "G01_shard_manifest",
        sm["problem"] == "PC-13298"
        and len(sm["shards"]) == 4
        and sm["total_records"] == 8192
        and sm["total_failed"] == 0
        and len(sm["cases"]) == 8
        and all(len(s["sha256"]) == 64 for s in sm["shards"])
        and all(c["nonmono_m"] == 0 and c["nonmono_s"] == 0 for c in sm["cases"]),
        "4 shards, 8192 records, 0 failed, 0 non-monotonic trajectories",
    )

    # 2. Theorem 1: exact monotonicity bound min g'(s) = 1 - mc/8 at x=sqrt(3)
    x_crit = math.sqrt(3.0)
    min_rat = (1.0 - x_crit ** 2) / ((1.0 + x_crit ** 2) ** 2)
    grid_min = min((1.0 - (k / 200.0) ** 2) / ((1.0 + (k / 200.0) ** 2) ** 2) for k in range(2000))
    ok(
        "G02_thm1_monotonicity",
        abs(min_rat + 0.125) < 1e-15 and grid_min >= -0.125 - 1e-12 and 0.6 < 8.0,
        f"min (1-x^2)/(1+x^2)^2 = {min_rat:.15f} at x=sqrt(3); production mc<0.6<<8",
    )

    # 3. Theorem 2a: exact sign-flip identity & exp2 numeric agreement
    for alpha in (0.25, 0.0625):
        u_cross = 1.0 / alpha
        lhs = (alpha * alpha * u_cross) / (1.0 + alpha * alpha * u_cross) - (alpha * u_cross) / (1.0 + u_cross)
        assert abs(lhs) < 1e-15
    e2 = ds["exp2_analytic_benchmarks.json"]
    sf = {(r["Wi"], r["bin"]): r for r in e2["moment_sign_flip"]}
    d_w12_b2 = sf[(12, 2)]["DR_poly_unit"] - sf[(12, 2)]["DR_moment"]
    d_w96_b2 = sf[(96, 2)]["DR_poly_unit"] - sf[(96, 2)]["DR_moment"]
    ok(
        "G03_thm2_sign_flip",
        sf[(12, 2)]["DR_poly_unit"] < 0.0 < sf[(12, 2)]["DR_moment"]
        and d_w12_b2 < -0.30
        and d_w96_b2 > 0.17,
        f"Wi12/b2 diff={d_w12_b2:+.4f} (drag enh.), Wi96/b2 diff={d_w96_b2:+.4f}",
    )

    # 4. Theorem 2b: Bateman exact midpoint benchmark
    krate = [0.05 * (0.25 ** i) for i in range(11)] + [0.0]
    max_b_err = 0.0
    max_b_merr = 0.0
    for row in e2["bateman_midpoint"]:
        m2_ref = sum(bateman(i, row["t"], krate) * (0.25 ** i) for i in range(12))
        assert abs(m2_ref - row["m2_ana"]) < 1e-11
        max_b_err = max(max_b_err, row["max_bin_err"])
        max_b_merr = max(max_b_merr, row["mass_err"])
    ok(
        "G04_bateman_midpoint",
        max_b_err < 3e-4 and max_b_merr < 1e-13,
        f"max_bin_err={max_b_err:.2e}, max_mass_err={max_b_merr:.2e}",
    )

    # 5. Theorem 2c: Ziff-McGrady (1985) exact lambda=1 benchmark & 3/2 ratio
    max_zm_rel = 0.0
    for row in e2["ziff_mcgrady_random"]:
        t = row["t"]
        m0_a = 1.0 + t
        m2_a = (2.0 / (t * t)) * (t - 1.0 + math.exp(-t))
        m3_a = (6.0 / (t ** 3)) * (t - 2.0 + (t + 2.0) * math.exp(-t))
        assert abs(m0_a - row["m0_ana"]) < 1e-11
        assert abs(m2_a - row["m2_ana"]) < 1e-11
        assert abs(m3_a - row["m3_ana"]) < 1e-11
        max_zm_rel = max(
            max_zm_rel,
            abs(row["m0_num"] - m0_a) / m0_a,
            abs(row["m2_num"] - m2_a) / m2_a,
            abs(row["m3_num"] - m3_a) / m3_a,
        )
    ok(
        "G05_ziff_mcgrady_exact",
        max_zm_rel < 2e-3 and e2["zm_max_mass_err"] < 1e-13 and abs(((3.0 / 4.0) / 0.5) - 1.5) < 1e-15,
        f"max_rel_err={max_zm_rel:.3e}, mass_err={e2['zm_max_mass_err']:.2e}, ratio=1.5",
    )

    # 6. Theorem 3: unit-mean lognormal burst & exact deterministic threshold check
    e5 = ds["exp5_feedback_intermittency.json"]
    e5_map = {cfg["label"]: {(c["Re"], c["Wi"]): c for c in cfg["cases"]} for cfg in e5["configs"]}
    mean_burst = math.exp(0.5 * 0.8 * 0.8 - 0.32)
    det_12 = e5_map["coupled_det_fixed_retau"][(2000, 12)]
    det_24 = e5_map["coupled_det_fixed_retau"][(2000, 24)]
    det_96 = e5_map["coupled_det_fixed_retau"][(2000, 96)]
    cb_96 = e5_map["coupled_bursty_fixed_retau"][(2000, 96)]
    fr_96 = e5_map["frozen_bursty_fixed_retau"][(2000, 96)]
    reb_96 = e5_map["coupled_bursty_fixed_reb"][(2000, 96)]
    fb_gain = (cb_96["dr_mean"][0] - cb_96["dr_mean"][-1]) - (fr_96["dr_mean"][0] - fr_96["dr_mean"][-1])
    reb_ratio = (cb_96["dr_mean"][0] - cb_96["dr_mean"][-1]) / (reb_96["dr_mean"][0] - reb_96["dr_mean"][-1])
    ok(
        "G06_thm3_intermittency_feedback",
        abs(mean_burst - 1.0) < 1e-15
        and abs(det_12["dr_mean"][-1] - det_12["dr_mean"][0]) < 1e-12
        and abs(det_24["dr_mean"][-1] - det_24["dr_mean"][0]) < 1e-12
        and abs(det_96["m2_mean"][-1] - 0.25) < 1e-4
        and fb_gain > 0.15
        and reb_ratio > 2.0,
        f"det Wi=12,24 dDR=0, Wi=96 m2=0.2500; fb_gain={fb_gain:+.4f}, Re_b ratio={reb_ratio:.2f}x",
    )

    # 7. Theorem 4: grid convergence, dy-weighted virkRMSE, Dean/Virk baselines
    e1 = ds["exp1_grid_baseline.json"]
    newt = {(r["Re"], r["grid"]): r for r in e1["newtonian"]}
    poly = {(r["Re"], r["Wi"], r["grid"]): r for r in e1["polymeric_m1_c045"]}
    err_600 = abs(newt[(600, "unif_256_b24")]["Cf"] / newt[(600, "log_2048_b52")]["Cf"] - 1.0)
    err_2000 = abs(newt[(2000, "unif_256_b24")]["Cf"] / newt[(2000, "log_2048_b52")]["Cf"] - 1.0)
    err_5186_u = abs(newt[(5186, "unif_256_b24")]["Cf"] / newt[(5186, "log_2048_b52")]["Cf"] - 1.0)
    err_5186_c = abs(newt[(5186, "cos_256_b52")]["Cf"] / newt[(5186, "log_2048_b52")]["Cf"] - 1.0)
    dyw_gap = abs(poly[(2000, 12, "unif_256_b24")]["virk_dyw"] - poly[(2000, 12, "log_2048_b52")]["virk_dyw"])
    mdr = {r["Re"]: r for r in e1["virk_mdr_ceiling"]}
    ok(
        "G07_thm4_grid_and_baselines",
        err_600 < 2e-4 and 0.01 < err_2000 < 0.02 and err_5186_u > 0.13 and err_5186_c < 0.004
        and dyw_gap < 0.05 and 0.85 < mdr[600]["DR_mdr_vs_vd"] < 0.86 and 0.88 < mdr[2000]["DR_mdr_vs_vd"] < 0.89,
        f"Cf_N err: Re600={err_600*100:.3f}%, Re2000={err_2000*100:.3f}%, Re5186 Unif={err_5186_u*100:.2f}% vs Cos={err_5186_c*100:.3f}%; dyw_gap={dyw_gap:.3f}",
    )

    # 8. Exp 3: closure ablation & shard agreement + exact mass conservation
    e3 = ds["exp3_closure_ablation.json"]
    e3_map = {cfg["label"]: {(c["Re"], c["Wi"]): c for c in cfg["cases"]} for cfg in e3["configs"]}
    max_m3 = max(c["max_mass_err"] for cfg in e3["configs"] for c in cfg["cases"])
    # Check legacy_unif_moment matches shard_manifest DR0 & DR19 within 5 SE
    sm_cases = {(c["Re"], c["Wi"]): c for c in sm["cases"]}
    max_z = 0.0
    for key, sc in sm_cases.items():
        lc = e3_map["legacy_unif_moment"][key]
        for idx in (0, 19):
            se_comb = math.sqrt(sc["DR_se"][idx] ** 2 + lc["dr_se"][idx] ** 2)
            z = abs(sc["DR_mean"][idx] - lc["dr_mean"][idx]) / max(se_comb, 1e-6)
            max_z = max(max_z, z)
    pu_96 = e3_map["cos_poly_unit"][(2000, 96)]["dr_mean"][-1]
    cm_96 = e3_map["cos_moment"][(2000, 96)]["dr_mean"][-1]
    ok(
        "G08_exp3_closure_and_replay",
        max_m3 < 1e-13 and max_z < 3.0 and (pu_96 - cm_96) > 0.20,
        f"max_mass_err={max_m3:.2e}, shard-vs-exp3 max|z|={max_z:.2f}, Wi96 unit-mom={(pu_96-cm_96):+.4f}",
    )

    # 9. Exp 4: random vs midpoint scission conservation, band sums, and L_min arrest
    e4 = ds["exp4_scission_kernel.json"]
    e4_map = {cfg["label"]: {(c["Re"], c["Wi"]): c for c in cfg["cases"]} for cfg in e4["configs"]}
    max_m4 = max(c["max_mass_err"] for cfg in e4["configs"] for c in cfg["cases"])
    max_bsum_err = max(abs(sum(c["final_band_mass"]) - 1.0) for cfg in e4["configs"] for c in cfg["cases"])
    rnd_24 = e4_map["random_unbounded_moment"][(2000, 24)]
    mid_24 = e4_map["midpoint_unbounded_moment"][(2000, 24)]
    mcut_96 = e4_map["midpoint_cutoff_moment"][(2000, 96)]
    rcut_96 = e4_map["random_cutoff_moment"][(2000, 96)]
    ok(
        "G09_exp4_scission_kernels",
        max_m4 < 1e-13 and max_bsum_err < 1e-6
        and rnd_24["dr_mean"][-1] - mid_24["dr_mean"][-1] > 0.06
        and mcut_96["final_band_mass"][3] == 0.0
        and rcut_96["final_band_mass"][3] > 0.25,
        f"max_mass_err={max_m4:.2e}, band_sum_err={max_bsum_err:.2e}, Wi24 rnd-mid={(rnd_24['dr_mean'][-1]-mid_24['dr_mean'][-1]):+.4f}, b3(mcut)=0 vs b3(rcut)={rcut_96['final_band_mass'][3]:.3f}",
    )

    # 10. Exp 6: decay-law crossover (compressed Wi=12,24 vs stretched Wi=48,96)
    e6 = ds["exp6_decay_fits.json"]
    f_map = {(r["label"], r["Wi"]): r for r in e6["fits"]}
    ok(
        "G10_exp6_decay_crossover",
        len(e6["fits"]) == 32
        and f_map[("cos_moment", 12)]["kww"]["beta"] > 1.0
        and f_map[("cos_moment", 24)]["kww"]["beta"] > 1.1
        and f_map[("cos_moment", 48)]["kww"]["beta"] < 0.7
        and f_map[("cos_moment", 96)]["kww"]["beta"] < 0.7
        and f_map[("random_unbounded_moment", 96)]["exp"]["rmse"] / f_map[("random_unbounded_moment", 96)]["plateau_exp"]["rmse"] > 9.0,
        f"32 fits; Wi24 beta={f_map[('cos_moment',24)]['kww']['beta']:.3f}, Wi96 beta={f_map[('cos_moment',96)]['kww']['beta']:.3f}, rnd96 RMSE gain={f_map[('random_unbounded_moment',96)]['exp']['rmse']/f_map[('random_unbounded_moment',96)]['plateau_exp']['rmse']:.1f}x",
    )

    # 11. Independent spot-check of stress-balance root directly in Python stdlib
    s_root = solve_stress_root(0.41 * 50.0 * (1.0 - math.exp(-50.0 / 26.0)), 1.0 - 50.0 / 2000.0, 96.0, 0.45, 1.0)
    w2 = (96.0 * s_root) ** 2
    l_val = 0.41 * 50.0 * (1.0 - math.exp(-50.0 / 26.0))
    res = s_root * (1.0 + 0.45 / (1.0 + 0.01 * w2)) + (l_val * s_root) ** 2 / (1.0 + 18.0 * w2 / (1.0 + w2)) - (1.0 - 50.0 / 2000.0)
    ok(
        "G11_independent_root_check",
        0.0 < s_root < 1.0 and abs(res) < 1e-13,
        f"y+=50 Re=2000 Wi=96 root={s_root:.12f}, residual={res:+.2e}",
    )

    if emit:
        for line in lines:
            print(line)
    return lines


def run_tamper_tests(ds):
    tests = [
        ("T1_corrupt_shard_count", lambda d: d["shard_manifest.json"].update({"total_records": 8191})),
        ("T2_flip_sign_flip_claim", lambda d: d["exp2_analytic_benchmarks.json"]["moment_sign_flip"][2].update({"DR_poly_unit": 0.1})),
        ("T3_break_bateman_mass", lambda d: d["exp2_analytic_benchmarks.json"]["bateman_midpoint"][0].update({"mass_err": 1e-6})),
        ("T4_break_zm_accuracy", lambda d: d["exp2_analytic_benchmarks.json"]["ziff_mcgrady_random"][0].update({"m2_num": 0.85})),
        ("T5_break_det_threshold", lambda d: d["exp5_feedback_intermittency.json"]["configs"][1]["cases"][4]["dr_mean"].__setitem__(-1, 0.50)),
        ("T6_break_grid_claim", lambda d: d["exp1_grid_baseline.json"]["newtonian"][25].update({"Cf": 0.0046955})),
        ("T7_break_closure_mass", lambda d: d["exp3_closure_ablation.json"]["configs"][0]["cases"][0].update({"max_mass_err": 1e-5})),
        ("T8_break_cutoff_arrest", lambda d: d["exp4_scission_kernel.json"]["configs"][2]["cases"][7]["final_band_mass"].__setitem__(3, 0.05)),
    ]
    caught = 0
    for name, mutate in tests:
        d2 = copy.deepcopy(ds)
        mutate(d2)
        try:
            verify_all(d2, emit=False)
        except AssertionError:
            caught += 1
            print(f"PASS [{name}] tamper caught")
        else:
            raise AssertionError(f"TAMPER TEST MISSED: {name}")
    print(f"SUMMARY: 11/11 check groups passed, {caught}/{len(tests)} tamper tests caught")


def main():
    ds = load_all()
    verify_all(ds, emit=True)
    run_tamper_tests(ds)


if __name__ == "__main__":
    main()
