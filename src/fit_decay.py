#!/usr/bin/env python3
"""Pure-stdlib deterministic decay-law model comparison for PC-13298 DR(t) curves.

Fits four canonical drag-reduction decay laws to normalized y(t) = DR(t)/DR(0)
at sample times t = 0, 25, ..., 475:
  1. exp:          y(t) = exp(-t / tau)
  2. plateau_exp:  y(t) = y_inf + (1 - y_inf) * exp(-t / tau)
  3. kww:          y(t) = exp(-(t / tau)^beta)      (stretched/compressed exponential)
  4. power_law:    y(t) = (1 + t / tau)^(-gamma)

Uses deterministic coarse-to-fine grid + coordinate-descent least squares (no SciPy).
"""
import json
import math
import sys
from pathlib import Path

T = [25.0 * k for k in range(20)]


def rmse(y_obs, y_pred):
    return math.sqrt(sum((a - b) ** 2 for a, b in zip(y_obs, y_pred)) / len(y_obs))


def fit_exp(y):
    best = (1e9, 1.0)
    for k in range(1, 2000):
        tau = 10.0 ** (0.5 + 4.5 * k / 1999.0)
        e = rmse(y, [math.exp(-t / tau) for t in T])
        if e < best[0]:
            best = (e, tau)
    # refine around best
    lo, hi = math.log10(best[1]) - 0.05, math.log10(best[1]) + 0.05
    for _ in range(40):
        m1 = lo + (hi - lo) / 3.0
        m2 = hi - (hi - lo) / 3.0
        e1 = rmse(y, [math.exp(-t / (10.0 ** m1)) for t in T])
        e2 = rmse(y, [math.exp(-t / (10.0 ** m2)) for t in T])
        if e1 < e2:
            hi = m2
            if e1 < best[0]:
                best = (e1, 10.0 ** m1)
        else:
            lo = m1
            if e2 < best[0]:
                best = (e2, 10.0 ** m2)
    return {"rmse": round(best[0], 7), "tau": round(best[1], 4)}


def fit_plateau_exp(y):
    best = (1e9, 0.0, 100.0)
    for i in range(0, 101):
        yinf = i / 100.0
        for j in range(1, 200):
            tau = 10.0 ** (0.5 + 4.5 * j / 199.0)
            e = rmse(y, [yinf + (1.0 - yinf) * math.exp(-t / tau) for t in T])
            if e < best[0]:
                best = (e, yinf, tau)
    # local coordinate polish
    err, yinf, tau = best
    dy, dl = 0.02, 0.1
    lt = math.log10(tau)
    for _ in range(30):
        for s in (-1, 1):
            yn = min(1.0, max(0.0, yinf + s * dy))
            e = rmse(y, [yn + (1.0 - yn) * math.exp(-t / (10.0 ** lt)) for t in T])
            if e < err:
                err, yinf = e, yn
        for s in (-1, 1):
            ln = min(5.5, max(0.3, lt + s * dl))
            e = rmse(y, [yinf + (1.0 - yinf) * math.exp(-t / (10.0 ** ln)) for t in T])
            if e < err:
                err, lt = e, ln
        dy *= 0.8
        dl *= 0.8
    return {"rmse": round(err, 7), "y_inf": round(yinf, 6), "tau": round(10.0 ** lt, 4)}


def fit_kww(y):
    best = (1e9, 100.0, 1.0)
    for i in range(0, 81):
        beta = 0.2 + 2.3 * i / 80.0
        for j in range(0, 200):
            tau = 10.0 ** (1.0 + 4.0 * j / 199.0)
            e = rmse(y, [math.exp(-((t / tau) ** beta)) for t in T])
            if e < best[0]:
                best = (e, tau, beta)
    err, tau, beta = best
    lt, db = math.log10(tau), 0.05
    dl = 0.1
    for _ in range(30):
        for s in (-1, 1):
            bn = min(3.0, max(0.1, beta + s * db))
            e = rmse(y, [math.exp(-((t / (10.0 ** lt)) ** bn)) for t in T])
            if e < err:
                err, beta = e, bn
        for s in (-1, 1):
            ln = min(5.5, max(0.5, lt + s * dl))
            e = rmse(y, [math.exp(-((t / (10.0 ** ln)) ** beta)) for t in T])
            if e < err:
                err, lt = e, ln
        db *= 0.8
        dl *= 0.8
    return {"rmse": round(err, 7), "tau": round(10.0 ** lt, 4), "beta": round(beta, 5)}


def fit_power_law(y):
    best = (1e9, 100.0, 0.5)
    for i in range(1, 81):
        gamma = 0.05 + 2.95 * i / 80.0
        for j in range(0, 200):
            tau = 10.0 ** (0.5 + 4.5 * j / 199.0)
            e = rmse(y, [(1.0 + t / tau) ** (-gamma) for t in T])
            if e < best[0]:
                best = (e, tau, gamma)
    err, tau, gamma = best
    lt, dg, dl = math.log10(tau), 0.05, 0.1
    for _ in range(30):
        for s in (-1, 1):
            gn = min(5.0, max(0.01, gamma + s * dg))
            e = rmse(y, [(1.0 + t / (10.0 ** lt)) ** (-gn) for t in T])
            if e < err:
                err, gamma = e, gn
        for s in (-1, 1):
            ln = min(6.0, max(0.1, lt + s * dl))
            e = rmse(y, [(1.0 + t / (10.0 ** ln)) ** (-gamma) for t in T])
            if e < err:
                err, lt = e, ln
        dg *= 0.8
        dl *= 0.8
    return {"rmse": round(err, 7), "tau": round(10.0 ** lt, 4), "gamma": round(gamma, 5)}


def main():
    data_dir = Path(sys.argv[1] if len(sys.argv) > 1 else "data")
    targets = [
        ("exp3_closure_ablation.json", ["cos_moment", "cos_poly_unit", "cos_poly_rouse", "cos_poly_zimm_good"]),
        ("exp4_scission_kernel.json", ["midpoint_unbounded_moment", "random_unbounded_moment", "midpoint_cutoff_moment", "random_cutoff_moment"]),
    ]
    rows = []
    for fname, labels in targets:
        d = json.loads((data_dir / fname).read_text())
        for cfg in d["configs"]:
            if cfg["label"] not in labels:
                continue
            for cs in cfg["cases"]:
                if cs["Re"] != 2000:
                    continue
                dr = cs["dr_mean"]
                y = [v / dr[0] for v in dr]
                f_exp = fit_exp(y)
                f_plat = fit_plateau_exp(y)
                f_kww = fit_kww(y)
                f_pow = fit_power_law(y)
                best_model = min(
                    [("exp", f_exp["rmse"]), ("plateau_exp", f_plat["rmse"]), ("kww", f_kww["rmse"]), ("power_law", f_pow["rmse"])],
                    key=lambda kv: kv[1],
                )[0]
                rows.append({
                    "source": fname,
                    "label": cfg["label"],
                    "Re": cs["Re"],
                    "Wi": cs["Wi"],
                    "DR0": round(dr[0], 6),
                    "DR475": round(dr[-1], 6),
                    "y475": round(y[-1], 6),
                    "exp": f_exp,
                    "plateau_exp": f_plat,
                    "kww": f_kww,
                    "power_law": f_pow,
                    "best_model": best_model,
                })
    out = {"experiment": "exp6_decay_fits", "fits": rows}
    out_path = data_dir / "exp6_decay_fits.json"
    out_path.write_text(json.dumps(out, indent=2) + "\n")
    print(f"wrote {out_path} ({len(rows)} fits)")


if __name__ == "__main__":
    main()
