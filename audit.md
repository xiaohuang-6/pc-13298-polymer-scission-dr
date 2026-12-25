# Forensic Audit of Bundled `solve.cpp` (`polymer()`) and Production Shards (`PC-13298`)

## 1. Scope and Lineage Disclosure

- **Problem:** [PC-013298 · Predicting polymer scission and the decay of turbulent drag reduction](https://openrsi.foundation/physics-commons/#commons/p/PC-13298) (`partially_resolved`, `research_frontier`, `fluid_dynamics` / `turbulence`, also `soft_matter`).
- **Source audited:** `solve.cpp` (`7,125` B, SHA-256 `a1df37426c5b1daf8561c9ed97769072e86971a4162ad982e8331b6dfc6e1776`), function `polymer()` (lines 115–144), executed via `execute()` with `pc == 13298` (`cut = true`).
- **Lineage disclosure:**
  - `solve.cpp` shares the `fam23` multi-problem C++17/OpenMP wrapper (`main()`, `Run`, `Record`, `rain()`, `parcel()`, `tipping()`, `storms()`, `polymer()`) with Physics Commons submission `#7429` (`PC-1185`).
  - `solve.cpp` also shares the exact `polymer()` algebraic van Driest mixing-length closure with Physics Commons submission `#4891` (`PC-13295`), where `cut = (r.pc == 13298)` disables scission (`n = 1`) for `PC-13295` and enables the 500-step 12-bin breakage cascade for `PC-13298`.

## 2. Production Archive Integrity & Replay

All four SLURM array shards (`results_0.json`–`results_3.json`, `53,486,683` B raw total; SHA-256 digests recorded in [`data/shard_manifest.json`](data/shard_manifest.json)) completed cleanly:

| Shard | Task | Cases | Requested | Records | Failed | Bytes | SHA-256 (prefix) |
|---|---:|---|---:|---:|---:|---:|---|
| `results_0.json` | 0 | `[0, 1]` | 2048 | 2048 | 0 | 13,365,978 | `c87bdee86761a2a2` |
| `results_1.json` | 1 | `[2, 3]` | 2048 | 2048 | 0 | 13,376,102 | `a2d092016d9dd10d` |
| `results_2.json` | 2 | `[4, 5]` | 2048 | 2048 | 0 | 13,365,487 | `7d0edb7cca3a8d7c` |
| `results_3.json` | 3 | `[6, 7]` | 2048 | 2048 | 0 | 13,379,116 | `a54d8468b5204ae3` |

- **Total:** `8,192` records (`1,024` realizations × `8` cases), `0` failed, `0` non-finite values, `0` non-monotonic `lengthMoment` or `savings` trajectories across all `8,192` runs.
- **Bit-exact replay:** Re-executing the compiled `solve` binary on `task 0..3`, `RUNS=8` (`case 0..7`, `rep 0..3`, `32` trajectories) matched `results_0.json`–`results_3.json` with exact JSON equality (`32/32`).

### Control Mapping

`a = case % 4`, `b = case / 4`, `Re_tau = b ? 2000 : 600`, `Wi = 12 * 2^a` (`{12, 24, 48, 96}`), `c = 0.3 + 0.3 * U() ∈ [0.3, 0.6)`.

## 3. Line-by-Line Audit of `polymer()` (Lines 115–144)

### A. Verified Properties (What `solve.cpp` Gets Right)

1. **Mass conservation in binary midpoint cascade (lines 138–141):** Reverse iteration `for(int i=10; i>=0; i--)` moves `z = f[i]*p` from bin `i` to `i+1` without double-cascading in a single step, conserving mass fraction `sum_{i=0}^{11} f[i] = 1` identically (while chain number concentration scales as `N(t)/N_0 = sum_i 2^i f[i]`).
2. **Exact unit-mean lognormal extensional burst (line 137):** `exp(0.8 * G() - 0.32)` uses `-sigma^2 / 2 = -0.32`, so `E[exp(0.8 G - 0.32)] = 1` exactly.
3. **Bisection bracket safety and monotonicity (lines 121–126):** Since `tau = 1 - y/Re ∈ (0, 1)` and `stress(1) >= 1`, `hi = 1.0` always brackets the root. Furthermore, the unique-root result for the scalar moment closure with `c < 8` (already proved in `#4891`, `PC-13295` Theorem 4(a), restated with `mc` in place of `c` in `analysis.md` Theorem 1 Part 1) shows `stress'(s) > 0` for all `s >= 0` whenever `m * c < 8`; in production `m <= 1, c < 0.6`, so `m * c < 0.6 << 8` guarantees strict uniqueness. (Bisection error after 24 steps is `<= 2^-24 ≈ 5.96e-8`.)
4. **Rouse-consistent relaxation-time scaling (lines 134, 139):** `pow(0.25, i) = (2^-i)^2` corresponds to Rouse scaling `tau_i / tau_0 = (L_i / L_0)^2` under binary halving `L_i = L_0 / 2^i`.
5. **Correct Virk (1975) MDR constants (line 128):** `11.7 * ln(y+) - 17.0` matches Virk's (1975) exact elastic-sublayer asymptote.

### B. Concrete Defects, Biases, and Modeling Limitations

1. **Defect 1 — Single-scalar moment collapse instead of polydisperse bin-wise viscoelasticity (line 124):**
   `solve.cpp` collapses the 12-bin distribution to one scalar `moment = sum_i f[i] * 0.25^i` and evaluates both shear viscosity and eddy-viscosity suppression at the *undegraded* Weissenberg number `Wi * s`.
   - Theorem 2 shows this produces a **weighting-dependent sign-flip discrepancy** relative to bin-wise spectra (`unit`: `amp_exp=0`, `zimm_good`: `amp_exp=0.8, tau_exp=1.8`, `rouse`: `amp_exp=1`; none is a calibrated "true" law): under unit weighting, crossover occurs at `Wi * s = 2^i`, so `DR_moment − DR_unit` reaches `+31.5 pp` at `Wi=12, bin 2` (`+0.2097` vs `−0.1056`) and `+36.0 pp` at `Wi=12, bin 3` (`+0.0702` vs `−0.2902`), reversing to `−17.8 pp` at `Wi=96, bin 2` (`+0.3273` vs `+0.5051`). Under Rouse weighting (higher crossover `u* = 2^(3i) + 2^(2i) + 2^i`), the corresponding `DR_moment − DR_rouse` values are `+20.4 pp` (`Wi=12, bin 2`), `+10.7 pp` (`Wi=12, bin 3`), and `−1.7 pp` (`Wi=96, bin 2`), and at `Wi=48, t=475` in coupled trajectories the sign reverses (`−7.74 pp` unit vs `+2.73 pp` Rouse).
   - **Clarification on negative drag reduction (`DR < 0`):** Viscous drag enhancement is *not* strictly impossible in the moment closure itself — at `m = 1, c = 0.45, Re_tau = 2000`, `DR_moment = −0.1933` at `Wi = 0.5` (`−0.3125` at `Wi = 0`, crossing zero near `Wi ≈ 1.09`). Production runs (`Wi in {12, 24, 48, 96}`) stay strictly positive (`DR > 0`) only because `solve.cpp` evaluates shear thinning and suppression at the *undegraded* `Wi >> 1.09` instead of `Wi_i = Wi * 4^-i`, preventing degraded chains from entering the low-`Wi_i` drag-enhancement regime.
   - The viscosity term `m * c` weights mass fraction as `L_i^2`, steeper than both Rouse (`n_i k_B T tau_i ∝ f_i L_i`) and good-solvent Zimm (`∝ f_i L_i^0.8`).

2. **Defect 2 — Coarse uniform wall-normal grid `dy+ = Re_tau / 256` (line 119):**
   - At `Re_tau = 600` (`dy+ = 2.344`), uniform `N=256` is well resolved (`Cf_N` error `+0.008%`).
   - At `Re_tau = 2000` (`dy+ = 7.8125`), cell 0 sits at `y+ = 3.906` — skipping most of the viscous sublayer (`y+ < 5`) — causing a `−3.53%` velocity error in cell 0, `−1.324%` error in `Cf_N` (`0.0046333` vs wall-resolved `0.0046955`), and `−0.00473` bias in `DR_0` at `Wi=12`. At `Re_tau = 5186` (LM5200), `Unif256` (`dy+ = 20.26`) breaks down severely (quantified in `exp1_grid_baseline.json`).
   - Unweighted `virkRMSE` is grid-density-dependent; comparing `Unif256` against clustered wall-resolved grids requires exact `dy`-weighted $L^2$ integration (which reconciles `Unif256` vs `Log2048` from a spurious `17.686` vs `13.525` gap down to `17.686` vs `17.662`).

3. **Defect 3 — `virkRMSE` reports the *degraded* end state `error.back()` (`t = 499`), not `t = 0` (lines 130, 143):**
   Because `solve(moment)` appends to `error` at every iteration `t = 0..499`, `error.back()` evaluates distance from Virk's MDR *after* 500 scission steps (e.g., `26.97` mean at `case 7`, `Re=2000, Wi=96`, instead of the undegraded `t=0` MDR gap `~4.96`).

4. **Defect 4 — Final scission step (`t = 499`) unsampled (line 136):**
   `t % (n/20) == 0` samples `t = 0, 25, ..., 475` (20 points); the state after step `t = 499` is only reflected in `virkRMSE` (`error.back()`), not in `Cf`, `savings`, or `lengthMoment`.

5. **Defect 5 — Midpoint-only binary scission and no minimum chain-length floor `L_min` (lines 138–141):**
   Real covalent-bond scission includes off-center/random breakage (Ziff & McGrady 1985) and exhibits a finite minimum scission length (Odell & Keller 1986). Here chains break strictly at exact midpoints `L -> L/2, L/2`, and because the lognormal burst factor is unbounded, every bin `i < 11` has strictly positive breakage probability for all `Wi > 0` (creating slow tail creep rather than a sharp `L_min` arrest).

6. **Defect 6 — Common Random Numbers (CRN) across cases (line 9):**
   `rng(1000003ULL * n + r)` omits `case`, so all 8 `(a, b)` cases share identical `concentration` draws and `G()` burst sequences for each `rep`. This reduces variance for paired comparisons across `(Re, Wi)` but means cases are not statistically independent ensembles.

7. **Defect 7 — Fixed-`Re_tau` vs fixed-`Re_b` and stylized RANS closure (lines 121–124, 137):**
   - `solve.cpp` holds `Re_tau` (pressure gradient) fixed, whereas many laboratory pipe-loop degradation experiments hold flow rate (`Re_b`) fixed. At fixed `Re_b`, `Cf = 2 (u_tau / U_b)^2` gives `(Re_tau / Re_tau_N)^2 = Cf / Cf_N = 1 - DR`, so the physical friction Weissenberg number scales strictly as **power `1`**: `Wi_eff = Wi_N (Cf / Cf_N) = Wi_N (1 - DR)`.
   - The underlying van Driest mixing length (`kappa = 0.41, A+ = 26`, no core wake modification) overpredicts Newtonian channel `Cf` by `+9.03%` relative to Dean (1978) at `Re_tau = 2000` (`0.004696` vs `0.004307`), and `18 * w^2/(1+w^2)` is an ad-hoc algebraic eddy-viscosity suppression, not a viscoelastic FENE-P/DNS constitutive equation.

8. **Defect 8 — 24-iteration bisection precision (line 122):**
   `24` iterations truncate `s = dU+/dy+` to `2^-24 ≈ 5.96e-8` (harmless for `O(1)` observables here, upgraded to safeguarded Newton–Raphson / `52`-iter label in `src/solve_fixed.cpp`).

9. **Defect 9 — Unjustified `sqrt(Cf/Cf_N)` strain factor at fixed `Re_tau` (line 137):**
   At fixed `Re_tau`, the friction velocity `u_tau` and wall strain rate `u_tau^2 / nu` are strictly constant as drag reduction decays (power `0` of `Cf/Cf_N`), while the bulk shear rate `U_b / h` scales as `Cf^(-1/2)` (power `-1/2`). Thus `solve.cpp`'s `sqrt(Cf/Cf_N)` multiplier is an **assumed legacy strain rule** (matching `u_tau / u_tau_N` only if `U_b` were fixed, not `u_tau`), **not** physical wall-shear-rate feedback. Furthermore, multiplying `Wi_eff = Wi_N (Cf/Cf_N)` at fixed `Re_b` by `sqrt(Cf/Cf_N)` double-counts friction reduction as power `3/2` (fixed in Revision 2 of `src/solve_fixed.cpp` by enforcing `StrainRule::UnitFb` whenever `fixed_reb == true`, and reporting `exp5` both with and without `sqrt(Cf/Cf_N)`).

*Note:* Synthetic parameters (`c ∈ [0.3, 0.6)`, `18`, `0.01`, `0.03`, `20`, `sigma = 0.8`) are uncalibrated closure parameters, **not** derived from physical polymer backbone bond energies, Kuhn lengths, or solvent viscosity. This repository therefore constitutes a rigorous **partial result** on the coupled closure dynamics, not a solution to the full open problem `PC-013298`.
