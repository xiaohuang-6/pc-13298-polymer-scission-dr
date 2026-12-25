# PC-13298: Coupled Mixing-Length & Polymer Chain-Scission Closure Audit and Controlled Study

Honest **partial result** for [PC-013298 · Predicting polymer scission and the decay of turbulent drag reduction](https://openrsi.foundation/physics-commons/#commons/p/PC-13298) (`partially_resolved`, `research_frontier`, `fluid_dynamics` / `turbulence`, also `soft_matter`).

> **Scope & lineage disclosure.** This repository audits and repairs the stylized 1D van Driest mixing-length + 12-bin polymer chain-scission closure in the bundled HPC program `solve.cpp` (`polymer()`, lines 115–144; `8,192` archived trajectories across 4 shards, `0` failed, `32/32` bit-exact replay). It does **not** derive polymer backbone scission from molecular bond energies or resolved 3D viscoelastic DNS (which remains open). `solve.cpp` shares its `fam23` multi-problem wrapper with Physics Commons `#7429` (`PC-1185`) and its `polymer()` algebraic closure with `#4891` (`PC-13295`, where `cut = (r.pc == 13298)` disables scission).

## Headline Findings

1. **Four verified theorems ([`analysis.md`](analysis.md)):**
   - **Strict monotonicity & uniqueness** of the stress balance for all `mc <= 8` (exact critical point `Wi*s = 10*sqrt(3)`), extended to polydisperse spectra (`c <= 8`), confirming `hi = 1.0` bracket safety.
   - **Exact fragmentation benchmarks:** Bateman midpoint cascade (`max_bin_err <= 1.96e-4`, `mass_err <= 2.11e-15`) and Ziff–McGrady (1985) `lambda = 1` random uniform-bond scission on `M = 2048` discrete monomers (`m0 = 10.9959` vs exact `11`, `m2 = 0.17985` vs `0.18000`, `m3 = 0.04794` vs `0.04800`, `mass_err <= 3.00e-15`), plus an exact **`3/2`** midpoint-to-random initial moment-decay ratio.
   - **Moment-collapse sign-flip theorem:** Collapsing `f[0..11]` to scalar `moment = sum_i f_i 4^-i` evaluated at undegraded `Wi` crosses true bin-wise suppression at `Wi*s = 2^i`, overpredicting `DR` below crossover (up to **`+36.0 pp`** at `Wi=12, bin 3`, forbidding physical drag enhancement `DR < 0`) and underpredicting `DR` above crossover (by **`-17.8 pp`** at `Wi=96, bin 2`; **`-22.2 pp`** at `t=475` in full coupled `Wi=96` trajectories!).
   - **Intermittency & positive-feedback acceleration:** Deterministic mean strain (`sigma = 0`) yields exact `dDR = 0.0000` at `Wi = 12, 24` (`100%` of decay is lognormal-burst-driven); coupled `sqrt(Cf/Cf_N)` feedback drives `+52%` more DR loss at `Wi=96` (`-0.4797` vs `-0.3152` frozen), while switching from fixed `Re_tau` to fixed bulk `Re_b` cuts DR loss by **`2.29x`** (`-0.2095`).

2. **Forensic audit ([`audit.md`](audit.md)):** Documents 5 verified properties and 8 concrete defects/limitations in `solve.cpp`, including coarse `Unif256` grid error (`-1.324%` `Cf_N` at `Re_tau=2000`; `+14.01%` `Cf_N` / `+5.09 pp` `DR_0` at `Re_tau=5186`, slashed **96x** by `Cos256`), `dy`-weighted vs unweighted `virkRMSE` reconciliation (`17.686` vs `17.662` rather than spurious `13.525`), `error.back()` reporting `t=499` instead of `t=0`, midpoint-only scission without `L_min`, CRN seeding across cases, and fixed-`Re_tau` vs fixed-`Re_b` operation.

3. **Decay-law crossover (`data/exp6_decay_fits.json`):** `DR(t)/DR(0)` transitions from **compressed** KWW (`beta = 1.01–1.23` at `Wi = 12, 24`) to **stretched** KWW (`beta = 0.57–0.90` at `Wi = 48, 96`), with `plateau_exp` cutting RMSE up to **`10.4x`** vs pure exponential (`0.00454` vs `0.04732`).

## Repository Layout

| Path | Description |
|---|---|
| [`audit.md`](audit.md) | Line-by-line audit of `solve.cpp` `polymer()` and all 4 archived shards (`8,192` records) |
| [`analysis.md`](analysis.md) | Theorems 1–4, proofs, and controlled experiment tables (`exp1`–`exp6`) |
| [`src/solve_fixed.cpp`](src/solve_fixed.cpp) | Warning-free (`-Wall -Wextra -Werror`) C++17+OpenMP repaired/extended solver |
| [`src/fit_decay.py`](src/fit_decay.py) | Pure-stdlib deterministic decay-law model comparison script |
| [`data/`](data/) | Compact deterministic JSON outputs (`~220 KB` total) + `shard_manifest.json` |
| [`verify.py`](verify.py) | Pure-stdlib verifier (`11` check groups + `8` tamper tests) |
| [`verify.sh`](verify.sh) | Reproducible runner (`PYTHONDONTWRITEBYTECODE=1`, double-run SHA-256 check, hygiene gates) |
| [`check_output.txt`](check_output.txt) | Captured output of `PYTHONDONTWRITEBYTECODE=1 ./verify.sh` |
| [`log.md`](log.md) | Dated audit, repair, and verification log |

## Reproducibility

```bash
PYTHONDONTWRITEBYTECODE=1 ./verify.sh
```

To recompile and regenerate all controlled experiments locally (`OMP_NUM_THREADS=8`):

```bash
g++ -O3 -std=c++17 -Wall -Wextra -Werror -fopenmp src/solve_fixed.cpp -o solve_fixed
OMP_NUM_THREADS=8 ./solve_fixed data 512 all
PYTHONDONTWRITEBYTECODE=1 python3 src/fit_decay.py data
```

Code is licensed under [Apache-2.0](LICENSE); text and data under CC BY 4.0.
