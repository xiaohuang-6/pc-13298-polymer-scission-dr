# PC-13298: Coupled Mixing-Length & Polymer Chain-Scission Closure Audit and Controlled Study

Honest **partial result** for [PC-013298 · Predicting polymer scission and the decay of turbulent drag reduction](https://openrsi.foundation/physics-commons/#commons/p/PC-13298) (`partially_resolved`, `research_frontier`, `fluid_dynamics` / `turbulence`, also `soft_matter`).

> **Scope & lineage disclosure.** This repository audits and repairs the stylized 1D van Driest mixing-length + 12-bin polymer chain-scission closure in the bundled HPC program `solve.cpp` (`polymer()`, lines 115–144; `8,192` archived trajectories across 4 shards, `0` failed, `32/32` bit-exact replay). It does **not** derive polymer backbone scission from molecular bond energies or resolved 3D viscoelastic DNS (which remains open). `solve.cpp` shares its `fam23` multi-problem wrapper with Physics Commons `#7429` (`PC-1185`) and its `polymer()` algebraic closure with `#4891` (`PC-13295`, where `cut = (r.pc == 13298)` disables scission). In particular, the unique-root proof for the scalar moment closure with `c < 8` was **already established in `#4891` (Theorem 4(a))**; only its extension to a polydisperse length distribution is new here. Unlike Pereira (2016, Ch. 7; Pereira, Mompean & Soares 2018, `doi:10.1016/j.jnnfm.2018.03.007`), which runs 3D FENE-P plane Couette DNS with a single advected extensibility field `L(x,y,z,t)`, this lower-fidelity 1D model isolates population-balance kernels, spectral weightings, intermittency, feedback, and grid bias.

## Headline Findings

1. **Four verified theorems ([`analysis.md`](analysis.md)):**
   - **Strict monotonicity & uniqueness:** Restates `#4891`'s scalar `c < 8` uniqueness result (`mc <= 8`, critical point `Wi*s = 10*sqrt(3)`) and **extends** it (new here) to polydisperse spectra (`c <= 8`), confirming `hi = 1.0` bracket safety.
   - **Exact fragmentation benchmarks:** Bateman midpoint cascade (`max_bin_err <= 1.96e-4`, `mass_err <= 2.11e-15`) and Ziff–McGrady (1985) `lambda = 1` random uniform-bond scission on `M = 2048` discrete monomers (`m0 = 10.9959` vs exact `11`, `m2 = 0.17985` vs `0.18000`, `m3 = 0.04794` vs `0.04800`, `mass_err <= 3.00e-15`), plus an exact **`3/2`** midpoint-to-random initial moment-decay ratio. Under cutoff `m_min = 512` (`L_min = L_0/4`) at `Re_tau = 2000, Wi = 96`, random scission still deposits **`41.2%`** total mass strictly below `L_0/4` (bands `3..11`; `30.9%` in band 3 alone), vs `0.0%` for midpoint.
   - **Weighting-dependent moment-collapse sign-flip crossover:** Collapsing `f[0..11]` to scalar `moment = sum_i f_i 4^-i` evaluated at undegraded `Wi` crosses bin-wise suppression at `Wi*s = 2^i` (unit weighting) vs the much higher `u* = 2^(3i) + 2^(2i) + 2^i` (Rouse weighting). Under unit weighting (one idealized weighting, **not** a calibrated "true" result), `DR_moment − DR_unit` reaches **`+36.0 pp`** (`Wi=12, bin 3`), **`−17.8 pp`** (`Wi=96, bin 2`), and **`−22.2 pp`** (`Wi=96, t=475` coupled); under Rouse weighting these shrink to **`+10.7 pp`**, **`−1.7 pp`**, and **`−2.8 pp`**, and at `Wi=48, t=475` the sign reverses (`−7.74 pp` unit vs `+2.73 pp` Rouse). Viscous drag enhancement (`DR < 0`) is *not* impossible in the moment closure itself (`m=1, c=0.45, Re_tau=2000, Wi=0.5` gives `DR = −0.1933`), but is avoided in production `Wi >= 12` runs because `solve.cpp` evaluates at undegraded `Wi`.
   - **Strain-rule sensitivity & fixed-`Re_b` vs fixed-`Re_tau` scaling:** Reports results both **without** (`fb = 1`, physical wall-shear-rate scaling) and **with** (`fb = sqrt(Cf/Cf_N)`, assumed legacy `solve.cpp` line-137 rule) the friction factor. Under **`fb = 1`**, wall shear rate at fixed `Re_tau` is constant (no friction feedback; power `0`), so deterministic (`sigma = 0`) decay is `0.0000` at `Wi = 12` (`<= 20`) but **`-0.1993`** at `Wi = 24` (`> 20`), and `Wi = 96` loses **`-0.5228`**. At fixed bulk `Re_b` with `fb = 1`, `Wi_eff = Wi_N (Re_tau/Re_tau_N)^2 = Wi_N (Cf/Cf_N)` enters strictly as **power `1`** (removing Revision 1's erroneous extra `sqrt(Cf/Cf_N)` factor that gave power `3/2`, `-0.2095`, and `2.29x`), reducing `Wi = 96` DR loss to **`-0.3305`** (**`1.58x`** ratio vs `-0.5228`, `m2 = 0.1144` vs `0.0568`, `2.02x` higher). Only under the **assumed legacy `sqrt(Cf/Cf_N)` rule** at fixed `Re_tau` are both `Wi = 12, 24` strictly burst-driven (`dDR = 0.0000`) and does coupled vs frozen `sqrt(Cf/Cf_N)` add `+52.2%` DR loss at `Wi = 96` (`-0.4797` vs `-0.3152`). Cross-checking `exp3`/`exp4` under `fb = 1` (`data/unitfb_diag.json`) confirms both the `Wi = 48` sign reversal (`-4.96 pp` unit vs `+3.53 pp` Rouse) and random-cutoff leakage below `L_0/4` (`57.7%`, vs `0.0%` midpoint) persist.

2. **Forensic audit ([`audit.md`](audit.md)):** Documents 5 verified properties and 9 concrete defects/limitations in `solve.cpp`, including coarse `Unif256` grid error (`-1.324%` `Cf_N` at `Re_tau=2000`; `+14.01%` `Cf_N` / `+5.09 pp` `DR_0` at `Re_tau=5186`, slashed **96x** by `Cos256`), `dy`-weighted vs unweighted `virkRMSE` reconciliation (`17.686` vs `17.662` rather than spurious `13.525`), `error.back()` reporting `t=499` instead of `t=0`, midpoint-only scission without `L_min`, CRN seeding across cases, the uncalibrated `sqrt(Cf/Cf_N)` strain rule at fixed `Re_tau`, and fixed-`Re_tau` vs fixed-`Re_b` operation.

3. **Decay-law crossover (`data/exp6_decay_fits.json`):** On the legacy-`sqrt(Cf/Cf_N)` `exp3`/`exp4` trajectories, `DR(t)/DR(0)` transitions from **compressed** KWW (`beta = 1.01–1.23` at `Wi = 12, 24`) to **stretched** KWW (`beta = 0.57–0.90` at `Wi = 48, 96`), with `plateau_exp` cutting RMSE up to **`10.4x`** vs pure exponential (`0.00454` vs `0.04732`). Under **`fb = 1`** at fixed `Re_tau`, `Wi = 24` is already stretched (`beta = 0.568`), whereas under physical fixed-`Re_b` operation (`Wi_eff = Wi_N Cf/Cf_N`, power `1`) the compressed-to-stretched crossover reappears (`beta = 1.065, 1.151` at `Wi = 12, 24` to `0.918, 0.637` at `Wi = 48, 96`).

## Repository Layout

| Path | Description |
|---|---|
| [`audit.md`](audit.md) | Line-by-line audit of `solve.cpp` `polymer()` and all 4 archived shards (`8,192` records) |
| [`analysis.md`](analysis.md) | Theorems 1–4, proofs, and controlled experiment tables (`exp1`–`exp6`) |
| [`src/solve_fixed.cpp`](src/solve_fixed.cpp) | Warning-free (`-Wall -Wextra -Werror`) C++17+OpenMP repaired/extended solver |
| [`src/fit_decay.py`](src/fit_decay.py) | Pure-stdlib deterministic decay-law model comparison script |
| [`data/`](data/) | Compact deterministic JSON outputs (`~356 KB` total) + `shard_manifest.json` + `unitfb_diag.json` |
| [`verify.py`](verify.py) | Pure-stdlib verifier (`13` check groups + `14` tamper tests) |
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
