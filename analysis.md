# Mathematical Analysis and Controlled Experiments (`PC-13298`)

This document states and proves four self-contained mathematical results governing the coupled 1D van Driest mixing-length + polymer chain-scission closure in `solve.cpp` (`polymer()`, lines 115–144) and its repaired/extended formulation in [`src/solve_fixed.cpp`](src/solve_fixed.cpp), followed by controlled C++17 experiments (`exp1`–`exp6`, `512` realizations per case with `OMP_NUM_THREADS=8`).

> **Scope note.** All results characterize this stylized quasi-steady RANS + population-balance closure (partial result toward `PC-013298`). They do **not** derive turbulent polymer scission from ab initio covalent bond energies or resolved 3D viscoelastic DNS, which remains open.

---

## Theorem 1 — Strict Monotonicity, Uniqueness, and Root Precision

For wall distance $y^+ \in (0, Re_\tau)$, mixing length $\ell(y^+) = \kappa y^+ (1 - e^{-y^+/A^+}) \ge 0$, shear stress $\tau(y^+) = 1 - y^+/Re_\tau \in (0, 1)$, and non-negative mass fractions $f_i \ge 0$ with $\sum_i f_i = 1$, consider the scalar stress balance $S(s) = \tau$ for $s = \mathrm{d}U^+/\mathrm{d}y^+ \in [0, 1]$:

1. **Moment-collapsed closure (`solve.cpp` line 124; prior result from `#4891`):**
   $$S_{\mathrm{mom}}(s) = s\left(1 + \frac{mc}{1 + 0.01\,(\mathrm{Wi}\,s)^2}\right) + \frac{(\ell s)^2}{1 + 18m\,\frac{(\mathrm{Wi}\,s)^2}{1 + (\mathrm{Wi}\,s)^2}}.$$
   > **Prior-result attribution:** Strict monotonicity and root uniqueness of this single-scalar moment closure for $c < 8$ (with critical point $\mathrm{Wi}\,s = 10\sqrt{3}$ and monotonicity loss for $\ell = 0, \mathrm{Wi} > 0$ iff $c > 8$) was **already proved in our earlier submission `#4891` (`PC-13295`, Theorem 4(a))**. We restate it below with $mc$ in place of $c$ ($0 \le m \le 1$) only for self-containedness; **only Part 2 (the polydisperse length-distribution extension) is new here.**

   - Write the turbulent term as $\ell^2 \mathrm{Wi}^{-2} \frac{u(1+u)}{1+(1+a)u}$ with $u = (\mathrm{Wi}\,s)^2 \ge 0$ and $a = 18m \ge 0$. Its derivative with respect to $u$ is
     $$\frac{1 + 2u + (1+a)u^2}{\big(1 + (1+a)u\big)^2} > 0 \qquad \forall\, u \ge 0,\; a \ge 0.$$
   - Write the viscous+polymeric term as $g(s) = s(1 + mc/(1+x^2))$ with $x = 0.1\,\mathrm{Wi}\,s$. Then
     $$g'(s) = 1 + mc\,\frac{1 - x^2}{(1 + x^2)^2}.$$
     The rational function $(1 - x^2)/(1 + x^2)^2$ achieves its unique global minimum $-1/8$ at $x = \sqrt{3}$ (i.e., $w = \mathrm{Wi}\,s = 10\sqrt{3} \approx 17.3205$).
   - Therefore $S'_{\mathrm{mom}}(s) > 0$ for all $s \ge 0$ whenever $mc < 8$ (and strictly increasing for all $mc \le 8$). Since $S_{\mathrm{mom}}(0) = 0 < \tau < 1 \le S_{\mathrm{mom}}(1)$, the bracket $[0, 1]$ contains a **unique** root $s^* \in (0, 1)$.
   - In production (`m <= 1`, `c < 0.6`), $mc < 0.6 \ll 8$, so uniqueness holds everywhere and 24-step bisection yields $|s_{24} - s^*| \le 2^{-24} \approx 5.96 \times 10^{-8}$.

2. **Polydisperse bin-wise closure (`src/solve_fixed.cpp`; *new extension*):**
   $$S_{\mathrm{poly}}(s) = s\left(1 + c\sum_b \frac{\tilde{f}_b}{1 + 0.01\,(\mathrm{Wi}_b s)^2}\right) + \frac{(\ell s)^2}{1 + 18\sum_b \tilde{f}_b \frac{(\mathrm{Wi}_b s)^2}{1 + (\mathrm{Wi}_b s)^2}},$$
   with $\tilde{f}_b = f_b (L_b/L_0)^{\alpha} \ge 0$ ($\sum_b \tilde{f}_b \le 1$ for $\alpha \ge 0$). Each viscous summand satisfies $\min_s \frac{\mathrm{d}}{\mathrm{d}s}\frac{s}{1+0.01(\mathrm{Wi}_b s)^2} = -1/8$, so $\min_s g'_{\mathrm{poly}}(s) \ge 1 - c/8 > 0$ for all $c < 8$. For the turbulent denominator $D(s) = 1 + 18\sum_b \tilde{f}_b \frac{u_b}{1+u_b}$, note $s D'(s) = 18\sum_b \tilde{f}_b \frac{2u_b}{(1+u_b)^2} < 2(D(s) - 1) < 2 D(s)$, so
   $$\frac{\mathrm{d}}{\mathrm{d}s}\left(\frac{\ell^2 s^2}{D(s)}\right) = \frac{\ell^2 s\,(2D(s) - s D'(s))}{D(s)^2} > 0 \qquad \forall\, s > 0.$$
   Hence $S_{\mathrm{poly}}(s) = \tau$ also admits a unique monotone root on $(0, 1)$, enabling safeguarded Newton–Raphson convergence to residual $\le 10^{-13}(1+\tau)$.

---

## Theorem 2 — Conservation Laws, Exact Fragmentation Solutions, and the Moment-Collapse Sign Flip

1. **Mass and chain-number conservation:**
   - Under binary midpoint halving ($L_i = L_0 2^{-i} \to L_{i+1} = L_0 2^{-(i+1)}$), reverse transfer `f[i] -= z; f[i+1] += z` conserves mass fraction $M_1 = \sum_{i=0}^{11} f_i = 1$ identically, while relative number concentration doubles per cut: $N(t)/N_0 = \sum_{i=0}^{11} 2^i f_i$.
   - On the discrete monomer space $m \in \{1, \dots, M\}$ ($M = 2048 = 2^{11}$), random uniform-bond scission cuts any of the $m-1$ backbone bonds equally, giving daughter mass transfer $w_{m \to k} = \frac{2k}{m(m-1)}$ for $1 \le k \le m-1$. Since $\sum_{k=1}^{m-1} \frac{2k}{m(m-1)} = 1$, the $O(M)$ backward cumulative sweep conserves total mass identically (`max|sum f - 1| <= 6.44e-15` across all `exp4` runs).

2. **Closed-form fragmentation benchmarks (`exp2_analytic_benchmarks.json`):**
   - **Bateman midpoint cascade:** For distinct constant rates $k_0 > k_1 > \dots > k_{10} > k_{11} = 0$ ($k_i = k_0 4^{-i}$), starting from $f_0(0) = 1$,
     $$f_i(t) = \left(\prod_{m=0}^{i-1} k_m\right) \sum_{r=0}^{i} \frac{e^{-k_r t}}{\prod_{q=0,\, q \ne r}^{i}(k_q - k_r)}.$$
     Our discrete cascade with `dt = 0.05` (`k_0 = 0.05`) reproduces this exact formula to `max_bin_err <= 1.96e-4` over $t \in [10, 50]$ with `mass_err <= 2.11e-15`.
   - **Ziff & McGrady (1985) $\lambda = 1$ random scission:** For continuum breakage rate $a(x) = x$ on $x \in (0, 1]$ with monodisperse initial condition $c(x,0) = \delta(x-1)$, the exact solution $c(x,t) = e^{-tx}\delta(x-1) + e^{-tx}[2t + t^2(1-x)]\mathbf{1}_{(0,1)}(x)$ yields exact moments:
     $$m_0(t) = 1 + t, \quad m_1(t) = 1, \quad \langle x \rangle_w(t) = \frac{2}{t^2}(t - 1 + e^{-t}), \quad \langle x^2 \rangle_w(t) = \frac{6}{t^3}\big(t - 2 + (t+2)e^{-t}\big).$$
     Our `M = 2048` discrete monomer solver (`dt = 0.002`) matches at $t = 10$: $m_0 = 10.9959$ (exact $11$), $\langle x \rangle_w = 0.17985$ (exact $0.18000$), $\langle x^2 \rangle_w = 0.04794$ (exact $0.04800$), with `zm_max_mass_err = 3.00e-15`.
   - **Exact $3/2$ decay-rate ratio:** For breakage rate $a(x) = x$, the initial decay rates of mass-weighted moments satisfy $\left.\frac{\mathrm{d}\langle x\rangle_w}{\mathrm{d}t}\right|_0 = -1/2$ (midpoint) vs $-1/3$ (random) and $\left.\frac{\mathrm{d}\langle x^2\rangle_w}{\mathrm{d}t}\right|_0 = -3/4$ (midpoint) vs $-1/2$ (random) — an exact ratio of **$3/2 = 1.5$**.

3. **Sign-flip crossover for moment-collapsed vs bin-wise suppression (weighting-dependent):**
   For a pure population in bin $i$ ($r = L_i/L_0 = 2^{-i}$, $\alpha = r^2 = 4^{-i} \in (0, 1)$, $u = (\mathrm{Wi}\,s)^2$), the suppression discrepancy depends strongly on the assumed constitutive amplitude weight $\tilde{f}_i = r^{\gamma}$ ($\gamma = 0$ unit, $\gamma = 0.8$ good-solvent Zimm with $\tau_i/\tau_0 = r^{1.8}$, $\gamma = 1$ Rouse). None of these idealized weightings is claimed as a calibrated "true" viscoelastic law; they probe constitutive-model sensitivity relative to `solve.cpp`'s scalar collapse:
   - **Unit weighting ($\gamma = 0$, $\tau_i/\tau_0 = \alpha$):**
     $$\frac{\alpha^2 u}{1 + \alpha^2 u} - \frac{\alpha u}{1 + u} = \frac{\alpha(1-\alpha)\,u\,(\alpha u - 1)}{(1+\alpha^2 u)(1+u)},$$
     vanishing iff $\sqrt{\mathrm{Wi}\cdot \mathrm{Wi}_i}\,s = 1$ (i.e., $\mathrm{Wi}\,s = 2^i$: $2, 4, 8$ for $i = 1, 2, 3$).
   - **Rouse weighting ($\gamma = 1$, $\tilde{f}_i = r$, $\tau_i/\tau_0 = r^2 = \alpha$):**
     $$\frac{\alpha^{5/2} u}{1 + \alpha^2 u} - \frac{\alpha u}{1 + u} = \frac{\alpha u\left[\alpha^{3/2}(1 - r)\,u - (1 - \alpha^{3/2})\right]}{(1+\alpha^2 u)(1+u)},$$
     vanishing at the **much higher** crossover $u_{\mathrm{Rouse}}^* = (1 + r + r^2)/r^3 = 2^{3i} + 2^{2i} + 2^i$ (i.e., $\mathrm{Wi}\,s = \sqrt{14} \approx 3.74$, $\sqrt{84} \approx 9.17$, $\sqrt{584} \approx 24.17$ for $i = 1, 2, 3$). Consequently, the sign of `DR_moment − DR_poly` can differ between unit and Rouse weightings at intermediate `Wi` (including `Wi = 48` in coupled trajectories below).
   - **Low-`Wi` drag enhancement is *not* impossible in the moment closure:** Direct evaluation at `m = 1, c = 0.45, Re_tau = 2000` (`exp2_analytic_benchmarks.json`, `moment_low_wi_enhancement`, `Cos512`) gives `DR_moment = −0.3125` at `Wi = 0`, `−0.1933` at `Wi = 0.5`, `−0.1056` at `Wi = 0.75`, and `−0.0257` at `Wi = 1.0`, crossing zero near `Wi ≈ 1.09` (`+0.0435` at `Wi = 1.25`). Production runs (`Wi in {12, 24, 48, 96}`) stay positive only because `solve.cpp` evaluates shear thinning and suppression at the *undegraded* `Wi >> 1.09` rather than the degraded bin's `Wi_i = Wi * 4^-i`, so degraded chains (`m -> 0`) never enter the low-`Wi_i` drag-enhancement regime.

   Verified numerically at `Re_tau = 2000, c = 0.45` (`Cos512`, `exp2_analytic_benchmarks.json`; sign convention **`mom − alt`**, so positive means moment collapse is higher than that weighting, negative means lower):

   | `Wi` | Bin $i$ | $\mathrm{Wi}_i$ | `DR_mom` | `DR_unit` | `DR_zimm` | `DR_rouse` | `mom − unit` | `mom − zimm` | `mom − rouse` |
   |---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
   | 12 | 2 | 0.75 | `+0.2097` | `−0.1056` | `+0.0424` | `+0.0052` | `+31.5 pp` | `+16.7 pp` | `+20.4 pp` |
   | 12 | 3 | 0.1875 | `+0.0702` | `−0.2902` | `−0.0484` | `−0.0370` | `+36.0 pp` | `+11.9 pp` | `+10.7 pp` |
   | 24 | 2 | 1.50 | `+0.2558` | `+0.1027` | `+0.1761` | `+0.1096` | `+15.3 pp` | `+8.0 pp` | `+14.6 pp` |
   | 24 | 3 | 0.375 | `+0.0876` | `−0.2364` | `−0.0157` | `−0.0252` | `+32.4 pp` | `+10.3 pp` | `+11.3 pp` |
   | 48 | 1 | 12.0 | `+0.5789` | `+0.6516` | `+0.6017` | `+0.5590` | `−7.3 pp` | `−2.3 pp` | `+2.0 pp` |
   | 48 | 2 | 3.00 | `+0.2951` | `+0.3225` | `+0.3105` | `+0.2316` | `−2.7 pp` | `−1.5 pp` | `+6.4 pp` |
   | 96 | 1 | 24.0 | `+0.6184` | `+0.7522` | `+0.6861` | `+0.6495` | `−13.4 pp` | `−6.8 pp` | `−3.1 pp` |
   | 96 | 2 | 6.00 | `+0.3273` | `+0.5051` | `+0.4284` | `+0.3439` | `−17.8 pp` | `−10.1 pp` | `−1.7 pp` |

   Note that the large `+36.0 pp` (`Wi=12, bin 3`) and `−17.8 pp` (`Wi=96, bin 2`) discrepancies hold **only for unit weighting**; under Rouse weighting they shrink to `+10.7 pp` and `−1.7 pp` respectively (while `Wi=12, bin 2` gives `+20.4 pp`), and at `Wi=48` the sign reverses relative to unit weighting.

---

## Theorem 3 — Strain-Rule Dependence of Thresholds, Intermittency, and Friction Scaling

In `solve.cpp`, the step breakage probability of bin $i$ is $p_i = 1 - \exp(-0.03\,\max(0, B \cdot \mathrm{Wi}_{\mathrm{brk},i} / 20 - 1))$, where $B = \exp(\sigma Z - \sigma^2/2)$ ($Z \sim \mathcal{N}(0,1)$, $\mathbb{E}[B] = 1$) and $\mathrm{Wi}_{\mathrm{brk},i} = S_{\mathrm{eff}}\,\mathrm{Wi}_{\mathrm{cur}}\,4^{-i}$. **Crucially, the physical scaling of $\mathrm{Wi}_{\mathrm{brk},i}$ with $C_f/C_{f,N} = 1 - DR$ depends on both the operating mode and whether the legacy `sqrt(Cf/Cf_N)` factor is included:**

- **Physical wall-shear-rate baseline (`fb = 1`, `StrainRule::UnitFb`):**
  - *Fixed `Re_tau`* (constant pressure gradient): $u_\tau$ and the wall strain rate $\dot{\gamma}_w = u_\tau^2/\nu$ are strictly constant as drag reduction decays, so $S_{\mathrm{eff}} = 1$ and $\mathrm{Wi}_{\mathrm{brk}} = \mathrm{Wi}_N (C_f/C_{f,N})^0$ (**power `0`**, zero friction-dependent feedback). The deterministic ($\sigma = 0$) threshold is simply $\mathrm{Wi}_N \le 20$: at `Re_tau = 2000`, `Wi = 12` gives exact `dDR = 0`, whereas `Wi = 24` (`> 20`) decays deterministically (`dDR = -0.1993`).
  - *Fixed bulk `Re_b`* (constant flow rate): Since $C_f = 2(u_\tau/U_b)^2 = 2(\mathrm{Re}_\tau/\mathrm{Re}_b)^2$, we have $(\mathrm{Re}_\tau/\mathrm{Re}_{\tau,N})^2 = C_f/C_{f,N} = 1 - DR$, so $\mathrm{Wi}_\tau = \tau_p u_\tau^2/\nu = \mathrm{Wi}_N (C_f/C_{f,N})^1$ (**power `1`**, genuine physical feedback!). With `fb = 1`, the deterministic threshold is $\mathrm{Wi}_N (1 - DR_0) \le 20$ (satisfied at `Wi_N = 12, 24, 48`, exceeded at `Wi_N = 96` where `Wi_eff(0) = 26.55`).
- **Assumed legacy `solve.cpp` strain rule (`fb = sqrt(Cf/Cf_N)`, `StrainRule::LegacySqrtCf`):**
  - At fixed `Re_tau`, `solve.cpp` line 137 multiplies $\mathrm{Wi}_N$ by $S_{\mathrm{eff}} = \sqrt{C_f/C_{f,N}} = \sqrt{1 - DR}$ (**power `1/2`**), even though $u_\tau^2/\nu$ does not vary (and bulk shear rate $U_b/h \propto C_f^{-1/2}$ actually *decreases* as DR is lost). Thus the following statements are **properties of that assumed strain rule, not physical wall-shear-rate feedback**: (i) the shifted deterministic threshold $\mathrm{Wi} \le 20/\sqrt{1 - DR_0}$ (`33.86` at `Wi=12`, `40.16` at `Wi=24`, making both `Wi = 12` and `Wi = 24` strictly burst-driven *only* under `legacy_sqrtcf`), and (ii) the sigmoidal self-acceleration / `+52.2%` coupled-vs-frozen gain at `Wi = 96` (since $\mathrm{d}\sqrt{1-DR}/\mathrm{d}DR = -\frac{1}{2\sqrt{1-DR}} < 0$).
  - Applying `sqrt(Cf/Cf_N)` on top of `Wi_eff = Wi_N (Cf/Cf_N)` at fixed `Re_b` (as Revision 1 inadvertently did) double-counts friction reduction as power **`3/2`**. Revision 2 removes this extra factor in `src/solve_fixed.cpp` and forbids `fixed_reb` unless `StrainRule::UnitFb` is selected.

---

## Theorem 4 — Grid-Resolution Error Taxonomy and Baselines (`exp1_grid_baseline.json`)

| `Re_tau` | `Unif256` $\Delta y^+$ | `Unif256` $C_{f,N}$ (err vs `Log2048`) | `Cos256` $\Delta y_0^+$ | `Cos256` $C_{f,N}$ (err vs `Log2048`) | `Log2048` $C_{f,N}$ | Dean (1978) $C_f$ | Virk MDR $C_f$ (`DR_MDR` vs vD) |
|---:|---:|---|---:|---|---:|---:|---|
| 600 | 2.344 | `0.0064791` (`+0.008%`) | 0.023 | `0.0064811` (`+0.040%`) | `0.0064785` | `0.0060581` | `0.0009347` (`0.8557`) |
| 2000 | 7.812 | `0.0046333` (`−1.324%`) | 0.075 | `0.0047011` (`+0.119%`) | `0.0046955` | `0.0043066` | `0.0005507` (`0.8827`) |
| 5186 | 20.258 | `0.0043117` (`+14.007%`) | 0.195 | `0.0037925` (`+0.280%`) | `0.0037819` | `0.0033033` | `0.0003924` (`0.8962`) |

- **Why `Cf_N` dominates `DR_0` grid bias:** At `Re_tau = 2000, Wi = 12, m = 1, c = 0.45`, `Unif256` underpredicts `Cf_N` by `−1.324%` (`−0.00473` bias in `DR_0`), whereas polymeric `Cf_1` changes by only `+0.01%` because eddy-viscosity suppression thickens and smooths the viscous sublayer. At `Re_tau = 5186` (LM5200 DNS scale, `Re_b ≈ 1.25×10^5`, Lee & Moser 2015), `Unif256` skips the viscous sublayer entirely and biases `DR_0` by **`+0.05088` (+5.09 pp)**, cut **96×** to `+0.00053` by `Cos256`.
- **`dy`-weighted vs unweighted `virkRMSE`:** At `Re_tau = 2000, Wi = 12`, unweighted `Log2048` gives `13.525` vs `Unif256`'s `17.686` solely from dense near-wall sampling; exact `dy`-weighted integration gives `17.662` vs `17.686` (`0.14%` difference).
- **Physical baseline gap:** Wall-resolved van Driest (`kappa = 0.41, A+ = 26`, no wake modification) overpredicts Dean (1978) `0.073 (2 Re_b)^(-1/4)` by `+9.03%` at `Re_tau = 2000` (`0.0046955` vs `0.0043066`) and `+14.49%` at `Re_tau = 5186` (`0.0037819` vs `0.0033033`).

---

## Controlled Experiment Summary (`Re_tau = 2000`, `512` reps per case)

### Exp 3 — Constitutive Closure Ablation (`exp3_closure_ablation.json`)

These runs hold `solve.cpp`'s assumed `legacy_sqrtcf` strain rule (`fb = sqrt(Cf/Cf_N)`) fixed so `legacy_unif_moment` remains directly comparable to the archived shards (`max|z| = 0.90`). Parentheses show `mom − alt` (positive: `cos_moment` exceeds that weighting; negative: `cos_moment` falls below it). Note the weighting-dependent discrepancy and **sign reversal at `Wi = 48`**: `cos_moment` lies `7.74 pp` *below* `unit` and `2.62 pp` *below* `zimm_good`, yet `2.73 pp` *above* `rouse`; at `Wi = 96`, `mom − unit = −22.23 pp` shrinks to `mom − rouse = −2.76 pp`.

| Closure | `Wi=12` `DR475` | `Wi=24` `DR475` | `Wi=48` `DR475` | `Wi=96` `DR475` | `max\|sum f - 1\|` |
|---|---:|---:|---:|---:|---:|
| `legacy_unif_moment` | `0.6185` | `0.5871` | `0.5234` | `0.3429` | `2.2e-15` |
| `cos_moment` | `0.6245` | `0.5955` | `0.5312` | `0.3515` | `2.7e-15` |
| `cos_poly_unit` | `0.5945` (`+3.01 pp`) | `0.5623` (`+3.31 pp`) | `0.6085` (`−7.74 pp`) | `0.5738` (`−22.23 pp`) | `2.1e-15` |
| `cos_poly_rouse` | `0.6037` (`+2.08 pp`) | `0.5233` (`+7.22 pp`) | `0.5039` (`+2.73 pp`) | `0.3791` (`−2.76 pp`) | `2.0e-15` |
| `cos_poly_zimm_good` | `0.6050` (`+1.95 pp`) | `0.5531` (`+4.23 pp`) | `0.5574` (`−2.62 pp`) | `0.4719` (`−12.04 pp`) | `2.4e-15` |

*Cross-check without `sqrt(Cf/Cf_N)` (`fb = 1`, `data/unitfb_diag.json`):* Both the `Wi = 48` sign reversal (`mom=0.4175`, `unit=0.4671` [`−4.96 pp`], `zimm=0.4395` [`−2.20 pp`], `rouse=0.3822` [`+3.53 pp`]) and the `Wi = 96` hierarchy (`mom=0.3083`, `unit=0.4780` [`−16.97 pp`], `zimm=0.4085` [`−10.02 pp`], `rouse=0.3247` [`−1.63 pp`]) persist qualitatively.

### Exp 4 — Midpoint vs Ziff–McGrady Random Scission & `L_min` Cutoff (`exp4_scission_kernel.json`)

These runs likewise use the assumed `legacy_sqrtcf` rule (`fb = sqrt(Cf/Cf_N)`); `fb = 1` cross-checks follow below. In `src/solve_fixed.cpp`, `band_of_m(m)` partitions `m in [1, 2048]` into dyadic bands `0: m=2048`, `1: [1024,2047]`, `2: [512,1023]`, `3: [256,511]`, ..., `11: m=1`. Thus total mass **strictly below** `L_min = L_0/4` (`m < 512`) is the sum of **bands 3–11** (`sum(final_band_mass[3:])`), not band 3 alone.

- Reflecting the exact `3/2` initial moment-decay ratio (Theorem 2), random uniform-bond scission preserves substantially higher `DR475` and `m2` than midpoint halving across all `Wi`:
  - `moment`, `Wi=24`: `DR475 = 0.6598` vs `0.5955` (`+6.43 pp`), `m2 = 0.5347` vs `0.3717` (`+43.9%`).
  - `rouse`, `Wi=24`: `DR475 = 0.6237` vs `0.5233` (`+10.04 pp`).
  - `moment`, `Wi=96`: `DR475 = 0.4011` vs `0.3515` (`+4.96 pp`); band-2 mass `0.573` (random, `0.308` in band 3 alone and **`0.412` (`41.2%`) total across bands 3–11**) vs `0.916` (midpoint, `0.041` in band 3 and `0.041` total across bands 3–11).
- Adding a fracture cutoff `m_min = 512` (`L_min = L_0/4`, preventing chains with `m <= 512` from breaking) eliminates midpoint leakage at `Wi=96` (`b3..11: 0.041 -> 0.000`, `DR475: 0.3515 -> 0.3569`), whereas **random scission still deposits `41.2%` total mass strictly below `L_min` (`sum(b3..11) = 0.4120`: `30.9%` in band 3 `[L_0/8, L_0/4)` alone plus `10.3%` in bands 4–11)** from asymmetric cuts of surviving chains with `m > 512`.
- *Cross-check without `sqrt(Cf/Cf_N)` (`fb = 1`, `data/unitfb_diag.json`):* At `Wi = 24`, random retains `+2.24 pp` higher `DR475` (`0.5241` vs `0.5017`). At `Wi = 96` with cutoff `m_min = 512`, midpoint leakage remains `0.0000` (`DR475 = 0.3288`), while random scission deposits **`57.7%`** total mass strictly below `L_0/4` (`b3..11 = 0.5774`, `43.3%` in band 3 alone; `DR475 = 0.3252`).

### Exp 5 — Strain-Rule Comparison, Intermittency, and Fixed-`Re_b` vs Fixed-`Re_tau` (`exp5_feedback_intermittency.json`)

All configurations use `Cos256`, `Moment` closure, `Midpoint` kernel, `512` CRN reps/case, and `max|sum f - 1| <= 2.89e-15`. Table reports `Re_tau,N = 2000` side by side **without** (`fb = 1`, physical wall-shear-rate scaling) and **with** (`fb = sqrt(Cf/Cf_N)`, assumed legacy `solve.cpp` line-137 rule) the extra friction factor:

| Configuration | `strain_rule` | `Cf/Cf_N` exp. | `Wi=12` `dDR` (`m2`) | `Wi=24` `dDR` (`m2`) | `Wi=48` `dDR` (`m2`) | `Wi=96` `dDR` (`m2`) |
|---|---|---:|---:|---:|---:|---:|
| `unitfb_bursty_fixed_retau` | `unit_fb` (`fb=1`) | `0` | `−0.1104` (`0.449`) | `−0.2504` (`0.226`) | `−0.3870` (`0.116`) | `−0.5228` (`0.0568`) |
| `unitfb_det_fixed_retau` | `unit_fb` (`fb=1`) | `0` | `0.0000` (`1.000`) | `−0.1993` (`0.293`) | `−0.2255` (`0.250`) | `−0.4695` (`0.0740`) |
| `unitfb_bursty_fixed_reb` | `unit_fb` (`fb=1`) | **`1`** | `−0.0078` (`0.864`) | `−0.0558` (`0.536`) | `−0.1834` (`0.238`) | **`−0.3305`** (`0.1144`) |
| `unitfb_det_fixed_reb` | `unit_fb` (`fb=1`) | **`1`** | `0.0000` (`1.000`) | `0.0000` (`1.000`) | `0.0000` (`1.000`) | `−0.1869` (`0.250`) |
| `legacy_sqrtcf_bursty_fixed_retau` | `legacy_sqrtcf` | `1/2` | `−0.0266` (`0.799`) | `−0.1567` (`0.372`) | `−0.2734` (`0.198`) | `−0.4797` (`0.0706`) |
| `legacy_sqrtcf_det_fixed_retau` | `legacy_sqrtcf` | `1/2` | `0.0000` (`1.000`) | `0.0000` (`1.000`) | `−0.2178` (`0.260`) | `−0.2126` (`0.250`) |
| `legacy_sqrtcf_frozen_fixed_retau` | `legacy_frozen_sqrtcf` | `0` | `−0.0251` (`0.808`) | `−0.1212` (`0.452`) | `−0.2344` (`0.239`) | `−0.3152` (`0.1530`) |

- **Corrected fixed-`Re_b` vs fixed-`Re_tau` comparison (`fb = 1` for both, power `1` vs power `0`):** At `Re_tau,N = 2000, Wi_N = 96`, constant flow rate lowers initial `Re_tau` to `1051.8` (`DR0 = 0.7234`, climbing to `1557.9` at `t = 475`, `DR475 = 0.3929`) and cuts DR loss from **`−0.5228`** (fixed `Re_tau`) to **`−0.3305`** (fixed `Re_b`) — a ratio of **`1.58×`** (with `m2` **`2.02×` higher**, `0.1144` vs `0.0568`, and `1.29×` delayed peak step rate: `dDR/25: −0.03383 -> −0.04352` at `t = 50..75`, vs monotonically decelerating from `−0.20485` at fixed `Re_tau`). At `Wi_N = 48`, the ratio is `2.11×` (`−0.3870` vs `−0.1834`). This supersedes Revision 1's erroneous power-`3/2` run (`−0.2095`, `2.29×`), which double-counted `sqrt(Cf/Cf_N)` on top of `Wi_eff = Wi_N (Cf/Cf_N)`. Under `unitfb_det_fixed_reb` (`sigma = 0`), true physical `Wi_eff = Wi_N (1 - DR)` reduction keeps `Wi_N = 12, 24, 48` at exact `dDR = 0.0000` (`Wi_eff(0) <= 16.11 <= 20`) and at `Wi_N = 96` yields a `1.83×` delayed acceleration (`−0.01988 -> −0.03643` at `t = 75..100`) arresting at `m2 = 0.2500` (`dDR = −0.1869`).
- **Intermittency & assumed `sqrt(Cf/Cf_N)` strain rule at fixed `Re_tau`:** Without `sqrt(Cf/Cf_N)` (`fb = 1`), wall shear rate is constant (zero feedback); `unitfb_det_fixed_retau` gives `dDR = 0.0000` at `Wi = 12`, **`−0.1993` at `Wi = 24`** (`m2 = 0.2934`), `−0.2255` at `Wi = 48` (arresting at `m2 = 0.2500`), and `−0.4695` at `Wi = 96`. Only under the **assumed legacy `solve.cpp` `sqrt(Cf/Cf_N)` rule** do `Wi = 12, 24` both give `dDR = 0.0000`, does `Wi = 48` show a `4.3×` sigmoidal avalanche (`−0.00446 -> −0.01917` at `t = 250..275`), and does coupled vs frozen `sqrt(Cf/Cf_N)` produce `+16.44 pp` extra loss at `Wi = 96` (`−0.4797` vs `−0.3152`, **`+52.2%`**, `m2: 0.1530 -> 0.0706`). Note that relative to `fb = 1` (`−0.5228`), the `sqrt(Cf/Cf_N) < 1` damping reduces *total* decay at fixed `Re_tau`.

### Exp 6 — Decay-Law Model Selection (`exp6_decay_fits.json`)

Fitting $y(t) = DR(t)/DR(0)$ across `exp`, `plateau_exp`, `kww` ($\exp(-(t/\tau)^\beta)$), and `power_law` on the legacy-`sqrt(Cf/Cf_N)` `exp3`/`exp4` trajectories yields a **compressed-to-stretched crossover**:

- At `Wi = 12, 24`, the assumed `sqrt(Cf/Cf_N)` rule yields **compressed** exponentials ($\beta = 1.065\text{–}1.227$ midpoint, `1.009–1.060` random) where `kww` wins every case (`RMSE = 0.00012–0.00181`).
- At `Wi = 48, 96`, multi-scale depletion yields **stretched** exponentials ($\beta = 0.569\text{–}0.693$ midpoint, `0.677–0.896` random), and `plateau_exp` reduces RMSE by up to **10.4×** over pure exponential (`random_unbounded_moment, Wi = 96`: `0.00454` vs `0.04732`, `y_inf = 0.445, tau = 182.4`).
- *Sensitivity to `fb = 1` (computed with `src/fit_decay.py` functions on `exp5` `Re_tau = 2000` trajectories):* At fixed `Re_tau` with `fb = 1`, `Wi = 12` is nearly exponential ($\beta = 1.036$, `exp` beats `kww`: `0.00075` vs `0.00093`) and **`Wi = 24` is already stretched ($\beta = 0.568$)**, dropping to `0.424` (`Wi = 48`) and `0.394` (`Wi = 96`). At fixed `Re_b` with `fb = 1` (genuine physical `Wi_eff = Wi_N (1 - DR)` feedback), the compressed-to-stretched crossover reappears cleanly: $\beta = 1.065$ (`Wi = 12`), $1.151$ (`Wi = 24`), $0.918$ (`Wi = 48`), and $0.637$ (`Wi = 96`).

## Relation to Literature

- **Virk (1975)** (`10.1002/aic.690210402`) defines the MDR benchmark $11.7 \ln y^+ - 17.0$.
- **Ziff & McGrady (1985)** (`10.1088/0305-4470/18/15/026`) provide the exact random-scission kinetics benchmarked in `exp2` and extended to coupled `M=2048` flow feedback in `exp4`.
- **Odell & Keller (1986)** (`10.1002/polb.1986.090240901`) establish midpoint fracture and minimum chain-length thresholds motivating our `m_min = 512` ablation.
- **Vincenzi et al. (2021)** (`10.1017/jfm.2020.1092`), **Brandfellner et al. (2024)** (`10.1016/j.jnnfm.2024.105185`), and **Serafini et al. (2025)** (`10.1017/jfm.2024.1110`) highlight why the full polydisperse MWD (especially the high-MW tail) — rather than a single average moment — governs drag reduction and degradation.
- **Pereira (2016), Chapter 7 (pp. 153–161) and Pereira, Mompean & Soares (2018)** (`10.1016/j.jnnfm.2018.03.007`, *J. Non-Newtonian Fluid Mech.* **256**, 1–7; closed-access publisher PDF not inspected, metadata verified via Crossref/`doi.org`, technical description taken from the directly inspected open dissertation Chapter 7): Chapter 7 of Pereira (2016) is *not* merely experimental background — it performs a **3D direct numerical simulation (DNS)** of drag-reducing turbulent plane Couette flow of a viscoelastic FENE-P fluid (`Re_h = 1000`, `Wi_h = 10`, `beta_0 = 0.9`, domain `12π × 4π × 2`, grid `384 × 256 × 129`) with a local, advected-diffused scalar maximum extensibility field `L(x, y, z, t)` (initially `L_i = 30`, Eq. (7.1) with artificial diffusivity `k_L = 10^-6` and Dirichlet wall BC `L = L_i`). Every `10` s of physical time, wherever `tr(C/L_i^2) > 0.5`, `L` is reduced by `2%`, causing drag reduction to fall from `≈ 28%` to `DR_final ≈ 18%` at `t U_h / h ≈ 1800` as `<L/L_i>_{xyz}` declines from `1` to `≈ 0.7`, Q-criterion vortical/extensional structures grow, the mean velocity retreats toward the log law, and polymer–flow energy exchange (`E_x^+`) weakens sharply in the viscous sublayer (`0 < z+ < 5`).
  - **What this study adds (and what it lacks) relative to Pereira (2016) Ch. 7 / Pereira et al. (2018):** Hydrodynamically, our 1D quasi-steady mixing-length closure is strictly lower-fidelity — it has no 3D turbulence, no FENE-P conformation tensor, and no spatial transport of degraded molecules. Instead, whereas Pereira (2016) Ch. 7 simulates a single Couette DNS case with a *single local scalar* `L(x, y, z, t)` decremented by a fixed `2%` rule, our work isolates and audits the *scission population-balance and algebraic-closure layer*: (i) mass-conserving 12-bin midpoint (Bateman) vs `M = 2048` discrete monomer-space random uniform-bond scission (Ziff–McGrady 1985 `lambda = 1`, exact `3/2` initial moment-decay ratio, and `41.2%` vs `0.0%` asymmetric leakage below `L_min = L_0/4`), (ii) polydisperse bin-wise vs scalar moment-collapse crossover across `unit`/`zimm_good`/`rouse` weightings (and exact extension of `#4891`'s `c < 8` scalar uniqueness theorem to polydisperse spectra), (iii) clean separation of burst intermittency (`sigma = 0` vs `0.8`), assumed legacy `sqrt(Cf/Cf_N)` strain rule vs constant-wall-shear-rate (`fb = 1`), and operating mode (`fixed Re_tau` vs `fixed Re_b` with exact power-`1` `Cf/Cf_N` scaling), (iv) grid-resolution diagnostics up to `Re_tau = 5186`, and (v) decay-law crossover fits (`exp`, `plateau_exp`, `kww`, `power_law`).
- **Chen et al. (2025)** (`10.1063/5.0255309`), **Soares (2020)** (`10.1016/j.jnnfm.2019.104225`), **Pereira & Soares (2012)** (`10.1016/j.jnnfm.2012.05.001`), **Pereira, Andrade & Soares (2013)** (`10.1016/j.jnnfm.2013.09.008`), and **Elbing et al. (2009)** (`10.1007/s00348-009-0693-7`) frame the experimental and FENE-P pipe/double-gap degradation decay literature; **Lumley (1969)** (`10.1146/annurev.fl.01.010169.002055`), **van Driest (1956)** (`10.2514/8.3713`), **Dean (1978)** (`10.1115/1.3448633`), **Lee & Moser (2015)** (`10.1017/jfm.2015.268`), **White & Mungal (2008)** (`10.1146/annurev.fluid.40.111406.102156`), **Xi (2019)** (`10.1063/1.5129619`, `arXiv:1912.11524`), and **Dubief, Terrapon & Hof (2023)** (`10.1146/annurev-fluid-032822-025933`) provide the wall-bounded turbulence and viscoelastic drag-reduction background.
