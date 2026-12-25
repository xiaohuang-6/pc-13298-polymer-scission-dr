#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <numeric>
#include <random>
#include <sstream>
#include <stdexcept>
#include <string>
#include <vector>
#include <omp.h>

// Standalone repaired & extended coupled 1D channel mixing-length + polymer scission solver
// for Physics Commons PC-13298 (partial result; stylized RANS/population-balance model).
// Fixes/extensions relative to legacy solve.cpp polymer() (lines 115-144):
//   1. Wall-resolved cosine/log stretched grid (vs uniform N=256 where dy+=7.8125 at Re_tau=2000)
//   2. Machine-precision bisection (52 iterations vs 24 iterations)
//   3. Exact dy-weighted L2 Virk MDR RMSE reported at both t=0 and t=475 (vs unweighted error.back())
//   4. True polydisperse bin-wise viscoelastic closures (unit, Rouse, Zimm good-solvent)
//      vs single-scalar moment collapse
//   5. Exact M=2048 discrete monomer-space O(M) backward-sweep random uniform-bond scission
//      (Ziff & McGrady 1985 discrete analogue) alongside exact binary midpoint scission
//      and optional finite minimum chain-length floor L_min
//   6. Ablations for lognormal intermittency (sigma=0.8 vs 0), assumed legacy sqrt(Cf/Cf_N)
//      strain rule vs physical constant-wall-shear-rate (fb=1) baseline, and operating condition
//      (fixed Re_tau vs fixed bulk Re_b with Wi_eff = Wi_N * (Re_tau/Re_tau_N)^2 = Wi_N * Cf/Cf_N)
//   7. Exact analytic benchmarks: Bateman midpoint ODE & Ziff-McGrady lambda=1 random scission

namespace {

constexpr int M_MAX = 2048;        // 2^11 monomers -> exact 12 dyadic levels m = 2048, 1024, ..., 1
constexpr int N_BANDS = 12;        // dyadic bins i=0..11 corresponding to L_i/L_0 = 2^-i
constexpr int N_QUAD = 24;         // log-compressed bins for fast polydisperse stress evaluation
constexpr double KAPPA = 0.41;
constexpr double A_PLUS = 26.0;
constexpr double VIRK_A = 11.7;
constexpr double VIRK_B = 17.0;
constexpr double SUPP_COEFF = 18.0;
constexpr double SHEAR_THIN = 0.01;
constexpr double SCISS_RATE = 0.03;
constexpr double SCISS_THRESH = 20.0;
constexpr double BURST_SIGMA = 0.8; // -0.5*sigma^2 = -0.32 gives exact unit mean
constexpr double BURST_MU = -0.5 * BURST_SIGMA * BURST_SIGMA;

enum class GridType { Uniform, Cosine, Log };
enum class ClosureType { Moment, PolyUnit, PolyRouse, PolyZimmGood };
enum class KernelType { Midpoint, Random };
enum class StrainRule { UnitFb, LegacySqrtCf, LegacyFrozenSqrtCf };

inline const char* strain_rule_name(StrainRule sr) {
    if (sr == StrainRule::UnitFb) return "unit_fb";
    if (sr == StrainRule::LegacySqrtCf) return "legacy_sqrtcf";
    return "legacy_frozen_sqrtcf";
}

inline double wi_cf_exponent(StrainRule sr, bool fixed_reb) {
    if (fixed_reb) return (sr == StrainRule::UnitFb) ? 1.0 : 1.5;
    if (sr == StrainRule::LegacySqrtCf) return 0.5;
    return 0.0;
}

struct Grid {
    int N = 0;
    double Re = 0.0;
    std::vector<double> y, dy, lmix, tau;
};

Grid make_grid(double Re, int N, GridType type, double y_min = 0.01) {
    Grid g;
    g.N = N;
    g.Re = Re;
    g.y.resize(N);
    g.dy.resize(N);
    g.lmix.resize(N);
    g.tau.resize(N);
    if (type == GridType::Uniform) {
        double h = Re / N;
        for (int i = 0; i < N; ++i) {
            g.y[i] = (i + 0.5) * h;
            g.dy[i] = h;
        }
    } else if (type == GridType::Cosine) {
        double prev = 0.0;
        for (int i = 0; i < N; ++i) {
            double next = Re * 0.5 * (1.0 - std::cos(M_PI * (i + 1) / N));
            g.y[i] = 0.5 * (prev + next);
            g.dy[i] = next - prev;
            prev = next;
        }
    } else {
        double r = std::pow(Re / y_min, 1.0 / (N - 1));
        double prev = 0.0;
        for (int i = 0; i < N; ++i) {
            double next = (i == N - 1) ? Re : y_min * std::pow(r, i);
            g.y[i] = 0.5 * (prev + next);
            g.dy[i] = next - prev;
            prev = next;
        }
    }
    for (int i = 0; i < N; ++i) {
        g.lmix[i] = KAPPA * g.y[i] * (1.0 - std::exp(-g.y[i] / A_PLUS));
        g.tau[i] = 1.0 - g.y[i] / Re;
    }
    return g;
}

struct ProfileResult {
    double Cf = 0.0;
    double Ub = 0.0;
    double Uc = 0.0;
    double virk_rmse_uw = 0.0;
    double virk_rmse_dyw = 0.0;
};

struct SpecBin {
    double weight = 0.0; // mass fraction in bin
    double x = 1.0;      // representative L / L_0
    double wi_fac = 1.0; // tau_i / tau_0 = x^tau_exp
    double amp_fac = 1.0;// stress/modulus weight per mass fraction = x^amp_exp
};

inline double closure_tau_exp(ClosureType ct) {
    return (ct == ClosureType::PolyZimmGood) ? 1.8 : 2.0;
}

inline double closure_amp_exp(ClosureType ct) {
    if (ct == ClosureType::PolyRouse) return 1.0;
    if (ct == ClosureType::PolyZimmGood) return 0.8;
    return 0.0;
}

// Compute effective scalar moment for ClosureType::Moment or compressed spectrum for polydisperse modes.
ProfileResult solve_profile(const Grid& g, double Wi, double c, ClosureType ct,
                            double moment, const SpecBin* bins, int nbins, int n_bisect) {
    double u = 0.0, mean = 0.0;
    double diff_uw = 0.0, diff_dyw = 0.0, wsum = 0.0;
    int n_virk = 0;
    const double inv_Re = 1.0 / g.Re;
    const bool is_moment = (ct == ClosureType::Moment);

    double s_prev = 0.5;
    for (int i = 0; i < g.N; ++i) {
        const double y = g.y[i], dy = g.dy[i], l = g.lmix[i], tau = g.tau[i];
        const double l2 = l * l;
        double lo = 0.0, hi = 1.0;
        double s = 0.5 * (lo + hi);
        if (n_bisect <= 30) {
            // Preserve exact legacy bisection count (e.g., 24 iterations)
            for (int j = 0; j < n_bisect; ++j) {
                s = 0.5 * (lo + hi);
                double stress = 0.0;
                if (is_moment) {
                    const double w = Wi * s;
                    const double w2 = w * w;
                    stress = s * (1.0 + moment * c / (1.0 + SHEAR_THIN * w2))
                           + l2 * s * s / (1.0 + moment * SUPP_COEFF * w2 / (1.0 + w2));
                } else {
                    double visc_p = 0.0, supp = 0.0;
                    for (int b = 0; b < nbins; ++b) {
                        const double wb = Wi * bins[b].wi_fac * s;
                        const double wb2 = wb * wb;
                        const double wa = bins[b].weight * bins[b].amp_fac;
                        visc_p += wa * c / (1.0 + SHEAR_THIN * wb2);
                        supp += wa * SUPP_COEFF * wb2 / (1.0 + wb2);
                    }
                    stress = s * (1.0 + visc_p) + l2 * s * s / (1.0 + supp);
                }
                if (stress > tau) hi = s;
                else lo = s;
            }
        } else {
            // Safeguarded Newton-Raphson to machine precision (exact monotone root)
            double s_init = (i == 0) ? std::min(0.99, tau) : s_prev;
            s = std::clamp(s_init, 1e-12, 1.0 - 1e-12);
            for (int j = 0; j < 24; ++j) {
                double fval = 0.0, df = 0.0;
                if (is_moment) {
                    const double w = Wi * s;
                    const double w2 = w * w;
                    const double x2 = SHEAR_THIN * w2;
                    const double d1 = 1.0 + x2;
                    const double visc = 1.0 + moment * c / d1;
                    const double dvisc_ds = moment * c * (1.0 - x2) / (d1 * d1);
                    const double one_w2 = 1.0 + w2;
                    const double supp = moment * SUPP_COEFF * w2 / one_w2;
                    const double dsupp_ds = moment * SUPP_COEFF * 2.0 * Wi * w / (one_w2 * one_w2);
                    const double D = 1.0 + supp;
                    fval = s * visc + l2 * s * s / D;
                    df = (1.0 + dvisc_ds) + l2 * (2.0 * s * D - s * s * dsupp_ds) / (D * D);
                } else {
                    double visc_p = 0.0, dvisc_p = 0.0, supp = 0.0, dsupp = 0.0;
                    for (int b = 0; b < nbins; ++b) {
                        const double wib = Wi * bins[b].wi_fac;
                        const double wb = wib * s;
                        const double wb2 = wb * wb;
                        const double xb2 = SHEAR_THIN * wb2;
                        const double d1 = 1.0 + xb2;
                        const double ow2 = 1.0 + wb2;
                        const double wa = bins[b].weight * bins[b].amp_fac;
                        visc_p += wa * c / d1;
                        dvisc_p += wa * c * (1.0 - xb2) / (d1 * d1);
                        supp += wa * SUPP_COEFF * wb2 / ow2;
                        dsupp += wa * SUPP_COEFF * 2.0 * wib * wb / (ow2 * ow2);
                    }
                    const double D = 1.0 + supp;
                    fval = s * (1.0 + visc_p) + l2 * s * s / D;
                    df = (1.0 + dvisc_p) + l2 * (2.0 * s * D - s * s * dsupp) / (D * D);
                }
                const double err = fval - tau;
                if (err > 0.0) hi = s;
                else lo = s;
                if (std::abs(err) <= 1e-13 * (1.0 + tau) || (hi - lo) <= 1e-14) break;
                double s_new = (df > 0.0) ? (s - err / df) : 0.5 * (lo + hi);
                if (s_new <= lo || s_new >= hi) s_new = 0.5 * (lo + hi);
                s = s_new;
            }
            lo = s;
            s_prev = s;
        }
        const double up = u + 0.5 * dy * lo;
        u += dy * lo;
        mean += up * dy * inv_Re;
        if (y > 40.0 && y < 0.35 * g.Re) {
            const double e = up - VIRK_A * std::log(y) + VIRK_B;
            diff_uw += e * e;
            diff_dyw += e * e * dy;
            wsum += dy;
            ++n_virk;
        }
    }
    ProfileResult res;
    res.Cf = 2.0 / (mean * mean);
    res.Ub = mean;
    res.Uc = u;
    res.virk_rmse_uw = (n_virk > 0) ? std::sqrt(diff_uw / n_virk) : 0.0;
    res.virk_rmse_dyw = (wsum > 0.0) ? std::sqrt(diff_dyw / wsum) : 0.0;
    return res;
}

// Precompute normalized Cosine grid intervals eta in [0,1] for allocation-free fixed-Re_b solves.
struct CosUnit {
    std::vector<double> eta, deta;
};

CosUnit make_cos_unit(int N) {
    CosUnit cu;
    cu.eta.resize(N);
    cu.deta.resize(N);
    double prev = 0.0;
    for (int i = 0; i < N; ++i) {
        double next = 0.5 * (1.0 - std::cos(M_PI * (i + 1) / N));
        cu.eta[i] = 0.5 * (prev + next);
        cu.deta[i] = next - prev;
        prev = next;
    }
    return cu;
}

void fill_cos_grid(Grid& g, const CosUnit& cu, double Re) {
    g.Re = Re;
    const double inv_Re = 1.0 / Re;
    for (int i = 0; i < g.N; ++i) {
        double y = Re * cu.eta[i];
        g.y[i] = y;
        g.dy[i] = Re * cu.deta[i];
        g.lmix[i] = KAPPA * y * (1.0 - std::exp(-y / A_PLUS));
        g.tau[i] = 1.0 - y * inv_Re;
    }
}

// Solve fixed bulk Reynolds number Re_b = Re_tau * Ub+(Re_tau, Wi_eff) where
// Wi_eff = Wi_N * (Re_tau / Re_tau_N)^2 = Wi_N * (Cf / Cf_N) (power 1 in Cf/Cf_N).
struct FixedRebResult {
    double Re_tau = 0.0;
    double Wi_eff = 0.0;
    ProfileResult prof;
};

FixedRebResult solve_fixed_reb(double Re_b, double Re_tau_N, double Wi_N, double c,
                               ClosureType ct, double moment, const SpecBin* bins, int nbins,
                               const CosUnit& cu, Grid& work, int n_bisect, double hint_rt = -1.0) {
    // Re_tau * Ub+(Re_tau, Wi_eff) is strictly increasing with Re_tau.
    // Use tight verified warm-start bracket when hint_rt > 0, else [40, 1.02 * Re_tau_N],
    // then safeguarded secant/bisection to relative tolerance 1e-10.
    const double inv_rn = 1.0 / Re_tau_N;
    auto eval = [&](double rt, FixedRebResult& dst) {
        double frac = rt * inv_rn;
        double wi_eff = Wi_N * frac * frac;
        fill_cos_grid(work, cu, rt);
        ProfileResult pr = solve_profile(work, wi_eff, c, ct, moment, bins, nbins, n_bisect);
        dst = {rt, wi_eff, pr};
        return rt * pr.Ub - Re_b;
    };

    double lo = 40.0, hi = Re_tau_N * 1.02;
    double flo = 0.0, fhi = 0.0;
    FixedRebResult out, out_lo, out_hi;
    bool have_bounds = false;
    if (hint_rt > 45.0 && hint_rt < Re_tau_N * 1.01) {
        double hlo = std::max(40.0, hint_rt * 0.99);
        double hhi = std::min(Re_tau_N * 1.02, hint_rt * 1.02);
        flo = eval(hlo, out_lo);
        if (flo <= 0.0) {
            fhi = eval(hhi, out_hi);
            if (fhi >= 0.0) {
                lo = hlo; hi = hhi; have_bounds = true;
            } else {
                lo = hhi; flo = fhi; out_lo = out_hi;
                fhi = eval(hi, out_hi);
                have_bounds = (fhi >= 0.0);
            }
        } else {
            hi = hlo; fhi = flo; out_hi = out_lo;
            flo = eval(lo, out_lo);
            have_bounds = (flo <= 0.0);
        }
    }
    if (!have_bounds) {
        lo = 40.0; hi = Re_tau_N * 1.02;
        flo = eval(lo, out_lo);
        fhi = eval(hi, out_hi);
    }
    out = (std::abs(flo) < std::abs(fhi)) ? out_lo : out_hi;
    for (int it = 0; it < 36; ++it) {
        if ((hi - lo) <= 1e-9 * Re_tau_N) break;
        double mid = 0.5 * (lo + hi);
        if (fhi > flo) {
            double sec = lo - flo * (hi - lo) / (fhi - flo);
            // Safeguard secant strictly inside interior 5%..95% of bracket to guarantee convergence
            if (sec > lo + 0.02 * (hi - lo) && sec < hi - 0.02 * (hi - lo)) mid = sec;
        }
        double fmid = eval(mid, out);
        if (std::abs(fmid) <= 1e-10 * Re_b) break;
        if (fmid > 0.0) { hi = mid; fhi = fmid; out_hi = out; }
        else { lo = mid; flo = fmid; out_lo = out; }
    }
    return out;
}

struct MeanSE {
    double mean = 0.0, se = 0.0;
};

MeanSE summarize(const std::vector<double>& v) {
    const double n = static_cast<double>(v.size());
    double s = 0.0;
    for (double x : v) s += x;
    double m = s / n;
    if (v.size() < 2) return {m, 0.0};
    double s2 = 0.0;
    for (double x : v) {
        double d = x - m;
        s2 += d * d;
    }
    return {m, std::sqrt(s2 / ((n - 1.0) * n))};
}

struct RunConfig {
    std::string label;
    GridType grid = GridType::Cosine;
    int N_grid = 256;
    int n_bisect = 52;
    ClosureType closure = ClosureType::Moment;
    KernelType kernel = KernelType::Midpoint;
    int m_min = 1;            // 1 = no floor; 512 = L_min = L_0/4 (i_max=2)
    bool bursty = true;       // false => sigma = 0 (deterministic mean strain)
    StrainRule strain_rule = StrainRule::LegacySqrtCf;
    bool fixed_reb = false;   // false => fixed Re_tau; true => fixed bulk Re_b (requires UnitFb)
    bool indep_seed = false;  // false => CRN matching legacy solve.cpp
    int reps = 512;
    int n_steps = 500;
};

struct CaseSummary {
    int case_id = 0;
    int Re = 0;
    int Wi = 0;
    double CfN = 0.0;
    double max_mass_err = 0.0;
    double virk_t0 = 0.0;
    double virk_t475 = 0.0;
    double retau_t0 = 0.0;
    double retau_t475 = 0.0;
    std::array<MeanSE, 20> dr;
    std::array<MeanSE, 20> m2;
    std::array<MeanSE, 20> m1;
    std::array<MeanSE, 20> nrel;
    std::array<double, N_BANDS> final_band_mass{};
};

inline int band_of_m(int m) {
    // m in [1, 2048]. Exact dyadic level: m=2048->0, m in [1024,2047]->1, ..., m=1->11
    if (m == M_MAX) return 0;
    int b = 0;
    int hi = M_MAX;
    while (b < N_BANDS - 1 && m < hi / 2) {
        hi /= 2;
        ++b;
    }
    return std::min(N_BANDS - 1, b + 1);
}

// Fast stress-spectrum compression from M=2048 monomer mass vector f[1..2048].
// Midpoint-only runs only populate m = 2^(11-i), so exact 12-point spectrum has zero error.
// Random-scission runs compress into 24 fine bands (exact mass-weighted mean x in each band).
struct SpecTables {
    std::array<int, M_MAX + 1> q_of_m{};
    std::array<double, M_MAX + 1> x{}, x2{}, inv_x{}, x_tau{}, x_amp{}, inv_mm1{};
};

SpecTables make_spec_tables(ClosureType ct) {
    SpecTables t;
    const double tau_e = closure_tau_exp(ct);
    const double amp_e = closure_amp_exp(ct);
    const double log_max = std::log(static_cast<double>(M_MAX - 1));
    for (int m = 1; m <= M_MAX; ++m) {
        double x = static_cast<double>(m) / M_MAX;
        t.x[m] = x;
        t.x2[m] = x * x;
        t.inv_x[m] = 1.0 / x;
        t.x_tau[m] = std::pow(x, tau_e);
        t.x_amp[m] = std::pow(x, amp_e);
        t.inv_mm1[m] = (m >= 2) ? 1.0 / (static_cast<double>(m) * static_cast<double>(m - 1)) : 0.0;
        t.q_of_m[m] = (m == M_MAX) ? 0
                      : std::clamp(1 + static_cast<int>((N_QUAD - 1) * std::log(static_cast<double>(m)) / log_max), 1, N_QUAD - 1);
    }
    return t;
}

int build_spectrum(const std::vector<double>& f, bool midpoint_only, const SpecTables& tbl,
                   SpecBin* out, double& m1_out, double& m2_out, double& nrel_out) {
    double m1 = 0.0, m2 = 0.0, nrel = 0.0;

    if (midpoint_only) {
        int nb = 0;
        for (int i = 0; i < N_BANDS; ++i) {
            int m = M_MAX >> i;
            double w = f[m];
            if (w <= 0.0) continue;
            m1 += w * tbl.x[m];
            m2 += w * tbl.x2[m];
            nrel += w * tbl.inv_x[m];
            out[nb++] = {w, tbl.x[m], tbl.x_tau[m], tbl.x_amp[m]};
        }
        m1_out = m1; m2_out = m2; nrel_out = nrel;
        return nb;
    }

    std::array<double, N_QUAD> bw{}, bx{}, bwi{}, bamp{};
    for (int m = 1; m <= M_MAX; ++m) {
        double w = f[m];
        if (w <= 0.0) continue;
        m1 += w * tbl.x[m];
        m2 += w * tbl.x2[m];
        nrel += w * tbl.inv_x[m];
        int q = tbl.q_of_m[m];
        bw[q] += w;
        bx[q] += w * tbl.x[m];
        bwi[q] += w * tbl.x_tau[m];
        bamp[q] += w * tbl.x_amp[m];
    }
    int nb = 0;
    for (int q = 0; q < N_QUAD; ++q) {
        if (bw[q] <= 0.0) continue;
        double iw = 1.0 / bw[q];
        out[nb++] = {bw[q], bx[q] * iw, bwi[q] * iw, bamp[q] * iw};
    }
    m1_out = m1; m2_out = m2; nrel_out = nrel;
    return nb;
}

std::vector<CaseSummary> run_config(const RunConfig& cfg) {
    if (cfg.fixed_reb && cfg.strain_rule != StrainRule::UnitFb) {
        throw std::logic_error("fixed_reb requires StrainRule::UnitFb to avoid double-counting Cf/Cf_N");
    }
    std::vector<CaseSummary> results(8);
    const SpecTables tbl = make_spec_tables(cfg.closure);
    const CosUnit cos_unit = make_cos_unit(cfg.N_grid);
    const auto& xval = tbl.x;
    const auto& x2val = tbl.x2;

    for (int cid = 0; cid < 8; ++cid) {
        const int a = cid % 4;
        const int b = cid / 4;
        const double Re = b ? 2000.0 : 600.0;
        const double Wi = 12.0 * std::pow(2.0, a);

        Grid g0 = make_grid(Re, cfg.N_grid, cfg.grid);
        ProfileResult base = solve_profile(g0, Wi, 0.3, ClosureType::Moment, 0.0, nullptr, 0, cfg.n_bisect);
        const double CfN = base.Cf;
        const double Re_b = Re * base.Ub;

        const int R = cfg.reps;
        std::vector<std::array<double, 20>> all_dr(R), all_m2(R), all_m1(R), all_nrel(R);
        std::vector<double> all_vt0(R), all_vt475(R), all_rt0(R), all_rt475(R), all_merr(R);
        std::vector<std::array<double, N_BANDS>> all_bands(R);

        #pragma omp parallel for schedule(dynamic, 4)
        for (int rep = 0; rep < R; ++rep) {
            uint64_t seed = 1000003ULL * 13298ULL + static_cast<uint64_t>(rep)
                          + (cfg.indep_seed ? 1000000007ULL * static_cast<uint64_t>(cid + 1) : 0ULL);
            std::mt19937_64 rng(seed);
            std::normal_distribution<double> normal;
            auto U = [&]() { return std::generate_canonical<double, 53>(rng); };
            const double c = 0.3 + 0.3 * U();

            std::vector<double> f(M_MAX + 1, 0.0), cum;
            if (cfg.kernel == KernelType::Random) cum.assign(M_MAX + 2, 0.0);
            f[M_MAX] = 1.0;

            Grid work_grid;
            if (cfg.fixed_reb) {
                work_grid.N = cfg.N_grid;
                work_grid.y.resize(cfg.N_grid);
                work_grid.dy.resize(cfg.N_grid);
                work_grid.lmix.resize(cfg.N_grid);
                work_grid.tau.resize(cfg.N_grid);
            }

            double strain_scale_frozen = 1.0;
            double max_merr = 0.0;
            double vt0 = 0.0, vt475 = 0.0, rt0 = Re, rt475 = Re;
            double prev_m2 = -1.0;
            double prev_Cf = 0.0, prev_virk = 0.0, prev_re = Re, prev_wi = Wi;
            SpecBin spec[N_QUAD];
            const bool mid_only = (cfg.kernel == KernelType::Midpoint);
            const bool can_cache_m2 = (cfg.closure == ClosureType::Moment);
            const int stride = cfg.n_steps / 20;

            for (int t = 0; t < cfg.n_steps; ++t) {
                double m1 = 0.0, m2 = 0.0, nrel = 0.0;
                int nb = 0;
                if (cfg.closure == ClosureType::Moment && mid_only) {
                    for (int i = 0; i < N_BANDS; ++i) {
                        int m = M_MAX >> i;
                        double w = f[m];
                        m1 += w * xval[m];
                        m2 += w * x2val[m];
                        nrel += w / xval[m];
                    }
                } else {
                    nb = build_spectrum(f, mid_only, tbl, spec, m1, m2, nrel);
                }

                double Cf = 0.0, virk = 0.0, re_cur = Re, wi_cur = Wi;
                if (can_cache_m2 && m2 == prev_m2) {
                    Cf = prev_Cf; virk = prev_virk; re_cur = prev_re; wi_cur = prev_wi;
                } else if (cfg.fixed_reb) {
                    FixedRebResult fr = solve_fixed_reb(Re_b, Re, Wi, c, cfg.closure, m2, spec, nb,
                                                        cos_unit, work_grid, cfg.n_bisect,
                                                        (prev_m2 >= 0.0) ? prev_re : -1.0);
                    Cf = fr.prof.Cf;
                    virk = fr.prof.virk_rmse_dyw;
                    re_cur = fr.Re_tau;
                    wi_cur = fr.Wi_eff;
                    if (can_cache_m2) { prev_m2 = m2; prev_Cf = Cf; prev_virk = virk; prev_re = re_cur; prev_wi = wi_cur; }
                } else {
                    ProfileResult pr = solve_profile(g0, Wi, c, cfg.closure, m2, spec, nb, cfg.n_bisect);
                    Cf = pr.Cf;
                    virk = (cfg.grid == GridType::Uniform) ? pr.virk_rmse_uw : pr.virk_rmse_dyw;
                    if (can_cache_m2) { prev_m2 = m2; prev_Cf = Cf; prev_virk = virk; prev_re = re_cur; prev_wi = wi_cur; }
                }

                double mass = 0.0;
                if (mid_only) {
                    for (int i = 0; i < N_BANDS; ++i) mass += f[M_MAX >> i];
                } else {
                    for (int m = 1; m <= M_MAX; ++m) mass += f[m];
                }
                max_merr = std::max(max_merr, std::abs(mass - 1.0));

                if (t == 0) {
                    vt0 = virk;
                    rt0 = re_cur;
                    strain_scale_frozen = std::sqrt(Cf / CfN);
                }
                if (t % stride == 0) {
                    int k = t / stride;
                    if (k < 20) {
                        all_dr[rep][k] = 1.0 - Cf / CfN;
                        all_m2[rep][k] = m2;
                        all_m1[rep][k] = m1;
                        all_nrel[rep][k] = nrel;
                        if (k == 19) { vt475 = virk; rt475 = re_cur; }
                    }
                }

                double gval = cfg.bursty ? std::exp(BURST_SIGMA * normal(rng) + BURST_MU) : 1.0;
                double fb = 1.0;
                if (cfg.strain_rule == StrainRule::LegacySqrtCf) {
                    fb = std::sqrt(Cf / CfN);
                } else if (cfg.strain_rule == StrainRule::LegacyFrozenSqrtCf) {
                    fb = strain_scale_frozen;
                }
                double strain = gval * fb;

                if (mid_only) {
                    // Exact reverse cascade i=10..0 (matching legacy solve.cpp)
                    for (int i = N_BANDS - 2; i >= 0; --i) {
                        int m = M_MAX >> i;
                        if (m <= cfg.m_min) continue;
                        double p = 1.0 - std::exp(-SCISS_RATE * std::max(0.0, strain * wi_cur * x2val[m] / SCISS_THRESH - 1.0));
                        double z = f[m] * p;
                        f[m] -= z;
                        f[m >> 1] += z;
                    }
                } else {
                    // Exact discrete monomer-space Ziff-McGrady random uniform-bond scission via O(M) backward sum.
                    // Mass flux out of m-mer: z_m = p_m * f[m].
                    // Mass fraction entering k-mer (1 <= k < m): 2*k / (m*(m-1)) * z_m.
                    // Sum_{k=1}^{m-1} 2*k / (m*(m-1)) = 1 identically.
                    double s_tail = 0.0;
                    const double scale_sw = strain * wi_cur / SCISS_THRESH;
                    for (int m = M_MAX; m >= 2; --m) {
                        double z = 0.0;
                        if (m > cfg.m_min && f[m] > 0.0) {
                            double arg = scale_sw * x2val[m] - 1.0;
                            if (arg > 0.0) {
                                double p = 1.0 - std::exp(-SCISS_RATE * arg);
                                z = f[m] * p;
                                f[m] -= z;
                            }
                        }
                        f[m] += 2.0 * static_cast<double>(m) * s_tail;
                        if (z > 0.0) s_tail += z * tbl.inv_mm1[m];
                    }
                    f[1] += 2.0 * s_tail;
                }
            }

            all_vt0[rep] = vt0;
            all_vt475[rep] = vt475;
            all_rt0[rep] = rt0;
            all_rt475[rep] = rt475;
            all_merr[rep] = max_merr;
            std::array<double, N_BANDS> bmass{};
            if (mid_only) {
                for (int i = 0; i < N_BANDS; ++i) bmass[i] = f[M_MAX >> i];
            } else {
                for (int m = 1; m <= M_MAX; ++m) bmass[band_of_m(m)] += f[m];
            }
            all_bands[rep] = bmass;
        }

        CaseSummary cs;
        cs.case_id = cid;
        cs.Re = static_cast<int>(Re);
        cs.Wi = static_cast<int>(Wi);
        cs.CfN = CfN;
        cs.max_mass_err = *std::max_element(all_merr.begin(), all_merr.end());
        cs.virk_t0 = summarize(all_vt0).mean;
        cs.virk_t475 = summarize(all_vt475).mean;
        cs.retau_t0 = summarize(all_rt0).mean;
        cs.retau_t475 = summarize(all_rt475).mean;
        for (int k = 0; k < 20; ++k) {
            std::vector<double> vdr(R), vm2(R), vm1(R), vn(R);
            for (int r = 0; r < R; ++r) {
                vdr[r] = all_dr[r][k];
                vm2[r] = all_m2[r][k];
                vm1[r] = all_m1[r][k];
                vn[r] = all_nrel[r][k];
            }
            cs.dr[k] = summarize(vdr);
            cs.m2[k] = summarize(vm2);
            cs.m1[k] = summarize(vm1);
            cs.nrel[k] = summarize(vn);
        }
        for (int b_i = 0; b_i < N_BANDS; ++b_i) {
            double s = 0.0;
            for (int r = 0; r < R; ++r) s += all_bands[r][b_i];
            cs.final_band_mass[b_i] = s / R;
        }
        results[cid] = cs;
    }
    return results;
}

void write_arr_mean_se(std::ostream& os, const std::array<MeanSE, 20>& a, bool want_se) {
    os << "[";
    for (int k = 0; k < 20; ++k) {
        if (k) os << ",";
        os << (want_se ? a[k].se : a[k].mean);
    }
    os << "]";
}

void write_config_json(std::ostream& os, const RunConfig& cfg, const std::vector<CaseSummary>& rows) {
    os << "    {\"label\":\"" << cfg.label << "\",\"reps\":" << cfg.reps
       << ",\"N_grid\":" << cfg.N_grid << ",\"n_bisect\":" << cfg.n_bisect
       << ",\"m_min\":" << cfg.m_min << ",\"bursty\":" << (cfg.bursty ? "true" : "false")
       << ",\"strain_rule\":\"" << strain_rule_name(cfg.strain_rule)
       << "\",\"wi_cf_exponent\":" << wi_cf_exponent(cfg.strain_rule, cfg.fixed_reb)
       << ",\"fixed_reb\":" << (cfg.fixed_reb ? "true" : "false")
       << ",\"cases\":[\n";
    for (size_t i = 0; i < rows.size(); ++i) {
        const auto& cs = rows[i];
        os << "      {\"case\":" << cs.case_id << ",\"Re\":" << cs.Re << ",\"Wi\":" << cs.Wi
           << ",\"CfN\":" << cs.CfN << ",\"max_mass_err\":" << cs.max_mass_err
           << ",\"virk_t0\":" << cs.virk_t0 << ",\"virk_t475\":" << cs.virk_t475
           << ",\"retau_t0\":" << cs.retau_t0 << ",\"retau_t475\":" << cs.retau_t475
           << ",\"dr_mean\":"; write_arr_mean_se(os, cs.dr, false);
        os << ",\"dr_se\":"; write_arr_mean_se(os, cs.dr, true);
        os << ",\"m2_mean\":"; write_arr_mean_se(os, cs.m2, false);
        os << ",\"m1_mean\":"; write_arr_mean_se(os, cs.m1, false);
        os << ",\"nrel_mean\":"; write_arr_mean_se(os, cs.nrel, false);
        os << ",\"final_band_mass\":[";
        for (int b = 0; b < N_BANDS; ++b) {
            if (b) os << ",";
            os << cs.final_band_mass[b];
        }
        os << "]}" << (i + 1 < rows.size() ? "," : "") << "\n";
    }
    os << "    ]}";
}

// Exp 1: Grid resolution & Newtonian/Virk baseline audit
void run_exp1(const std::string& path) {
    std::ofstream os(path);
    os << std::setprecision(10);
    os << "{\n  \"experiment\":\"exp1_grid_baseline\",\n  \"newtonian\":[\n";
    const int res[] = {180, 395, 590, 600, 1000, 2000, 5186};
    bool first = true;
    for (int Re : res) {
        struct GSpec { const char* name; GridType gt; int N; int nb; };
        const GSpec gs[] = {
            {"unif_256_b24", GridType::Uniform, 256, 24},
            {"unif_1024_b52", GridType::Uniform, 1024, 52},
            {"cos_256_b52", GridType::Cosine, 256, 52},
            {"cos_512_b52", GridType::Cosine, 512, 52},
            {"log_2048_b52", GridType::Log, 2048, 52},
        };
        for (const auto& s : gs) {
            Grid g = make_grid(Re, s.N, s.gt);
            ProfileResult pr = solve_profile(g, 12.0, 0.3, ClosureType::Moment, 0.0, nullptr, 0, s.nb);
            double Re_H = 2.0 * pr.Ub * Re;
            double cf_dean = 0.073 * std::pow(Re_H, -0.25);
            if (!first) os << ",\n";
            first = false;
            os << "    {\"Re\":" << Re << ",\"grid\":\"" << s.name << "\",\"dy0\":" << g.dy[0]
               << ",\"y0\":" << g.y[0] << ",\"Cf\":" << pr.Cf << ",\"Ub\":" << pr.Ub
               << ",\"Uc\":" << pr.Uc << ",\"Re_H\":" << Re_H << ",\"Cf_dean\":" << cf_dean << "}";
        }
    }
    os << "\n  ],\n  \"polymeric_m1_c045\":[\n";
    first = true;
    for (int Re : {600, 2000, 5186}) {
        for (int Wi : {12, 24, 48, 96}) {
            struct GSpec { const char* name; GridType gt; int N; int nb; };
            const GSpec gs[] = {
                {"unif_256_b24", GridType::Uniform, 256, 24},
                {"cos_256_b52", GridType::Cosine, 256, 52},
                {"log_2048_b52", GridType::Log, 2048, 52},
            };
            for (const auto& s : gs) {
                Grid g = make_grid(Re, s.N, s.gt);
                ProfileResult p0 = solve_profile(g, Wi, 0.45, ClosureType::Moment, 0.0, nullptr, 0, s.nb);
                ProfileResult p1 = solve_profile(g, Wi, 0.45, ClosureType::Moment, 1.0, nullptr, 0, s.nb);
                if (!first) os << ",\n";
                first = false;
                os << "    {\"Re\":" << Re << ",\"Wi\":" << Wi << ",\"grid\":\"" << s.name
                   << "\",\"Cf0\":" << p0.Cf << ",\"Cf1\":" << p1.Cf
                   << ",\"DR\":" << (1.0 - p1.Cf / p0.Cf)
                   << ",\"virk_uw\":" << p1.virk_rmse_uw << ",\"virk_dyw\":" << p1.virk_rmse_dyw << "}";
            }
        }
    }
    os << "\n  ],\n  \"virk_mdr_ceiling\":[\n";
    first = true;
    for (int Re : {600, 2000, 5186}) {
        const int M = 20000;
        double ub_v = 0.0;
        for (int i = 0; i < M; ++i) {
            double y = (i + 0.5) * (static_cast<double>(Re) / M);
            double u = (y < 11.6) ? y : (VIRK_A * std::log(y) - VIRK_B);
            ub_v += u / M;
        }
        double cf_v = 2.0 / (ub_v * ub_v);
        Grid g = make_grid(Re, 2048, GridType::Log);
        ProfileResult p0 = solve_profile(g, 12.0, 0.3, ClosureType::Moment, 0.0, nullptr, 0, 52);
        if (!first) os << ",\n";
        first = false;
        os << "    {\"Re\":" << Re << ",\"Ub_mdr\":" << ub_v << ",\"Cf_mdr\":" << cf_v
           << ",\"Cf0_vd\":" << p0.Cf << ",\"DR_mdr_vs_vd\":" << (1.0 - cf_v / p0.Cf) << "}";
    }
    os << "\n  ]\n}\n";
}

// Exact Bateman formula for binary midpoint cascade with distinct rates k_0..k_10, k_11=0
double bateman_prob(int i, double t, const std::array<double, N_BANDS>& k) {
    if (i == 0) return std::exp(-k[0] * t);
    double prod_k = 1.0;
    for (int m = 0; m < i; ++m) prod_k *= k[m];
    double sum = 0.0;
    for (int r = 0; r <= i; ++r) {
        double denom = 1.0;
        for (int q = 0; q <= i; ++q) {
            if (q != r) denom *= (k[q] - k[r]);
        }
        sum += std::exp(-k[r] * t) / denom;
    }
    return prod_k * sum;
}

// Exp 2: Exact analytic benchmarks (Bateman midpoint, Ziff-McGrady random, sign-flip & monotonicity)
void run_exp2(const std::string& path) {
    std::ofstream os(path);
    os << std::setprecision(12);
    os << "{\n  \"experiment\":\"exp2_analytic_benchmarks\",\n";

    // (a) Bateman midpoint scission benchmark: k_i = 0.05 * 4^-i, i=0..10, k_11=0
    std::array<double, N_BANDS> krate{};
    for (int i = 0; i < N_BANDS - 1; ++i) krate[i] = 0.05 * std::pow(0.25, i);
    const double dt_b = 0.05;
    std::array<double, N_BANDS> f_mid{};
    f_mid[0] = 1.0;
    os << "  \"bateman_midpoint\":[\n";
    bool first = true;
    int max_steps_b = 1000; // t = 50
    for (int step = 1; step <= max_steps_b; ++step) {
        for (int i = N_BANDS - 2; i >= 0; --i) {
            double p = 1.0 - std::exp(-krate[i] * dt_b);
            double z = f_mid[i] * p;
            f_mid[i] -= z;
            f_mid[i + 1] += z;
        }
        if (step % 200 == 0) {
            double t = step * dt_b;
            double m2_num = 0.0, m2_ana = 0.0, max_f_err = 0.0, mass = 0.0;
            for (int i = 0; i < N_BANDS; ++i) {
                double fa = bateman_prob(i, t, krate);
                max_f_err = std::max(max_f_err, std::abs(f_mid[i] - fa));
                m2_num += f_mid[i] * std::pow(0.25, i);
                m2_ana += fa * std::pow(0.25, i);
                mass += f_mid[i];
            }
            if (!first) os << ",\n";
            first = false;
            os << "    {\"t\":" << t << ",\"m2_num\":" << m2_num << ",\"m2_ana\":" << m2_ana
               << ",\"max_bin_err\":" << max_f_err << ",\"mass_err\":" << std::abs(mass - 1.0) << "}";
        }
    }
    os << "\n  ],\n";

    // (b) Ziff & McGrady (1985) lambda=1 random uniform-bond scission on M=2048 discrete monomer grid
    // Rate a(m) = m / M = x; small dt = 0.002 so Euler/exp matches continuous PDE cleanly
    std::vector<double> f_rnd(M_MAX + 1, 0.0);
    f_rnd[M_MAX] = 1.0;
    const double dt_r = 0.002;
    os << "  \"ziff_mcgrady_random\":[\n";
    first = true;
    double max_mass_err_r = 0.0;
    for (int step = 1; step <= 5000; ++step) {
        double s_tail = 0.0;
        for (int m = M_MAX; m >= 2; --m) {
            double x = static_cast<double>(m) / M_MAX;
            double p = 1.0 - std::exp(-x * dt_r);
            double z = f_rnd[m] * p;
            f_rnd[m] -= z;
            f_rnd[m] += 2.0 * static_cast<double>(m) * s_tail;
            s_tail += z / (static_cast<double>(m) * static_cast<double>(m - 1));
        }
        f_rnd[1] += 2.0 * s_tail;
        if (step % 500 == 0) {
            double t = step * dt_r;
            double m0 = 0.0, m1 = 0.0, m2 = 0.0, m3 = 0.0;
            for (int m = 1; m <= M_MAX; ++m) {
                double x = static_cast<double>(m) / M_MAX;
                m0 += f_rnd[m] / x;
                m1 += f_rnd[m];
                m2 += f_rnd[m] * x;
                m3 += f_rnd[m] * x * x;
            }
            max_mass_err_r = std::max(max_mass_err_r, std::abs(m1 - 1.0));
            double m0_ana = 1.0 + t;
            double m2_ana = (2.0 / (t * t)) * (t - 1.0 + std::exp(-t));
            double m3_ana = (6.0 / (t * t * t)) * (t - 2.0 + (t + 2.0) * std::exp(-t));
            if (!first) os << ",\n";
            first = false;
            os << "    {\"t\":" << t << ",\"m0_num\":" << m0 << ",\"m0_ana\":" << m0_ana
               << ",\"m2_num\":" << m2 << ",\"m2_ana\":" << m2_ana
               << ",\"m3_num\":" << m3 << ",\"m3_ana\":" << m3_ana
               << ",\"mass_err\":" << std::abs(m1 - 1.0) << "}";
        }
    }
    os << "\n  ],\n  \"zm_max_mass_err\":" << max_mass_err_r << ",\n";

    // (c) Moment-collapse vs single-species bin-i sign-flip table (Re=2000, c=0.45)
    Grid g = make_grid(2000.0, 512, GridType::Cosine);
    os << "  \"moment_sign_flip\":[\n";
    first = true;
    for (int Wi : {12, 24, 48, 96}) {
        ProfileResult p0 = solve_profile(g, Wi, 0.45, ClosureType::Moment, 0.0, nullptr, 0, 52);
        for (int bi = 0; bi < 4; ++bi) {
            double x = std::pow(0.5, bi);
            double x2 = x * x;
            SpecBin sb{1.0, x, x2, 1.0};
            SpecBin sbr{1.0, x, x2, x};
            SpecBin sbz{1.0, x, std::pow(x, 1.8), std::pow(x, 0.8)};
            ProfileResult pm = solve_profile(g, Wi, 0.45, ClosureType::Moment, x2, nullptr, 0, 52);
            ProfileResult pu = solve_profile(g, Wi, 0.45, ClosureType::PolyUnit, x2, &sb, 1, 52);
            ProfileResult pr = solve_profile(g, Wi, 0.45, ClosureType::PolyRouse, x2, &sbr, 1, 52);
            ProfileResult pz = solve_profile(g, Wi, 0.45, ClosureType::PolyZimmGood, x2, &sbz, 1, 52);
            if (!first) os << ",\n";
            first = false;
            os << "    {\"Wi\":" << Wi << ",\"bin\":" << bi
               << ",\"Wi_bin\":" << (Wi * x2)
               << ",\"DR_moment\":" << (1.0 - pm.Cf / p0.Cf)
               << ",\"DR_poly_unit\":" << (1.0 - pu.Cf / p0.Cf)
               << ",\"DR_poly_rouse\":" << (1.0 - pr.Cf / p0.Cf)
               << ",\"DR_poly_zimm_good\":" << (1.0 - pz.Cf / p0.Cf) << "}";
        }
    }
    os << "\n  ],\n";

    // (d) Low-Wi moment-closure viscous drag enhancement (m=1, c=0.45, Re_tau=2000, Cos512)
    // Shows DR_moment < 0 is possible at low Wi (e.g., Wi=0.5 gives DR ~ -0.193);
    // production runs stay positive only because they evaluate at undegraded Wi >= 12.
    os << "  \"moment_low_wi_enhancement\":[\n";
    first = true;
    ProfileResult p0_low = solve_profile(g, 0.5, 0.45, ClosureType::Moment, 0.0, nullptr, 0, 52);
    for (double Wi : {0.0, 0.25, 0.5, 0.75, 1.0, 1.25, 1.5, 2.0, 12.0}) {
        ProfileResult pm = solve_profile(g, Wi, 0.45, ClosureType::Moment, 1.0, nullptr, 0, 52);
        if (!first) os << ",\n";
        first = false;
        os << "    {\"Wi\":" << Wi << ",\"m\":1,\"c\":0.45,\"Re\":2000,\"DR_moment\":" << (1.0 - pm.Cf / p0_low.Cf) << "}";
    }
    os << "\n  ]\n}\n";
}

void write_suite(const std::string& path, const std::string& exp_name, const std::vector<RunConfig>& cfgs) {
    std::ofstream os(path);
    os << std::setprecision(9);
    os << "{\n  \"experiment\":\"" << exp_name << "\",\n  \"configs\":[\n";
    for (size_t i = 0; i < cfgs.size(); ++i) {
        auto rows = run_config(cfgs[i]);
        write_config_json(os, cfgs[i], rows);
        os << (i + 1 < cfgs.size() ? "," : "") << "\n";
        std::cerr << "[" << exp_name << "] finished " << cfgs[i].label << "\n";
    }
    os << "  ]\n}\n";
}

} // namespace

int main(int argc, char** argv) {
    std::string out_dir = (argc > 1) ? argv[1] : "data";
    int reps = (argc > 2) ? std::stoi(argv[2]) : 512;
    std::string which = (argc > 3) ? argv[3] : "all";

    if (which == "all" || which == "exp1") {
        run_exp1(out_dir + "/exp1_grid_baseline.json");
        std::cerr << "[exp1] done\n";
    }
    if (which == "all" || which == "exp2") {
        run_exp2(out_dir + "/exp2_analytic_benchmarks.json");
        std::cerr << "[exp2] done\n";
    }
    if (which == "all" || which == "exp3") {
        std::vector<RunConfig> cfgs;
        auto add = [&](std::string lbl, GridType gt, int nb, ClosureType ct) {
            RunConfig c;
            c.label = std::move(lbl); c.grid = gt; c.N_grid = 256; c.n_bisect = nb;
            c.closure = ct; c.kernel = KernelType::Midpoint; c.reps = reps;
            cfgs.push_back(c);
        };
        add("legacy_unif_moment", GridType::Uniform, 24, ClosureType::Moment);
        add("cos_moment", GridType::Cosine, 52, ClosureType::Moment);
        add("cos_poly_unit", GridType::Cosine, 52, ClosureType::PolyUnit);
        add("cos_poly_rouse", GridType::Cosine, 52, ClosureType::PolyRouse);
        add("cos_poly_zimm_good", GridType::Cosine, 52, ClosureType::PolyZimmGood);
        write_suite(out_dir + "/exp3_closure_ablation.json", "exp3_closure_ablation", cfgs);
    }
    if (which == "all" || which == "exp4") {
        std::vector<RunConfig> cfgs;
        auto add = [&](std::string lbl, ClosureType ct, KernelType kt, int m_min) {
            RunConfig c;
            c.label = std::move(lbl); c.grid = GridType::Cosine; c.N_grid = 256; c.n_bisect = 52;
            c.closure = ct; c.kernel = kt; c.m_min = m_min; c.reps = reps;
            cfgs.push_back(c);
        };
        add("midpoint_unbounded_moment", ClosureType::Moment, KernelType::Midpoint, 1);
        add("random_unbounded_moment", ClosureType::Moment, KernelType::Random, 1);
        add("midpoint_cutoff_moment", ClosureType::Moment, KernelType::Midpoint, 512);
        add("random_cutoff_moment", ClosureType::Moment, KernelType::Random, 512);
        add("midpoint_unbounded_rouse", ClosureType::PolyRouse, KernelType::Midpoint, 1);
        add("random_unbounded_rouse", ClosureType::PolyRouse, KernelType::Random, 1);
        write_suite(out_dir + "/exp4_scission_kernel.json", "exp4_scission_kernel", cfgs);
    }
    if (which == "all" || which == "exp5") {
        std::vector<RunConfig> cfgs;
        auto add = [&](std::string lbl, bool bursty, StrainRule sr, bool fixed_reb) {
            RunConfig c;
            c.label = std::move(lbl); c.grid = GridType::Cosine; c.N_grid = 256; c.n_bisect = 52;
            c.closure = ClosureType::Moment; c.kernel = KernelType::Midpoint;
            c.bursty = bursty; c.strain_rule = sr; c.fixed_reb = fixed_reb; c.reps = reps;
            cfgs.push_back(c);
        };
        // Physical wall-shear-rate baseline (fb = 1; fixed Re_tau => Wi_brk = Wi_N,
        // fixed Re_b => Wi_brk = Wi_eff = Wi_N * (Re_tau/Re_tau_N)^2 = Wi_N * Cf/Cf_N, power 1)
        add("unitfb_bursty_fixed_retau", true, StrainRule::UnitFb, false);
        add("unitfb_det_fixed_retau", false, StrainRule::UnitFb, false);
        add("unitfb_bursty_fixed_reb", true, StrainRule::UnitFb, true);
        add("unitfb_det_fixed_reb", false, StrainRule::UnitFb, true);
        // Legacy solve.cpp line-137 assumed strain rule (fb = sqrt(Cf/Cf_N) at fixed Re_tau)
        add("legacy_sqrtcf_bursty_fixed_retau", true, StrainRule::LegacySqrtCf, false);
        add("legacy_sqrtcf_det_fixed_retau", false, StrainRule::LegacySqrtCf, false);
        add("legacy_sqrtcf_frozen_fixed_retau", true, StrainRule::LegacyFrozenSqrtCf, false);
        write_suite(out_dir + "/exp5_feedback_intermittency.json", "exp5_feedback_intermittency", cfgs);
    }
    if (which == "unitfb_diag") {
        // Optional diagnostic comparing closure/kernel ablations under fb = 1 (not part of default "all").
        std::vector<RunConfig> cfgs;
        auto add = [&](std::string lbl, ClosureType ct, KernelType kt, int m_min) {
            RunConfig c;
            c.label = std::move(lbl); c.grid = GridType::Cosine; c.N_grid = 256; c.n_bisect = 52;
            c.closure = ct; c.kernel = kt; c.m_min = m_min;
            c.strain_rule = StrainRule::UnitFb; c.reps = reps;
            cfgs.push_back(c);
        };
        add("unitfb_cos_moment", ClosureType::Moment, KernelType::Midpoint, 1);
        add("unitfb_cos_poly_unit", ClosureType::PolyUnit, KernelType::Midpoint, 1);
        add("unitfb_cos_poly_rouse", ClosureType::PolyRouse, KernelType::Midpoint, 1);
        add("unitfb_cos_poly_zimm_good", ClosureType::PolyZimmGood, KernelType::Midpoint, 1);
        add("unitfb_random_unbounded_moment", ClosureType::Moment, KernelType::Random, 1);
        add("unitfb_midpoint_cutoff_moment", ClosureType::Moment, KernelType::Midpoint, 512);
        add("unitfb_random_cutoff_moment", ClosureType::Moment, KernelType::Random, 512);
        write_suite(out_dir + "/unitfb_diag.json", "unitfb_diag", cfgs);
    }
    return 0;
}
