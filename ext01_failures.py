"""Extension 1 (failure scenario): satellite failures in the polar Walker
constellation (N = 720, 18 planes, h = 1200 km, K = 20, user latitude 30 deg).

Two failure patterns, same failed fraction f:
  - random: f*N satellites chosen at random,
  - planes: whole orbital planes (1, 2, 4, 5, 7, 9 of 18).
Simulation is compared with Theorem 1 / Theorem 3 using N = N_eff * (1 - f), where
N_eff is fitted once on the intact constellation at alpha = 2. This tests two claims
of the paper (Sec. V-B): N_eff scales linearly with the number of satellites, and an
N_eff fitted for one path-loss exponent also holds for another."""
import numpy as np
import matplotlib.pyplot as plt
from leo import (coverage_analysis, rate_analysis, monte_carlo, coverage_mc,
                 rate_mc, fit_neff)
from common import N, H, K, T0, WALKER, N_MC, save

LAT = 30.0
W = WALKER[90]
planes = np.array([0, 1, 2, 4, 5, 7, 9])
f_plane = planes / W[0]
f_rand = np.array([0, 0.05, 0.1, 0.2, 0.3, 0.4, 0.5])
fit_T = 10 ** (np.arange(-20, 31, 10.0) / 10)

# N_eff of the intact constellation, fitted at alpha = 2 only
s0 = monte_carlo(N, H, K, 2, 4 * N_MC, seed=12, constellation="walker", walker=W, lat_deg=LAT)
neff_c = fit_neff(lambda n: coverage_analysis(fit_T, n, H, K, 2, n_r0=500, n_r=250),
                  coverage_mc(s0, fit_T), n_lo=K + 1)
neff_r = fit_neff(lambda n: np.array([rate_analysis(n, H, K, 2, fast=True)]),
                  [rate_mc(s0, K)], n_lo=K + 1)
print(f"intact constellation: N_eff(coverage) = {neff_c:.0f}, N_eff(rate) = {neff_r:.0f}")

res = {}
for a in (2, 4):
    for mode, fs in (("random", f_rand), ("planes", f_plane)):
        cov, rate = [], []
        for f, p in zip(fs, planes):
            kw = {"fail_frac": f} if mode == "random" else {"fail_planes": int(p)}
            s = monte_carlo(N, H, K, a, N_MC, seed=13, constellation="walker", walker=W,
                            lat_deg=LAT, **kw)
            cov.append(coverage_mc(s, T0)[0]); rate.append(rate_mc(s, K))
        res[(a, mode)] = (np.array(cov), np.array(rate))
        print(a, mode, np.round(cov, 3), np.round(rate, 4), flush=True)

f_line = np.linspace(0, 0.5, 21)
th = {a: (np.array([coverage_analysis(T0, neff_c * (1 - f), H, K, a)[0] for f in f_line]),
          np.array([rate_analysis(neff_r * (1 - f), H, K, a, fast=True) for f in f_line]))
      for a in (2, 4)}

fig, axs = plt.subplots(2, 2, figsize=(10, 7.5))
for row, a in enumerate((2, 4)):
    for col, (lab, idx) in enumerate((("Coverage probability at T = 0 dB", 0),
                                       ("Average data rate (bit/s/Hz)", 1))):
        ax = axs[row, col]
        ax.plot(f_line, th[a][idx], "-", color="k",
                label=r"Theorem %d, $N = N_{eff}(1-f)$" % (1 if idx == 0 else 3))
        ax.plot(f_rand, res[(a, "random")][idx], "o", mfc="none", color="tab:blue",
                label="Walker, random failures")
        ax.plot(f_plane, res[(a, "planes")][idx], "s", color="tab:red",
                label="Walker, whole-plane failures")
        ax.set(xlabel="Failed fraction of satellites, f", ylabel=lab,
               title=fr"$\alpha={a}$")
        ax.legend(fontsize=8)
save(fig, "ext01_failures", f_line=f_line,
     thm_cov_a2=th[2][0], thm_rate_a2=th[2][1], thm_cov_a4=th[4][0], thm_rate_a4=th[4][1],
     f_random=f_rand, f_planes=f_plane,
     **{f"sim_{m}_{q}_a{a}": res[(a, m)][i] for a in (2, 4) for m in ("random", "planes")
        for i, q in ((0, "cov"), (1, "rate"))},
     neff=[neff_c, neff_r])
