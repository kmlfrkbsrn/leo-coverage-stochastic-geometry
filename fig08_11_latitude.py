"""Figs. 8 and 11: effect of user latitude for Walker constellations with
90, 70 and 40 deg inclination (alpha = 2, K = 20, h = 1200 km).
Fig. 8: coverage at T = 0 dB (markers: Walker simulation, lines: Theorem 1 with
N_eff(inc, lat)), right axis N_eff. As in Sec. V-B, N_eff is first fitted by MAE over
T = -20..30 dB and then refined on the target metric (coverage at T = 0 dB); both
values are saved in the CSV.
Fig. 11: average rate (markers: Walker simulation, lines: Theorem 3 with
N_eff(inc, lat) fitted on rate), right axis N_eff."""
import numpy as np
import matplotlib.pyplot as plt
from leo import (coverage_analysis, rate_analysis, monte_carlo, coverage_mc,
                 rate_mc, fit_neff)
from common import N, H, K, T0, WALKER, N_MC, save

ALPHA = 2
lats = np.arange(0, 91, 5.0)
fit_T = 10 ** (np.arange(-20, 31, 10.0) / 10)
incs = (90, 70, 40)
cov_sim, rate_sim = {i: [] for i in incs}, {i: [] for i in incs}
neff_c, neff_r = {i: [] for i in incs}, {i: [] for i in incs}
neff_c_multi = {i: [] for i in incs}
cov_thm, rate_thm = {i: [] for i in incs}, {i: [] for i in incs}

for inc in incs:
    for lat in lats:
        s = monte_carlo(N, H, K, ALPHA, N_MC, seed=8, constellation="walker",
                        walker=WALKER[inc], lat_deg=lat)
        cs, rs = coverage_mc(s, T0)[0], rate_mc(s, K)
        nc_multi = fit_neff(lambda n: coverage_analysis(fit_T, n, H, K, ALPHA, n_r0=500, n_r=250),
                            coverage_mc(s, fit_T), n_lo=K + 1)
        nc = fit_neff(lambda n: coverage_analysis(T0, n, H, K, ALPHA, n_r0=500, n_r=250),
                      [cs], n_lo=K + 1)
        neff_c_multi[inc].append(nc_multi)
        nr = fit_neff(lambda n: np.array([rate_analysis(n, H, K, ALPHA, fast=True)]),
                      [rs], n_lo=K + 1)
        cov_sim[inc].append(cs); rate_sim[inc].append(rs)
        neff_c[inc].append(nc); neff_r[inc].append(nr)
        cov_thm[inc].append(coverage_analysis(T0, nc, H, K, ALPHA)[0] if nc > 0 else 0.0)
        rate_thm[inc].append(rate_analysis(nr, H, K, ALPHA) if nr > 0 else 0.0)
        print(f"inc={inc} lat={lat:4.0f}  Pc={cs:.3f}  C={rs:.4f}  "
              f"Neff_cov={nc_multi:6.0f}->{nc:6.0f}  Neff_rate={nr:6.0f}", flush=True)

styles = {90: ("tab:blue", "o", "-"), 70: ("tab:red", "s", "--"), 40: ("k", "*", "-.")}
names = {90: "Polar Walker", 70: r"70$^\circ$ inclined Walker", 40: r"40$^\circ$ inclined Walker"}
ref_cov = coverage_analysis(T0, N, H, K, ALPHA)[0]
ref_rate = rate_analysis(N, H, K, ALPHA)

for fig_name, sim, thm, neff, ref, ylab, sym in [
        ("fig08_coverage_vs_latitude", cov_sim, cov_thm, neff_c, ref_cov,
         "Coverage probability, $P_c$", "Theorem 1"),
        ("fig11_rate_vs_latitude", rate_sim, rate_thm, neff_r, ref_rate,
         "Average data rate (bit/s/Hz)", "Theorem 3")]:
    fig, ax = plt.subplots(figsize=(6.4, 5.2))
    ax2 = ax.twinx()
    for inc in incs:
        c, m, ls = styles[inc]
        ax.plot(lats, sim[inc], m, mfc="none", color=c, label=names[inc])
        ax.plot(lats, thm[inc], ls, color=c,
                label=fr"{sym}, $N=N_{{eff}}({inc}^\circ,\phi_u)$")
        ax2.plot(lats, neff[inc], ls, color=c, lw=0.9, alpha=0.6)
    ax.axhline(ref, color="tab:green", label=f"{sym}, N = 720")
    ax.set(xlabel=r"Latitude of user, $\phi_u$ ($^\circ$)", ylabel=ylab, ylim=(0, None))
    ax2.set(ylabel=r"$N_{eff}$ (thin lines)", ylim=(0, 3000))
    ax2.grid(False)
    ax.legend(fontsize=7, loc="upper center", bbox_to_anchor=(0.5, -0.14), ncol=2)
    save(fig, fig_name, lat=lats,
         **{f"sim_{i}": sim[i] for i in incs}, **{f"thm_{i}": thm[i] for i in incs},
         **{f"neff_{i}": neff[i] for i in incs},
         **({f"neff_multiT_{i}": neff_c_multi[i] for i in incs} if sym == "Theorem 1" else {}))
