"""Figs. 6 and 7: coverage vs threshold for Walker constellations (90, 70, 40 deg
inclination) at user latitude 30 deg, compared with Theorem 1.
Fig. 6: Theorem 1 with N = 720.  Fig. 7: Theorem 1 with N = N_eff fitted by
mean-absolute-error minimisation at T = -20, -10, ..., 30 dB (filled markers).
alpha = 2, K = 20, h = 1200 km."""
import numpy as np
import matplotlib.pyplot as plt
from leo import coverage_analysis, monte_carlo, coverage_mc, fit_neff
from common import N, H, K, WALKER, N_MC, save

LAT, ALPHA = 30.0, 2
T_db = np.arange(-20, 31, 5.0)
T = 10 ** (T_db / 10)
fit_db = np.arange(-20, 31, 10.0)
fit_T = 10 ** (fit_db / 10)
styles = {90: ("tab:blue", "o", "Polar Walker"), 70: ("tab:red", "s", r"70$^\circ$-inclined Walker"),
          40: ("k", "D", r"40$^\circ$-inclined Walker")}

thm = coverage_analysis(T, N, H, K, ALPHA)
sims, neffs = {}, {}
for inc in (90, 70, 40):
    s = monte_carlo(N, H, K, ALPHA, 4 * N_MC, seed=6, constellation="walker",
                    walker=WALKER[inc], lat_deg=LAT)
    sims[inc] = coverage_mc(s, T)
    target = coverage_mc(s, fit_T)
    neffs[inc] = fit_neff(lambda n: coverage_analysis(fit_T, n, H, K, ALPHA, n_r0=500, n_r=250),
                          target, n_lo=K + 1)
    print(f"inc={inc}: N_eff = {neffs[inc]:.0f}")

# Fig. 6
fig, ax = plt.subplots()
ax.plot(T_db, thm, "-", color="tab:blue", lw=2, label="Theorem 1 (N = 720)")
for inc, ls in zip((90, 70, 40), ("--", "-.", ":")):
    ax.plot(T_db, sims[inc], ls, color=styles[inc][0], label=styles[inc][2])
ax.set(xlabel="SINR threshold, T (dB)", ylabel="Coverage probability, $P_c$")
ax.legend()
save(fig, "fig06_walker_vs_random_coverage", T_dB=T_db, thm1_N720=thm,
     **{f"walker_{i}": sims[i] for i in sims})

# Fig. 7
fig, ax = plt.subplots()
cols = {"T_dB": T_db}
for inc, ls in zip((90, 70, 40), ("-", "--", "-.")):
    c, m, lab = styles[inc]
    th = coverage_analysis(T, neffs[inc], H, K, ALPHA)
    fit_mask = np.isin(T_db, fit_db)
    ax.plot(T_db[~fit_mask], sims[inc][~fit_mask], m, mfc="none", color=c, label=lab)
    ax.plot(T_db[fit_mask], sims[inc][fit_mask], m, color=c)
    ax.plot(T_db, th, ls, color=c,
            label=fr"Theorem 1, $N=N_{{eff}}({inc}^\circ,30^\circ)={neffs[inc]:.0f}$")
    cols[f"walker_{inc}"], cols[f"thm1_neff_{inc}"] = sims[inc], th
ax.set(xlabel="SINR threshold, T (dB)", ylabel="Coverage probability, $P_c$")
ax.legend(fontsize=8)
save(fig, "fig07_neff_coverage", **cols,
     neff=[neffs[90], neffs[70], neffs[40]])
