"""Figs. 9 and 10: average rate vs number of channels K for Walker constellations
(90, 70, 40 deg) at user latitude 30 deg, alpha = 2, h = 1200 km.
Fig. 9: Theorem 3 with N = 720 vs Walker simulation.
Fig. 10: Theorem 3 with N = N_eff fitted on the rate over all K (MAE)."""
import numpy as np
import matplotlib.pyplot as plt
from leo import rate_analysis, monte_carlo, rate_mc, fit_neff
from common import N, H, WALKER, N_MC, save

LAT, ALPHA = 30.0, 2
Ks = np.array([10, 12, 15, 18, 20, 24, 30, 36, 40, 45, 60, 72, 80, 90, 120, 144])
incs = (90, 70, 40)
styles = {90: ("tab:blue", "o", "--", "Polar Walker"),
          70: ("tab:red", "s", "-.", r"70$^\circ$ inclined Walker"),
          40: ("k", "D", ":", r"40$^\circ$ inclined Walker")}

thm720 = np.array([rate_analysis(N, H, k, ALPHA) for k in Ks])
sim = {i: np.array([rate_mc(monte_carlo(N, H, k, ALPHA, N_MC, seed=9, constellation="walker",
                                        walker=WALKER[i], lat_deg=LAT), k) for k in Ks])
       for i in incs}
neff = {i: fit_neff(lambda n: np.array([rate_analysis(n, H, k, ALPHA, fast=True) for k in Ks]),
                    sim[i], n_lo=Ks.max() + 1) for i in incs}
for i in incs:
    print(f"inc={i}: N_eff(rate) = {neff[i]:.0f}; optimal K (sim) = {Ks[np.argmax(sim[i])]}")
print("optimal K (Theorem 3, N=720) =", Ks[np.argmax(thm720)])

# Fig. 9
fig, ax = plt.subplots()
ax.plot(Ks, thm720, "-", color="tab:blue", lw=2, label="Theorem 3 (N = 720)")
for i in incs:
    c, m, ls, lab = styles[i]
    ax.plot(Ks, sim[i], ls, color=c, label=lab)
    ax.plot(Ks[np.argmax(sim[i])], sim[i].max(), m, color=c)
ax.plot(Ks[np.argmax(thm720)], thm720.max(), "o", color="tab:blue")
ax.set(xlabel="Number of frequency channels, K", ylabel="Average data rate (bit/s/Hz)")
ax.legend(fontsize=8)
save(fig, "fig09_walker_vs_random_rate", K=Ks, thm3_N720=thm720,
     **{f"walker_{i}": sim[i] for i in incs})

# Fig. 10
fig, ax = plt.subplots()
cols = {"K": Ks}
for i, ls in zip(incs, ("-", "--", "-.")):
    c, m, _, lab = styles[i]
    th = np.array([rate_analysis(neff[i], H, k, ALPHA) for k in Ks])
    ax.plot(Ks, sim[i], m, mfc="none", color=c, label=lab)
    ax.plot(Ks, th, ls, color=c,
            label=fr"Theorem 3, $N=N_{{eff}}({i}^\circ,30^\circ)={neff[i]:.0f}$")
    cols[f"walker_{i}"], cols[f"thm3_neff_{i}"] = sim[i], th
ax.set(xlabel="Number of frequency channels, K", ylabel="Average data rate (bit/s/Hz)")
ax.legend(fontsize=8)
save(fig, "fig10_neff_rate", **cols, neff=[neff[i] for i in incs])
