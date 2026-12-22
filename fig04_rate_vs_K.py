"""Fig. 4: average rate vs number of channels K.
Theorem 3 (Rayleigh fading, alpha = 2, 4) and Theorem 4 (non-fading environment:
no fading on the serving or the interfering links, alpha = 2), each against Monte Carlo. Random constellation, N = 720, h = 1200 km."""
import numpy as np
import matplotlib.pyplot as plt
from leo import (coverage_analysis, coverage_analysis_nf, rate_from_coverage,
                 monte_carlo, rate_mc)
from common import N, H, K_LIST, N_MC, save

Ks = np.array(K_LIST)
cols = {"K": Ks}
fig, ax = plt.subplots()
cases = [("thm3_a2", 2, "rayleigh", "tab:blue", "o", "Theorem 3"),
         ("thm3_a4", 4, "rayleigh", "tab:red", "*", "Theorem 3"),
         ("thm4_a2", 2, "none", "k", "s", "Theorem 4")]
for key, a, sf, c, m, lab in cases:
    th, sim = [], []
    for k in Ks:
        if sf == "rayleigh":
            th.append(rate_from_coverage(lambda T: coverage_analysis(T, N, H, k, a), k))
        else:
            # first threshold is T = 0, where coverage is 1 by definition
            cov = lambda T: np.concatenate(
                [[1.0], coverage_analysis_nf(T[1:], N, H, k, n_r0=120, n_v=12000)])
            th.append(rate_from_coverage(cov, k, c_max=30.0, n_c=90))
        sim.append(rate_mc(monte_carlo(N, H, k, a, N_MC, seed=4, serve_fading=sf,
                                       interf_fading=sf), k))
    ax.plot(Ks, th, m, mfc="none", color=c, label=fr"{lab}, $\alpha={a}$")
    ax.plot(Ks, sim, "-" if a == 2 and sf == "rayleigh" else "--", color=c,
            label=fr"Simulation, $\alpha={a}$")
    cols[key], cols[key.replace("thm", "sim")] = th, sim
    print(key, np.round(th, 4))
ax.axvline(45, color="k", ls="--", lw=0.8)
ax.set(xlabel="Number of frequency channels, K", ylabel="Average data rate (bit/s/Hz)")
ax.legend(fontsize=8)
save(fig, "fig04_rate_vs_K", **cols)
