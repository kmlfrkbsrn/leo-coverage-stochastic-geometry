"""Fig. 5: coverage probability vs number of channels K at T = 0 dB.
Theorem 1 (Rayleigh fading, alpha = 2, 4) and Theorem 2 (non-fading environment:
no fading on serving or interfering links, alpha = 2).
Monte Carlo is added as markers (the paper shows analysis only)."""
import numpy as np
import matplotlib.pyplot as plt
from leo import coverage_analysis, coverage_analysis_nf, monte_carlo, coverage_mc
from common import N, H, K_LIST, T0, N_MC, save

Ks = np.array(K_LIST)
t1a2 = [coverage_analysis(T0, N, H, k, 2)[0] for k in Ks]
t1a4 = [coverage_analysis(T0, N, H, k, 4)[0] for k in Ks]
t2a2 = [coverage_analysis_nf(T0, N, H, k)[0] for k in Ks]
s1a2 = [coverage_mc(monte_carlo(N, H, k, 2, N_MC, seed=5), T0)[0] for k in Ks]
s1a4 = [coverage_mc(monte_carlo(N, H, k, 4, N_MC, seed=5), T0)[0] for k in Ks]
s2a2 = [coverage_mc(monte_carlo(N, H, k, 2, N_MC, seed=5, serve_fading="none",
                                       interf_fading="none"), T0)[0] for k in Ks]

fig, ax = plt.subplots()
ax.plot(Ks, t1a2, "-o", color="tab:blue", mfc="none", label=r"Theorem 1, $\alpha=2$")
ax.plot(Ks, t1a4, "-*", color="tab:red", label=r"Theorem 1, $\alpha=4$")
ax.plot(Ks, t2a2, "-s", color="k", mfc="none", label=r"Theorem 2, $\alpha=2$")
for s, c in [(s1a2, "tab:blue"), (s1a4, "tab:red"), (s2a2, "k")]:
    ax.plot(Ks, s, "x", color=c, ms=5)
ax.plot([], [], "x", color="gray", label="Simulation (this work)")
ax.set(xlabel="Number of frequency channels, K", ylabel="Coverage probability, $P_c$")
ax.legend()
save(fig, "fig05_coverage_vs_K", K=Ks, thm1_a2=t1a2, thm1_a4=t1a4, thm2_a2=t2a2,
     sim1_a2=s1a2, sim1_a4=s1a4, sim2_a2=s2a2)
