"""Fig. 3: coverage probability vs SINR threshold, Theorem 1 vs Monte Carlo
(random constellation, N = 720, h = 1200 km, K = 20, alpha = 2 and 4)."""
import numpy as np
import matplotlib.pyplot as plt
from leo import coverage_analysis, monte_carlo, coverage_mc
from common import N, H, K, N_MC, save

T_db = np.arange(-20, 81, 2.0)
T = 10 ** (T_db / 10)
fig, ax = plt.subplots()
cols = {"T_dB": T_db}
for a, c in [(2, "tab:blue"), (4, "tab:red")]:
    pa = coverage_analysis(T, N, H, K, a)
    pm = coverage_mc(monte_carlo(N, H, K, a, 50_000, seed=3), T)
    ax.plot(T_db, pa, "-", color=c, label=fr"Theorem 1, $\alpha={a}$")
    ax.plot(T_db[::3], pm[::3], "o", mfc="none", color=c, label=fr"Simulation, $\alpha={a}$")
    cols[f"thm1_a{a}"], cols[f"sim_a{a}"] = pa, pm
    print(f"alpha={a}: max |thm - sim| = {np.max(np.abs(pa - pm)):.4f}")
ax.set(xlabel="SINR threshold, T (dB)", ylabel="Coverage probability, $P_c$")
ax.legend()
save(fig, "fig03_coverage_vs_threshold", **cols)
