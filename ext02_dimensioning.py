"""Extension 2 (dimensioning): coverage and rate over the (N, K) design space at
h = 1200 km, alpha = 2, T = 0 dB, using Theorems 1 and 3 (random constellation;
for a Walker design use N = N_eff). For every N we find
  - K_cov: the smallest number of channels giving coverage >= 90 %,
  - K_rate: the number of channels that maximises the average rate,
and the rate lost by planning for coverage instead of rate."""
import numpy as np
import matplotlib.pyplot as plt
from leo import coverage_analysis, rate_analysis
from common import H, T0, save

ALPHA, TARGET = 2, 0.9
Ns = np.array([180, 240, 360, 480, 720, 960, 1200, 1440, 1800, 2160, 2880])
Ks = np.unique(np.round(np.geomspace(4, 400, 40)).astype(int))

cov = np.full((len(Ns), len(Ks)), np.nan)
rate = np.full_like(cov, np.nan)
for i, n in enumerate(Ns):
    for j, k in enumerate(Ks):
        if k < n:                      # at least one satellite per channel
            cov[i, j] = coverage_analysis(T0, n, H, k, ALPHA, n_r0=600, n_r=300)[0]
            rate[i, j] = rate_analysis(n, H, k, ALPHA, fast=True)
    print(n, flush=True)

k_cov, k_rate, loss = [], [], []
for i, n in enumerate(Ns):
    ok = np.where(cov[i] >= TARGET)[0]
    jr = np.nanargmax(rate[i])
    k_rate.append(Ks[jr])
    if ok.size:
        jc = ok[0]
        k_cov.append(Ks[jc]); loss.append(100 * (1 - rate[i, jc] / rate[i, jr]))
    else:
        k_cov.append(np.nan); loss.append(np.nan)
    print(f"N={n}: K_cov(90%)={k_cov[-1]}, K_rate={k_rate[-1]}, rate loss={loss[-1]:.1f}%")

fig, axs = plt.subplots(1, 2, figsize=(11, 4.4))
for ax, Z, title in ((axs[0], cov, "Coverage probability (T = 0 dB)"),
                     (axs[1], rate, "Average data rate (bit/s/Hz)")):
    m = ax.pcolormesh(Ks, Ns, Z, shading="nearest", cmap="viridis")
    fig.colorbar(m, ax=ax)
    ax.contour(Ks, Ns, cov, levels=[TARGET], colors="w", linewidths=1.5)
    ax.plot(k_rate, Ns, "r^-", ms=5, label="rate-optimal K")
    ax.plot(k_cov, Ns, "wo--", ms=4, label="smallest K with 90 % coverage")
    ax.set(xscale="log", yscale="log", xlabel="Number of channels, K",
           ylabel="Number of satellites, N", title=title)
    ax.legend(fontsize=8, loc="lower right")
save(fig, "ext02_dimensioning", N=Ns, K_cov90=k_cov, K_rate_opt=k_rate, rate_loss_pct=loss)
np.savetxt("figures/ext02_grid_coverage.csv", cov, delimiter=",",
           header="rows N=" + " ".join(map(str, Ns)) + "; cols K=" + " ".join(map(str, Ks)))
np.savetxt("figures/ext02_grid_rate.csv", rate, delimiter=",",
           header="rows N=" + " ".join(map(str, Ns)) + "; cols K=" + " ".join(map(str, Ks)))
