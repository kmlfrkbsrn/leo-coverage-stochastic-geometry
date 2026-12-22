"""Figs. 12 and 13: coverage (T = 0 dB) and average rate vs satellite altitude,
Theorem 1 / Theorem 3 with N = N_eff(inc, lat) kept constant over altitude
(alpha = 2, K = 20). N_eff values are the ones printed in the paper's legends."""
import numpy as np
import matplotlib.pyplot as plt
from leo import coverage_analysis, rate_analysis
from common import K, T0, save

ALPHA = 2
h = np.concatenate([np.arange(10, 200, 10.0), np.arange(200, 2001, 50.0)])
# (label, N_eff for Fig. 12, N_eff for Fig. 13, colour, style)
cases = [(r"$N_{eff}(90^\circ,30^\circ)$", 510, 550, "tab:blue", "-"),
         (r"$N_{eff}(90^\circ,60^\circ)$", 1064, 1150, "tab:blue", ":"),
         (r"$N_{eff}(70^\circ,30^\circ)$", 553, 610, "tab:red", "--"),
         (r"$N_{eff}(70^\circ,60^\circ)$", 1009, 950, "tab:red", "+"),
         (r"$N_{eff}(40^\circ,0^\circ)$", 743, 800, "k", "-."),
         (r"$N_{eff}(40^\circ,30^\circ)$", 899, 890, "k", "^")]

for name, idx, ylab, fn, box in [
        ("fig12_coverage_vs_altitude", 1, "Coverage probability, $P_c$",
         lambda n, hh: coverage_analysis(T0, n, hh, K, ALPHA)[0], [0.4, 0.08, 0.3, 0.32]),
        ("fig13_rate_vs_altitude", 2, "Average data rate (bit/s/Hz)",
         lambda n, hh: rate_analysis(n, hh, K, ALPHA, fast=True), [0.55, 0.45, 0.4, 0.45])]:
    fig, ax = plt.subplots()
    cols = {"h_km": h}
    for case in cases:
        lab, n, c, st = case[0], case[idx], case[3], case[4]
        y = np.array([fn(n, hh) for hh in h])
        fmt = dict(ls=st, color=c) if st in ("-", "--", "-.", ":") else \
            dict(ls="none", marker=st, color=c, ms=4, mfc="none")
        ax.plot(h, y, label=f"{lab} = {n}", **fmt)
        cols[f"N{n}"] = y
        print(name, n, f"peak at h = {h[np.argmax(y)]:.0f} km, value {y.max():.3f}", flush=True)
    ax.set(xlabel=r"Altitude, $r_{min}$ (km)", ylabel=ylab, xlim=(0, 2000), ylim=(0, None))
    ax.legend(fontsize=7, loc="lower left")
    # zoom on the low-altitude peak, as in the paper
    ins = ax.inset_axes(box)
    for case in cases:
        n, c, st = case[idx], case[3], case[4]
        ins.plot(h, cols[f"N{n}"], ls=st if st in ("-", "--", "-.", ":") else "none",
                 marker=None if st in ("-", "--", "-.", ":") else st, color=c, ms=3, mfc="none")
    ins.set(xlim=(0, 400))
    ins.tick_params(labelsize=7)
    save(fig, name, **cols)
