"""Re-plots every result from figures/*.csv at IEEE column size (vector PDF) for the
report. No simulation is run here: run run_all.sh first."""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

SRC = os.path.join(os.path.dirname(os.path.abspath(__file__)), "figures")
OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "report", "figs")
os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({"font.size": 7.5, "axes.grid": True, "grid.alpha": 0.3,
                     "legend.fontsize": 6.3, "lines.linewidth": 1.1, "lines.markersize": 3.5,
                     "figure.figsize": (3.45, 2.35), "axes.labelsize": 7.5,
                     "legend.handlelength": 1.8, "legend.borderpad": 0.3,
                     "legend.labelspacing": 0.25})
SLIDES = bool(os.environ.get("SLIDES"))
if SLIDES:  # larger type for presentation slides, PNG output
    OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "slide_figs")
    os.makedirs(OUT, exist_ok=True)
    plt.rcParams.update({"font.size": 10.5, "legend.fontsize": 8.6, "axes.labelsize": 10.5,
                         "xtick.labelsize": 9.5, "ytick.labelsize": 9.5,
                         "lines.linewidth": 1.5, "lines.markersize": 4.5,
                         "figure.figsize": (4.2, 2.9)})
C = {90: "tab:blue", 70: "tab:red", 40: "k"}
M = {90: "o", 70: "s", 40: "D"}
INC = {90: r"90$^\circ$ (polar)", 70: r"70$^\circ$", 40: r"40$^\circ$"}


def load(name):
    return np.genfromtxt(os.path.join(SRC, name + ".csv"), delimiter=",", names=True)


def out(fig, name):
    fig.tight_layout(pad=0.3)
    fig.savefig(os.path.join(OUT, name + (".png" if SLIDES else ".pdf")),
                dpi=300 if SLIDES else None)
    plt.close(fig)
    print("wrote", name)


# Fig. 3 --------------------------------------------------------------------
d = load("fig03_coverage_vs_threshold")
fig, ax = plt.subplots()
for a, c in ((2, "tab:blue"), (4, "tab:red")):
    ax.plot(d["T_dB"], d[f"thm1_a{a}"], "-", color=c, label=fr"Thm. 1, $\alpha={a}$")
    ax.plot(d["T_dB"][::3], d[f"sim_a{a}"][::3], "o", mfc="none", color=c,
            label=fr"Sim., $\alpha={a}$")
ax.set(xlabel="SINR threshold $T$ (dB)", ylabel="Coverage probability $P_c$")
ax.legend()
out(fig, "fig03")

# Fig. 4 --------------------------------------------------------------------
d = load("fig04_rate_vs_K")
fig, ax = plt.subplots()
for key, c, m, lab in (("3_a2", "tab:blue", "o", r"Thm. 3, $\alpha=2$"),
                       ("3_a4", "tab:red", "*", r"Thm. 3, $\alpha=4$"),
                       ("4_a2", "k", "s", r"Thm. 4 (no fading), $\alpha=2$")):
    ax.plot(d["K"], d["sim" + key], "-", color=c, lw=0.8)
    ax.plot(d["K"], d["thm" + key], m, mfc="none", color=c, label=lab)
ax.plot([], [], "-", color="gray", lw=0.8, label="Simulation")
ax.axvline(45, color="gray", ls=":", lw=0.8)
ax.set(xlabel="Number of channels $K$", ylabel="Average rate (bit/s/Hz)")
ax.legend()
out(fig, "fig04")

# Fig. 5 --------------------------------------------------------------------
d = load("fig05_coverage_vs_K")
fig, ax = plt.subplots()
for t, s, c, m, lab in (("thm1_a2", "sim1_a2", "tab:blue", "o", r"Thm. 1, $\alpha=2$"),
                        ("thm1_a4", "sim1_a4", "tab:red", "*", r"Thm. 1, $\alpha=4$"),
                        ("thm2_a2", "sim2_a2", "k", "s", r"Thm. 2 (no fading), $\alpha=2$")):
    ax.plot(d["K"], d[t], "-" + m, color=c, mfc="none", label=lab)
    ax.plot(d["K"], d[s], "x", color=c, ms=4)
ax.plot([], [], "x", color="gray", label="Simulation")
ax.set(xlabel="Number of channels $K$", ylabel="Coverage probability $P_c$")
ax.legend(loc="lower right")
out(fig, "fig05")

# Figs. 6-7 -----------------------------------------------------------------
d6, d7 = load("fig06_walker_vs_random_coverage"), load("fig07_neff_coverage")
neff7 = d7["neff"][:3]
fig, ax = plt.subplots()
ax.plot(d6["T_dB"], d6["thm1_N720"], "-", color="tab:green", lw=1.6, label="Thm. 1, $N=720$")
for i, ls in zip((90, 70, 40), ("--", "-.", ":")):
    ax.plot(d6["T_dB"], d6[f"walker_{i}"], ls, color=C[i], label=f"Walker {INC[i]}")
ax.set(xlabel="SINR threshold $T$ (dB)", ylabel="Coverage probability $P_c$")
ax.legend()
out(fig, "fig06")
fig, ax = plt.subplots()
fitT = np.isin(d7["T_dB"], np.arange(-20, 31, 10))
for i, n in zip((90, 70, 40), neff7):
    ax.plot(d7["T_dB"], d7[f"thm1_neff_{i}"], "-", color=C[i],
            label=fr"Thm. 1, $N_{{eff}}={n:.0f}$")
    ax.plot(d7["T_dB"][~fitT], d7[f"walker_{i}"][~fitT], M[i], mfc="none", color=C[i])
    ax.plot(d7["T_dB"][fitT], d7[f"walker_{i}"][fitT], M[i], color=C[i])
ax.plot([], [], "o", color="gray", mfc="none", label="Walker sim. (filled: fit points)")
ax.set(xlabel="SINR threshold $T$ (dB)", ylabel="Coverage probability $P_c$")
ax.legend()
out(fig, "fig07")

# Figs. 8 and 11 ------------------------------------------------------------
for name, ylab, ref in (("fig08_coverage_vs_latitude", "Coverage probability $P_c$", 0.592),
                        ("fig11_rate_vs_latitude", "Average rate (bit/s/Hz)", 0.146)):
    d = load(name)
    fig, ax = plt.subplots(figsize=(4.2, 3.9) if SLIDES else (3.45, 3.2))
    ax2 = ax.twinx()
    for i in (90, 70, 40):
        ax.plot(d["lat"], d[f"sim_{i}"], M[i], mfc="none", color=C[i])
        ax.plot(d["lat"], d[f"thm_{i}"], "-", color=C[i], label=f"Walker {INC[i]}")
        ax2.plot(d["lat"], d[f"neff_{i}"], ":", color=C[i], lw=0.9)
    ax.axhline(ref, color="tab:green", lw=1.2, label="Random, $N=720$")
    ax.plot([], [], "o", mfc="none", color="gray", label="markers: Walker sim.")
    ax.plot([], [], ":", color="gray", label=r"dotted: $N_{eff}$ (right axis)")
    ax.set(xlabel=r"User latitude $\phi_u$ (deg)", ylabel=ylab, ylim=(0, None))
    ax2.set(ylabel=r"$N_{eff}$", ylim=(0, 3000))
    ax2.grid(False)
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.2), ncol=2,
              fontsize=7.6 if SLIDES else 5.8)
    out(fig, name[:5])

# Figs. 9-10 ----------------------------------------------------------------
d9, d10 = load("fig09_walker_vs_random_rate"), load("fig10_neff_rate")
neff10 = d10["neff"][:3]
fig, ax = plt.subplots()
ax.plot(d9["K"], d9["thm3_N720"], "-", color="tab:green", lw=1.6, label="Thm. 3, $N=720$")
for i, ls in zip((90, 70, 40), ("--", "-.", ":")):
    y = d9[f"walker_{i}"]
    ax.plot(d9["K"], y, ls, color=C[i], label=f"Walker {INC[i]}")
    ax.plot(d9["K"][np.argmax(y)], y.max(), M[i], color=C[i])
ax.set(xlabel="Number of channels $K$", ylabel="Average rate (bit/s/Hz)")
ax.legend()
out(fig, "fig09")
fig, ax = plt.subplots()
for i, n in zip((90, 70, 40), neff10):
    ax.plot(d10["K"], d10[f"thm3_neff_{i}"], "-", color=C[i], label=fr"Thm. 3, $N_{{eff}}={n:.0f}$")
    ax.plot(d10["K"], d10[f"walker_{i}"], M[i], mfc="none", color=C[i])
ax.plot([], [], "o", color="gray", mfc="none", label="Walker sim.")
ax.set(xlabel="Number of channels $K$", ylabel="Average rate (bit/s/Hz)")
ax.legend()
out(fig, "fig10")

# Figs. 12-13 ---------------------------------------------------------------
for name, ylab, cols in (
        ("fig12_coverage_vs_altitude", "Coverage probability $P_c$",
         [("N510", 90, 30, "-"), ("N1064", 90, 60, ":"), ("N553", 70, 30, "-"),
          ("N1009", 70, 60, ":"), ("N743", 40, 0, "--"), ("N899", 40, 30, "-")]),
        ("fig13_rate_vs_altitude", "Average rate (bit/s/Hz)",
         [("N550", 90, 30, "-"), ("N1150", 90, 60, ":"), ("N610", 70, 30, "-"),
          ("N950", 70, 60, ":"), ("N800", 40, 0, "--"), ("N890", 40, 30, "-")])):
    d = load(name)
    fig, ax = plt.subplots()
    for col, inc, lat, ls in cols:
        ax.plot(d["h_km"], d[col], ls, color=C[inc],
                label=fr"$N_{{eff}}({inc}^\circ,{lat}^\circ)={col[1:]}$")
    ax.set(xlabel=r"Altitude $r_{min}$ (km)", ylabel=ylab, xlim=(0, 2000), ylim=(0, None))
    ax.legend(ncol=2, fontsize=7.5 if SLIDES else 5.8, loc="upper right")
    out(fig, name[:5])

# Extension 1 ----------------------------------------------------------------
d = load("ext01_failures")
fr, fp, fl = d["f_random"][:7], d["f_planes"][:7], d["f_line"]
for a in (2, 4):
    fig, axs = plt.subplots(1, 2, figsize=(5.6, 2.75) if SLIDES else (3.45, 1.85))
    for ax, q, lab, th in ((axs[0], "cov", "$P_c$ at $T=0$ dB", 1), (axs[1], "rate", "Rate (bit/s/Hz)", 3)):
        ax.plot(fl, d[f"thm_{q}_a{a}"], "-", color="k", label=fr"Thm. {th}, $N_{{eff}}(1-f)$")
        ax.plot(fr, d[f"sim_random_{q}_a{a}"][:7], "o", mfc="none", color="tab:blue",
                label="random failures")
        ax.plot(fp, d[f"sim_planes_{q}_a{a}"][:7], "s", color="tab:red", ms=3,
                label="whole planes")
        ax.set(xlabel="Failed fraction $f$", ylabel=lab)
        ax.tick_params(labelsize=9 if SLIDES else 6.5)
    axs[0].legend(fontsize=8 if SLIDES else 5.5)
    fig.suptitle(fr"$\alpha={a}$", fontsize=11 if SLIDES else 7.5, y=0.99)
    out(fig, f"ext01_a{a}")

# Extension 2 ----------------------------------------------------------------
cov = np.loadtxt(os.path.join(SRC, "ext02_grid_coverage.csv"), delimiter=",")
hdr = open(os.path.join(SRC, "ext02_grid_coverage.csv")).readline()
Ns = np.array(hdr.split("rows N=")[1].split(";")[0].split(), float)
Ks = np.array(hdr.split("cols K=")[1].split(), float)
d = load("ext02_dimensioning")
fig, ax = plt.subplots(figsize=(5.6, 3.9) if SLIDES else (3.45, 2.5))
m = ax.pcolormesh(Ks, Ns, cov, shading="nearest", cmap="viridis")
cb = fig.colorbar(m, ax=ax, pad=0.02)
cb.set_label("$P_c$ at $T=0$ dB")
ax.contour(Ks, Ns, cov, levels=[0.9], colors="w", linewidths=1.0)
ax.plot(d["K_rate_opt"], d["N"], "r^-", ms=3, label="rate-optimal $K$")
ax.plot(d["K_cov90"], d["N"], "wo--", ms=3, label=r"smallest $K$ with $P_c\geq 0.9$")
ax.set(xscale="log", yscale="log", xlabel="Number of channels $K$",
       ylabel="Number of satellites $N$")
ax.legend(loc="lower right", fontsize=8.5 if SLIDES else 6)
ax.grid(False)
out(fig, "ext02")
