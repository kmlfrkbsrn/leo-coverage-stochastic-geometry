"""Shared settings and helpers for the figure scripts."""
import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

OUT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "figures")
os.makedirs(OUT, exist_ok=True)

N, H, K = 720, 1200.0, 20            # paper defaults
K_LIST = [10, 12, 18, 20, 24, 30, 40, 45, 60, 72, 80, 90, 144]   # divisors of 720 used in Figs. 4-5
T0 = 1.0                              # 0 dB threshold for Figs. 5, 8, 12
N_MC = 20_000                         # Monte Carlo realisations per point

# Walker constellations (assumption, see README): 18 planes x 40 satellites,
# phasing F = 1; polar orbits as Walker-star, inclined orbits as Walker-delta.
WALKER = {
    90: (18, 1, 90.0, True),
    87.9: (18, 1, 87.9, True),
    70: (18, 1, 70.0, False),
    40: (18, 1, 40.0, False),
}

plt.rcParams.update({"font.size": 10, "axes.grid": True, "grid.alpha": 0.3,
                     "figure.figsize": (6, 4.2), "savefig.dpi": 150})


def save(fig, name, **columns):
    """Save a figure as PNG and its curves as CSV (one column per array)."""
    fig.tight_layout()
    fig.savefig(os.path.join(OUT, name + ".png"))
    if columns:
        n = max(len(np.atleast_1d(v)) for v in columns.values())
        cols = []
        for key, v in columns.items():
            v = np.atleast_1d(np.asarray(v, float))
            cols.append(np.pad(v, (0, n - len(v)), constant_values=np.nan))
        np.savetxt(os.path.join(OUT, name + ".csv"), np.column_stack(cols),
                   delimiter=",", header=",".join(columns), comments="")
    plt.close(fig)
    print("saved", name)
