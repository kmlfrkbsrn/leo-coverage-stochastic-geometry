"""Fig. 1: example constellations with the spherical Voronoi cells of the nearest
satellite: (a) random, (b) polar 87.9 deg, (c) 70 deg, (d) 40 deg (N = 720).
Orthographic view of the visible hemisphere."""
import numpy as np
import matplotlib.pyplot as plt
from scipy.spatial import SphericalVoronoi
from leo import random_constellation, walker_elements, walker_positions
from common import N, H, WALKER, save

VIEW_LAT, VIEW_LON = np.deg2rad(25), np.deg2rad(20)
view = np.array([np.cos(VIEW_LAT) * np.cos(VIEW_LON),
                 np.cos(VIEW_LAT) * np.sin(VIEW_LON), np.sin(VIEW_LAT)])
east = np.cross([0, 0, 1], view); east /= np.linalg.norm(east)
north = np.cross(view, east)


def project(p):
    return p @ east, p @ north, p @ view


def draw(ax, pts, title):
    pts = pts / np.linalg.norm(pts, axis=1, keepdims=True)
    sv = SphericalVoronoi(pts)
    sv.sort_vertices_of_regions()
    for region in sv.regions:
        v = sv.vertices[region]
        for a, b in zip(v, np.roll(v, -1, axis=0)):
            t = np.linspace(0, 1, 12)[:, None]
            arc = (1 - t) * a + t * b
            arc /= np.linalg.norm(arc, axis=1, keepdims=True)
            x, y, z = project(arc)
            x[z < 0] = np.nan
            ax.plot(x, y, color="tab:red", lw=0.4)
    x, y, z = project(pts)
    ax.plot(x[z > 0], y[z > 0], ".", color="tab:blue", ms=1.6)
    ax.add_patch(plt.Circle((0, 0), 1, fill=False, lw=0.8))
    ax.set(aspect="equal", xlim=(-1.05, 1.05), ylim=(-1.05, 1.05))
    ax.set_title(title, fontsize=8)
    ax.axis("off")


rng = np.random.default_rng(11)
import sys
W = (7.1, 2.0) if "--report" in sys.argv else (12, 3.4)
fig, axs = plt.subplots(1, 4, figsize=W)
draw(axs[0], random_constellation(N, H, rng, 1)[0], "(a) Random")
for ax, inc, title in zip(axs[1:], (87.9, 70, 40),
                          (r"(b) Polar, 87.9$^\circ$", r"(c) Inclined, 70$^\circ$",
                           r"(d) Inclined, 40$^\circ$")):
    raan, u, i = walker_elements(N, *WALKER[inc][:2], WALKER[inc][2], WALKER[inc][3])
    pos = walker_positions(raan, u, i, H, np.array([0.1]), np.array([0.0]))[0]
    draw(ax, pos, title)
if "--report" in sys.argv:
    fig.tight_layout(pad=0.6)
    fig.subplots_adjust(top=0.86)
    fig.savefig("report/figs/fig01.pdf")
else:
    save(fig, "fig01_constellations")
