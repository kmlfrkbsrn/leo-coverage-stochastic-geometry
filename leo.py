"""
Core model for reproducing Okati et al., IEEE Trans. Commun. 2020 (arXiv:2004.13378).

Downlink of a LEO constellation: N satellites at altitude h, K orthogonal channels
(N/K satellites per channel), user served by the nearest satellite, co-channel
visible satellites interfere. Distances in km (see README for why).

Contents
- geometry helpers (Lemma 1, Lemma 2)
- coverage_analysis(): Theorem 1 (Rayleigh serving link), numerical integration
- rate_from_coverage(): E[log2(1+SINR)]/K = (1/K) * int_0^inf Pc(2^c - 1) dc
- constellations: random (BPP) and Walker (delta / star)
- monte_carlo(): SINR samples for any constellation and fading choice
"""
import numpy as np
from scipy.special import sici

R_E = 6371.0                      # Earth radius [km]
NOISE_W = 10 ** ((-98 - 30) / 10)  # -98 dBm
P_TX = 10.0                        # ps = pi = 10 W


# ----------------------------------------------------------------- geometry
class Geo:
    def __init__(self, h):
        self.h = h
        self.rs = R_E + h
        self.rmax = np.sqrt(2 * R_E * h + h ** 2)

    def F(self, r):
        """Lemma 1: CDF of user-satellite distance for one uniform satellite."""
        return np.clip((r ** 2 - self.h ** 2) / (4 * R_E * self.rs), 0.0, 1.0)

    def f(self, r):
        return r / (2 * R_E * self.rs)

    def f0(self, r0, N):
        """Lemma 2: PDF of the distance to the nearest of N satellites."""
        return N * (1 - self.F(r0)) ** (N - 1) * self.f(r0)


# ------------------------------------------------------------ analysis (Thm 1)
def coverage_analysis(T_lin, N, h, K, alpha, ps=P_TX, pi=P_TX, noise=NOISE_W,
                      interf_fading="rayleigh", n_r0=1200, n_r=600):
    """Coverage probability, Rayleigh-faded serving link (Theorem 1).

    Given r0, the other M = N/K - 1 co-channel satellites are i.i.d. with density
    f(r)/(1-F(r0)) on r > r0; each interferes only when visible (r <= rmax).
    P(SINR>T | r0) = exp(-s*noise) * [1 - p_vis + E(1{vis} L_G(s*pi*r^-a))]^M,
    s = T r0^a / ps, with L_G(x) = 1/(1+x) (Rayleigh) or exp(-x) (no fading).
    """
    g = Geo(h)
    M = N / K - 1          # real-valued so that N_eff need not be a multiple of K
    T_lin = np.atleast_1d(np.asarray(T_lin, float))
    r0 = h + (g.rmax - h) * np.linspace(0.0, 1.0, n_r0) ** 2   # dense near h
    w0 = g.f0(r0, N)
    u = np.linspace(0.0, 1.0, n_r)
    r = r0[:, None] + (g.rmax - r0[:, None]) * u[None, :]
    dens = g.f(r) / (1 - g.F(r0))[:, None] * (g.rmax - r0)[:, None]
    p_vis = (g.F(g.rmax) - g.F(r0)) / (1 - g.F(r0))
    path = pi * r ** (-alpha)
    out = np.empty(T_lin.shape)
    for k, t in enumerate(T_lin):
        s = t * r0 ** alpha / ps
        x = s[:, None] * path
        LG = 1.0 / (1.0 + x) if interf_fading == "rayleigh" else np.exp(-x)
        inner = np.trapezoid(dens * LG, u, axis=1)
        per_sat = 1.0 - p_vis + inner
        out[k] = np.trapezoid(w0 * np.exp(-s * noise) * per_sat ** M, r0)
    return out


def rate_from_coverage(cov_fn, K, c_max=40.0, n_c=200):
    """Average rate (bit/s/Hz, normalised by 1/K) from the coverage curve:
    E[log2(1+SINR)] = int_0^inf P(SINR > 2^c - 1) dc."""
    c = c_max * np.linspace(0.0, 1.0, n_c) ** 2   # dense near c = 0, where P_c can drop fast (small K)
    pc = cov_fn(2.0 ** c - 1.0)
    return np.trapezoid(pc, c) / K


# ------------------------------------------------------------- constellations
def random_constellation(N, h, rng, batch):
    v = rng.standard_normal((batch, N, 3))
    return v * ((R_E + h) / np.linalg.norm(v, axis=2, keepdims=True))


def walker_elements(N, P, F, inc_deg, star=False):
    """Orbital elements of a Walker constellation i:N/P/F.
    Returns RAAN and argument of latitude (rad) for each satellite at t = 0.
    delta: RAAN spread over 360 deg; star: RAAN spread over 180 deg."""
    S = N // P
    j = np.repeat(np.arange(P), S)          # plane index
    k = np.tile(np.arange(S), P)            # slot in plane
    span = np.pi if star else 2 * np.pi
    raan = span * j / P
    u = 2 * np.pi * k / S + 2 * np.pi * F * j / N
    return raan, u, np.deg2rad(inc_deg)


def walker_positions(raan, u, inc, h, du, draan):
    """Satellite ECEF-like positions after advancing every argument of latitude
    by du and rotating all planes by draan (both arrays of shape (batch,))."""
    uu = u[None, :] + du[:, None]
    om = raan[None, :] + draan[:, None]
    cu, su = np.cos(uu), np.sin(uu)
    co, so = np.cos(om), np.sin(om)
    ci, si = np.cos(inc), np.sin(inc)
    x = co * cu - so * su * ci
    y = so * cu + co * su * ci
    z = su * si
    return (R_E + h) * np.stack([x, y, z], axis=2)


# ---------------------------------------------------------------- Monte Carlo
def monte_carlo(N, h, K, alpha, n_trials, seed=1, constellation="random",
                walker=None, lat_deg=0.0, serve_fading="rayleigh",
                interf_fading="rayleigh", ps=P_TX, pi=P_TX, noise=NOISE_W,
                chunk=1000, fail_frac=0.0, fail_planes=0):
    """SINR samples for a user at latitude lat_deg.

    constellation="random": BPP on the sphere (latitude irrelevant).
    constellation="walker": walker=(P, F, inc_deg, star). Each trial uses a random
    time (common shift of the argument of latitude) and a random user longitude
    (common RAAN rotation), which samples the user's view over time.
    Channels: a random equal split of the working satellites into K groups per trial.
    Failures (extension): fail_frac removes that fraction of satellites at random in
    each trial; fail_planes removes that many whole orbital planes (Walker only).
    """
    rng = np.random.default_rng(seed)
    g = Geo(h)
    lat = np.deg2rad(lat_deg)
    user = R_E * np.array([np.cos(lat), 0.0, np.sin(lat)])
    if constellation == "walker":
        P, F, inc_deg, star = walker
        raan, u, inc = walker_elements(N, P, F, inc_deg, star)
    out = []
    for start in range(0, n_trials, chunk):
        b = min(chunk, n_trials - start)
        if constellation == "random":
            pos = random_constellation(N, h, rng, b)
        else:
            pos = walker_positions(raan, u, inc, h,
                                   rng.uniform(0, 2 * np.pi, b),
                                   rng.uniform(0, 2 * np.pi, b))
        d = np.linalg.norm(pos - user, axis=2)
        if fail_frac > 0 or fail_planes > 0:
            alive = np.ones((b, N), bool)
            if fail_frac > 0:
                n_fail = int(round(fail_frac * N))
                dead = np.argsort(rng.random((b, N)), axis=1)[:, :n_fail]
                np.put_along_axis(alive, dead, False, axis=1)
            if fail_planes > 0:
                P = walker[0]
                plane = np.repeat(np.arange(P), N // P)
                for t in range(b):
                    alive[t, np.isin(plane, rng.choice(P, fail_planes, replace=False))] = False
            d = np.where(alive, d, np.inf)       # failed satellites are never seen
        vis = d <= g.rmax
        # random equal split into K channels (failed satellites sorted last)
        ch = np.argsort(np.argsort(np.where(np.isfinite(d), rng.random((b, N)), 2.0),
                                   axis=1), axis=1) % K
        rows = np.arange(b)
        idx = np.argmin(d, axis=1)
        r0 = d[rows, idx]
        gs = rng.exponential(1.0, b) if serve_fading == "rayleigh" else np.ones(b)
        gi = (rng.exponential(1.0, (b, N)) if interf_fading == "rayleigh"
              else np.ones((b, N)))
        mask = vis & (ch == ch[rows, idx][:, None])
        mask[rows, idx] = False
        I = np.sum(np.where(mask, gi * pi * d ** (-alpha), 0.0), axis=1)
        sinr = gs * ps * r0 ** (-alpha) / (I + noise)
        sinr[r0 > g.rmax] = 0.0
        out.append(sinr)
    return np.concatenate(out)


def coverage_mc(sinr, T_lin):
    s = np.sort(sinr)
    return 1.0 - np.searchsorted(s, np.atleast_1d(T_lin), side="right") / s.size


def rate_mc(sinr, K):
    return np.mean(np.log2(1.0 + sinr)) / K


# ----------------------------------------- analysis, non-fading serving (Thm 2)
def coverage_analysis_nf(T_lin, N, h, K, ps=P_TX, pi=P_TX, noise=NOISE_W,
                         interf_fading="none", n_r0=200, v_max=4000.0, n_v=24000):
    """Coverage probability with a non-fading serving link, alpha = 2 (Theorem 2).
    interf_fading="none": no fading on the interfering links either (the paper's
    "non-fading environment"); "rayleigh": Rayleigh-faded interferers. The interference CDF is obtained from its
    characteristic function by Gil-Pelaez inversion:
      F_I(x) = A + (1-A)/2 - (1/pi) int_0^inf Im[e^{-iwx}(phi(w) - A)]/w dw,
    with A = P(no visible co-channel interferer). Per interferer, with s = r^2,
    f(r) dr = ds / (4 R rs) and b = w pi (closed forms for alpha = 2):
      Rayleigh:  int ds / (1 - i b/s) = s + i b ln(s - i b)
      no fading: int exp(i b/s) ds    = s exp(i b/s) - i b [Ci(b/s) + i Si(b/s)]
    """
    g = Geo(h)
    M = N / K - 1
    T_lin = np.atleast_1d(np.asarray(T_lin, float))
    r0 = h + (g.rmax - h) * np.linspace(0.0, 1.0, n_r0) ** 2   # dense near h
    w0 = g.f0(r0, N)
    one_m_F = 1 - g.F(r0)
    p_vis = (g.F(g.rmax) - g.F(r0)) / one_m_F
    A = (1 - p_vis) ** M
    # dimensionless frequency v = w * x, finer near 0
    v = np.concatenate([np.logspace(-12, 0, 1500, endpoint=False),
                        np.linspace(1.0, v_max, n_v)])
    out = np.empty(T_lin.shape)
    for k, t in enumerate(T_lin):
        x = ps * r0 ** (-2.0) / t - noise           # interference budget
        ok = x > 0
        cdf = np.zeros_like(r0)
        if ok.any():
            xr = x[ok][:, None]
            b = (v[None, :] / xr) * pi
            S1, S0 = g.rmax ** 2, (r0[ok] ** 2)[:, None]
            if interf_fading == "rayleigh":
                prim = lambda s: s + 1j * b * np.log(s - 1j * b)
            else:
                def prim(s):
                    si, ci = sici(b / s)
                    return s * np.exp(1j * b / s) - 1j * b * (ci + 1j * si)
            inner = (prim(S1) - prim(S0)) / (4 * R_E * g.rs * one_m_F[ok][:, None])
            psi = 1 - p_vis[ok][:, None] + inner
            phi = np.exp(M * np.log(psi))
            Ak = A[ok][:, None]
            integ = np.imag(np.exp(-1j * v[None, :]) * (phi - Ak)) / v[None, :]
            gp = np.trapezoid(integ, v, axis=1)
            cdf[ok] = A[ok] + (1 - A[ok]) / 2 - gp / np.pi
        out[k] = np.trapezoid(w0 * np.clip(cdf, 0, 1), r0)
    return out


# ------------------------------------------------------ effective N (Sec. V-B)
def fit_neff(metric_fn, target, n_lo=None, n_hi=5000.0):
    """N_eff = argmin_N mean|metric_fn(N) - target| (mean absolute error), as in
    Sec. V-B. metric_fn(N) returns an array comparable with target. A coarse
    log-spaced search is followed by a bounded scalar refinement."""
    from scipy.optimize import minimize_scalar
    target = np.asarray(target, float)
    if np.all(target < 1e-3):
        return 0.0                      # no visible satellite at this latitude
    mae = lambda n: float(np.mean(np.abs(metric_fn(n) - target)))
    grid = np.geomspace(n_lo, n_hi, 30)
    errs = [mae(n) for n in grid]
    i = int(np.argmin(errs))
    lo, hi = grid[max(i - 1, 0)], grid[min(i + 1, len(grid) - 1)]
    res = minimize_scalar(mae, bounds=(lo, hi), method="bounded",
                          options={"xatol": 1.0})
    return float(res.x)


def rate_analysis(N, h, K, alpha, fast=False, c_max=None):
    """Theorem 3 (Rayleigh serving link): average rate in bit/s/Hz (1/K normalised)."""
    g = Geo(h)
    if c_max is None:   # largest useful log2(1+SNR): nearest possible satellite, no interference
        c_max = np.log2(1 + P_TX * h ** (-alpha) / NOISE_W) + 3
    kw = dict(n_r0=400, n_r=200) if fast else {}
    return rate_from_coverage(lambda T: coverage_analysis(T, N, h, K, alpha, **kw), K,
                              c_max=c_max, n_c=80 if fast else 200)
