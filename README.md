# TEL510E Project: LEO downlink coverage and rate (Okati et al., 2020)

Reproduction of every result figure of

> N. Okati, T. Riihonen, D. Korpi, I. Angervuori, R. Wichman, "Downlink Coverage and
> Rate Analysis of Low Earth Orbit Satellite Constellations Using Stochastic Geometry,"
> *IEEE Transactions on Communications*, 2020. arXiv:2004.13378

The analytical expressions (Theorems 1-4) are evaluated by numerical integration and
checked against our own Monte Carlo simulation. Walker constellations are simulated
explicitly, and the effective number of satellites N_eff is fitted as in Sec. V-B.

## Run

```
pip install numpy scipy matplotlib
bash run_all.sh          # all figures and extensions, about 30-35 min on a laptop CPU
python3 fig07_...py      # or one figure at a time
```

Each script writes `figures/<name>.png` and the plotted numbers to `figures/<name>.csv`.

| Paper figure | Script | Content |
|---|---|---|
| Fig. 1 | `fig01_constellations.py` | Random and Walker constellations with spherical Voronoi cells |
| Fig. 2 | (geometry sketch, drawn in the report) | |
| Fig. 3 | `fig03_coverage_vs_threshold.py` | Coverage vs SINR threshold, Theorem 1 vs simulation |
| Fig. 4 | `fig04_rate_vs_K.py` | Rate vs number of channels K, Theorems 3-4 vs simulation |
| Fig. 5 | `fig05_coverage_vs_K.py` | Coverage vs K, Theorems 1-2 |
| Figs. 6-7 | `fig06_07_walker_coverage.py` | Walker vs random coverage, without and with N_eff |
| Figs. 8, 11 | `fig08_11_latitude.py` | Coverage and rate vs user latitude, N_eff on right axis |
| Figs. 9-10 | `fig09_10_walker_rate.py` | Walker vs random rate vs K, without and with N_eff |
| Figs. 12-13 | `fig12_13_altitude.py` | Coverage and rate vs altitude with constant N_eff |

The paper itself is not included (copyright); it is available at https://arxiv.org/abs/2004.13378.

Code layout: `leo.py` holds the model (geometry, Theorems 1-4, Walker generator, Monte
Carlo, N_eff fit); `common.py` holds parameters and plotting helpers.

## Parameters and modelling choices

Paper parameters: N = 720, altitude 1200 km, K = 20, p_s = p_i = 10 W, noise -98 dBm,
alpha = 2 or 4, T = 0 dB where one threshold is needed (Figs. 5, 8, 12).

Choices the paper does not state explicitly:

1. **Distance unit km.** The path loss r^-alpha has no reference constant, so the unit
   changes the SNR. With km, Fig. 3 behaves as the paper describes (alpha = 2 saturates
   above 20 dB and reaches zero near 80 dB) and all later figures match.
2. **"Non-fading" means no fading on any link.** Sec. V says all channel gains are set
   to one, and Figs. 4-5 indeed match only when the interfering links are also unfaded
   (Theorem 2 with Corollary 3). With Rayleigh interferers and an unfaded serving link
   the coverage at K = 10 would be 0.41 instead of 0.31.
3. **Walker constellations:** 18 planes x 40 satellites, phasing F = 1, polar orbits as
   Walker-star and inclined orbits as Walker-delta. Each Monte Carlo trial uses a random
   time and user longitude. Results hardly change with 12, 24 or 36 planes or F = 5
   (rate at the equator 0.266-0.271 bit/s/Hz).
4. **Channel assignment:** satellites are split at random into K equal groups per trial.
5. **N_eff fit:** mean absolute error between Theorem 1 and the Walker simulation at
   T = -20, -10, ..., 30 dB (Fig. 7); for Figs. 8 and 11 it is then refined on the plotted
   metric (coverage at 0 dB, or rate), as Sec. V-B describes. Figs. 12-13 use the N_eff
   values printed in the paper's legends.
6. **Integration:** Theorem 1 by direct quadrature; Theorem 2 by Gil-Pelaez inversion of
   the interference characteristic function (closed form for alpha = 2); rates from
   E[log2(1+SINR)] = integral of P(SINR > 2^c - 1) over c.

## Reproduction results

| Fig. | Paper | This work |
|---|---|---|
| 3 | analysis = simulation | max abs. error 0.002 (alpha = 2), 0.005 (alpha = 4) |
| 4 | rate peak at K = 45, about 0.197 (Thm 3) | peak at K = 45, 0.196; Thm 4 matches with all links unfaded |
| 5 | Thm 2 at K = 10: 0.305, K = 40: 0.95 | 0.313 and 0.939 |
| 7 | N_eff(90, 70, 40 deg; 30 deg) = 565, 625, 890 | 557, 628, 902 |
| 8 | 40 deg orbits: coverage peaks near 0.87 at 70 deg latitude, 0 above 75 deg | peak 0.84 at 70 deg, 0 above 75 deg; polar 0.72 at the equator (paper 0.73) |
| 9 | optimal K grows as inclination drops | optimal K = 36, 36, 60 (Walker) and 45 (random) |
| 10 | N_eff = 560, 630, 880 | 565, 637, 883 |
| 11 | polar rate at the equator about 0.31; 40 deg orbits peak about 0.92 at 70 deg | 0.27 and 0.76 (gap, see below) |
| 12 | coverage peak about 0.95 below 200 km; declines with altitude | peak 0.953 at 60-120 km; 0.50 (N = 510) and 0.24 (N = 1064) at 2000 km |
| 13 | rate peak about 1.25 at low altitude | peak 1.20-1.24 at 40-70 km |

Remaining gaps to discuss in the report:

- **Fig. 11, Walker rates:** at a few points (polar orbits near the equator, 40 deg orbits
  at 70 deg latitude) our Walker rate is 13-17% below the paper, while coverage at 0 dB
  at the same points matches (0.72 vs 0.73, 0.84 vs 0.87). Changing the number of planes or the
  phasing does not close the gap, so it most likely comes from a simulation detail the
  paper does not give (for example how channels are assigned in the Walker simulation).
- **N_eff is metric-dependent:** a single N_eff fitted over many thresholds does not match
  the 40 deg constellation at 55-65 deg latitude at T = 0 dB, which is why the paper (and
  we) refine N_eff on the target metric. Both fits are saved in the Fig. 8 CSV.

## Extensions

| Script | Figure | Question |
|---|---|---|
| `ext01_failures.py` | `figures/ext01_failures.png` | Failure scenario: does Theorem 1/3 with N = N_eff (1 - f) still predict a damaged Walker constellation? |
| `ext02_dimensioning.py` | `figures/ext02_dimensioning.png` | Dimensioning: which number of channels K meets 90 % coverage for a given N, and what rate does it cost? |

**Extension 1, satellite failures** (polar Walker, user latitude 30 deg, K = 20; a
fraction f of the 720 satellites fails, either at random or as whole orbital planes).
N_eff is fitted once on the intact constellation at alpha = 2 (556 for coverage, 568 for
rate) and scaled linearly as N_eff (1 - f), which the paper suggests in Sec. V-B.

- alpha = 2 (interference-limited): the linear scaling works for both failure patterns.
  Rate is predicted within about 2 %, coverage within about 0.015, up to f = 0.5.
  Per-user coverage and rate *increase* with failures because each channel has fewer
  co-channel interferers (satellite load is not modelled).
- alpha = 4 (noise-limited): the N_eff fitted at alpha = 2 underestimates the intact
  constellation (coverage 0.80 vs 0.83), so N_eff does not fully transfer between path-loss
  exponents. Whole-plane failures behave differently from random ones: beyond f of about
  0.2 coverage falls (0.845 to 0.819) because failed planes leave gaps with no nearby
  satellite, while random failures keep improving it. A thinned BPP cannot represent this
  correlated failure pattern.

**Extension 2, (N, K) dimensioning** (random constellation, h = 1200 km, alpha = 2, T = 0 dB).
Coverage is set mainly by the number of satellites per channel N/K: 90 % coverage needs
about 7-8 satellites per channel, while the rate-optimal design uses about 15-16. For
N = 720, the rate-optimal choice is K = 48 (rate 0.196) and 90 % coverage needs K = 97.
Across N = 180-2880, planning for 90 % coverage costs 14-22 % of the maximum rate.

## AI assistance

Code was written with the help of an AI assistant (Claude); this is declared in the report.


## Report and interactive demos

- `report/main.tex` and `report/TEL510E_report.pdf`: the project report; `make_report_figs.py` re-plots the CSVs in `figures/` into `report/figs/`.
- `interactive/coverage_explorer.html`: change N, K, altitude, path-loss exponent, threshold and failed satellites and see Theorems 1 and 3 recomputed live beside an animated constellation.
- `interactive/model_demos.html`: Monte Carlo converging onto Theorem 1, Lemma 1 (R² uniform) and the latitude density behind N_eff.

Both pages are self-contained: open them in a browser, no installation needed.
