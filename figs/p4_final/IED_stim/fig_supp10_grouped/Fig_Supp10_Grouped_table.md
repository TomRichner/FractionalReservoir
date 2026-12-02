# Supplementary S10, panels B to D: burst_mode stage

Source: `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\IED_model\ied_stim_production\burst_mode\burst_mode_index.mat`. Network bursting_pairs under sfa3_std1 (n = 50), a DC step of 0.4 to every neuron at t = 50 s (staircase [0 0.4], 50 s per level, white-noise probe 0.001), fs 500 Hz, sra1. Windows: before [10 50] s, during [60 100] s. Rates in 1/s: the frozen-gain mode is (lambda_1(M) - 1)/tau_d with tau_d = 0.1 s; the boundary is Re = 0.

## Per network

Bursts before / during the step; frozen-gain (FG) and full-Jacobian (FJ) mode: crossings of the boundary before the step, bursts with a coinciding crossing, median lead of the crossing over the burst onset (s), share of time beyond the boundary before / during the step, largest Re during the step (1/s); frozen arm: share beyond during, bursts during, mean E rate during; synchrony rho of the E dendritic potentials before / during / during with adaptation frozen.

| Seed | Bursts b/d | FG cross | FG bursts with | FG lead | FJ cross | FJ bursts with | FJ lead | FG beyond b/d | FJ beyond b/d | FG max d | FJ max d | Frozen beyond d | Frozen bursts d | Frozen rate E d | Rate E b/d | Gain EE b/d | rho b/d/frozen |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| 42 42 | 13 / 0 | 26 | 13 | 0.44 | 13 | 13 | 0.38 | 0.21 / 0.00 | 0.16 / 0.00 | -1.63 | -1.79 | 0.00 | 0 | 0.94 | 0.080 / 0.298 | 0.28 / 0.39 | 0.38 / 0.21 / 0.04 |
| 1 1 | 13 / 0 | 25 | 13 | 0.55 | 13 | 13 | 0.39 | 0.25 / 0.99 | 0.17 / 0.31 | +4.40 | +0.46 | 0.00 | 0 | 0.73 | 0.074 / 0.257 | 0.25 / 0.33 | 0.25 / 0.34 / 0.06 |
| 2 2 | 0 / 0 | 30 | 0 | NaN | 30 | 0 | NaN | 0.69 / 0.26 | 0.64 / 0.00 | +0.10 | -1.43 | 0.00 | 0 | 0.98 | 0.039 / 0.279 | 0.37 / 0.35 | 0.08 / 0.23 / 0.04 |
| 3 3 | 13 / 0 | 12 | 13 | 0.43 | 12 | 13 | 0.37 | 0.18 / 0.85 | 0.16 / 0.00 | +0.24 | -0.91 | 0.00 | 0 | 0.92 | 0.099 / 0.331 | 0.24 / 0.38 | 0.52 / 0.32 / 0.03 |
| 4 4 | 11 / 0 | 23 | 11 | 0.45 | 11 | 11 | 0.37 | 0.16 / 0.00 | 0.14 / 0.00 | -0.01 | -1.15 | 0.00 | 0 | 1.00 | 0.098 / 0.368 | 0.22 / 0.36 | 0.63 / 0.21 / 0.02 |
| 5 5 | 12 / 0 | 25 | 12 | 0.43 | 13 | 12 | 0.36 | 0.25 / 0.00 | 0.15 / 0.00 | -1.08 | -1.88 | 0.00 | 0 | 0.91 | 0.098 / 0.349 | 0.22 / 0.31 | 0.43 / 0.18 / 0.04 |
| 6 6 | 12 / 0 | 12 | 12 | 0.54 | 12 | 12 | 0.44 | 0.20 / 1.00 | 0.17 / 0.00 | +1.03 | -1.15 | 0.00 | 0 | 0.68 | 0.103 / 0.337 | 0.21 / 0.35 | 0.56 / 0.17 / 0.41 |
| 7 7 | 12 / 0 | 25 | 12 | 0.50 | 12 | 12 | 0.37 | 0.24 / 0.00 | 0.15 / 0.00 | -1.78 | -1.54 | 0.00 | 0 | 0.94 | 0.082 / 0.293 | 0.24 / 0.30 | 0.43 / 0.25 / 0.04 |
| 8 8 | 22 / 0 | 44 | 22 | 0.55 | 22 | 22 | 0.50 | 0.43 / 0.00 | 0.34 / 0.00 | -1.92 | -1.50 | 0.00 | 0 | 0.86 | 0.065 / 0.229 | 0.34 / 0.31 | 0.12 / 0.14 / 0.02 |

Stage time: 1.7 min on 12 worker(s); per network 101, 71, 72, 74, 74, 72, 73, 73, 71 s.

## Panel A: modular model, change with stimulation (%), per network from its block means

Source: `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\IED_model\ied_stim_production\summary.mat`. Two columns, SFA and depression (the rate column was removed on 2026-11-23).

| Seed | SFA | Depression 1 - b_1 |
|---|---|---|
| 42 | +49.6 | +20.4 |
| 73 | +47.3 | +21.2 |
| 101 | +56.9 | +27.0 |
| 137 | +41.7 | +16.0 |
| 211 | +63.9 | +31.7 |
| 307 | +55.1 | +24.7 |
| 409 | +53.6 | +25.2 |
| 503 | +54.5 | +24.7 |
| 601 | +53.1 | +23.5 |
| 709 | +50.2 | +21.3 |
| 811 | +58.2 | +27.8 |
| 907 | +45.9 | +18.7 |
| median | +53.4 | +24.1 |

Panel B: network [42 42], window [45 65] s; intact and frozen from t = 49.998 s (the last sample before the step). Drawn: mean E rate, mean (c/K) sum a of E, mean E-to-E depression factor.
