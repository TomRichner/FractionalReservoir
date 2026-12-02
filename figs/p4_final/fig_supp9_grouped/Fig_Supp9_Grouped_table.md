# Supplementary Figure S9: memory

Supplementary Figure S9, memory (drawn by fig_supp9_grouped; run `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir`, grid from `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir`; conditions no_adaptation, sfa1_std1, sfa3_stdc2). (A) Example reconstructions of the past input (black: target; color: the readout) at four delays, with the score of each; the example's two summary axes are left out. (B) Responsive share of neurons, 1 - frac_pinned - frac_silent (time-mean rate neither above 0.9 nor below 0.01), median over seeds, over gain by self-coupling w_self (in multiples of R_W), one map per condition in the layout of Figure 7E; white 0, dark green 1; star: the preset; self-coupling marked at -4, 0 and 6. (C) Memory capacity against lambda_1 with the task input on for every run of that grid, colored by gain, marker area by |w_self| (filled w_self >= 0, ring w_self < 0), open squares at the edge where |lambda_1| exceeds the axis; the statistics boxes of the source figure are in this table, not on the panels. Canvas 864 x 990 px (canvas_w of manuscript_style), type in points by role.

Data read:

- `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir\mc_example\mc_example_data.mat`
- `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir\mc_gain_sweep_selfcoupling\mc_gain_sweep\mc_gain_sweep_results.mat`
- `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir\mc_gain_sweep_selfcoupling\mc_gain_sweep\mc_gain_sweep_results.mat`

## Panel A, fig_memory_capacity_example (its four trace axes): example reconstructions at several delays: The delays drawn and the score of each reconstruction:

- delay = 0.3 seconds,  R^2 = 0.97
- delay = 1.5 seconds,  R^2 = 0.47
- delay = 3.0 seconds,  R^2 = 0.15
- delay = 4.5 seconds,  R^2 = 0.09


## Panel B, map 1 of 3 (fig_mc_gain_bias_maps, rows {'responsive'}): Responsive share (1 - pinned - silent), median over seeds, no_adaptation. Rows: self-coupling w_self; columns: gain.

| | 0.05 | 0.0792 | 0.126 | 0.199 | 0.315 | 0.5 | 0.792 | 1.26 | 1.99 | 3.15 | 5 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 6 | 0 | 0 | 1.73e-18 | 3.47e-18 | 5.2e-18 | 1.04e-17 | 2.43e-17 | 3.47e-17 | -2.78e-17 | 2.78e-17 | 0 |
| 5 | 0 | 1.73e-18 | 1.73e-18 | 5.2e-18 | 5.2e-18 | 1.39e-17 | 3.47e-17 | 3.47e-17 | 0 | -2.78e-17 | 0 |
| 4 | 0 | 1.73e-18 | 1.73e-18 | 5.2e-18 | 8.67e-18 | 2.08e-17 | 3.47e-17 | -2.78e-17 | 2.78e-17 | 0 | 5.55e-17 |
| 3 | 0 | 1.73e-18 | 5.2e-18 | 6.94e-18 | 1.21e-17 | 3.47e-17 | -2.78e-17 | 2.78e-17 | -2.78e-17 | 5.55e-17 | 0 |
| 2 | 0 | 3.47e-18 | 5.2e-18 | 1.04e-17 | 2.78e-17 | -4.16e-17 | 0 | -2.78e-17 | 0 | 0 | 0 |
| 1 | 3.47e-18 | 6.94e-18 | 1.73e-17 | 3.47e-17 | -2.78e-17 | 5.55e-17 | 0 | 0 | 0 | 0.078 | 0.502 |
| 0 | 0.996 | 0.982 | 0.904 | 0.67 | 0.476 | 0.592 | 0.608 | 0.582 | 0.574 | 0.56 | 0.554 |
| -1 | 0.998 | 0.998 | 0.998 | 0.994 | 0.984 | 0.95 | 0.842 | 0.642 | 0.544 | 0.634 | 0.652 |
| -2 | 0.992 | 0.994 | 0.99 | 0.988 | 0.988 | 0.968 | 0.928 | 0.838 | 0.688 | 0.474 | 0.63 |
| -3 | 0.974 | 0.974 | 0.974 | 0.972 | 0.968 | 0.956 | 0.928 | 0.864 | 0.754 | 0.6 | 0.434 |
| -4 | 0.93 | 0.932 | 0.93 | 0.928 | 0.924 | 0.902 | 0.878 | 0.83 | 0.754 | 0.64 | 0.486 |


## Panel B, map 2 of 3 (fig_mc_gain_bias_maps, rows {'responsive'}): Responsive share (1 - pinned - silent), median over seeds, sfa1_std1. Rows: self-coupling w_self; columns: gain.

| | 0.05 | 0.0792 | 0.126 | 0.199 | 0.315 | 0.5 | 0.792 | 1.26 | 1.99 | 3.15 | 5 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 6 | 0 | 0 | 0.002 | 0.002 | 0.002 | 1.39e-17 | 0.002 | 0.002 | 0 | 2.78e-17 | 0 |
| 5 | 0.006 | 0.006 | 0.004 | 0.004 | 0.008 | 0.006 | 0.008 | 0.004 | 0.002 | 0.002 | 0.47 |
| 4 | 0.022 | 0.022 | 0.022 | 0.022 | 0.022 | 0.03 | 0.022 | 0.018 | 0.016 | 0.338 | 0.62 |
| 3 | 0.104 | 0.102 | 0.102 | 0.112 | 0.124 | 0.1 | 0.11 | 0.29 | 0.488 | 0.624 | 0.716 |
| 2 | 0.464 | 0.454 | 0.462 | 0.46 | 0.45 | 0.444 | 0.49 | 0.608 | 0.696 | 0.78 | 0.81 |
| 1 | 0.99 | 0.99 | 0.988 | 0.976 | 0.96 | 0.928 | 0.914 | 0.908 | 0.898 | 0.886 | 0.874 |
| 0 | 1 | 1 | 1 | 0.996 | 0.986 | 0.944 | 0.886 | 0.91 | 0.914 | 0.916 | 0.894 |
| -1 | 0.998 | 0.998 | 0.998 | 0.998 | 0.992 | 0.978 | 0.92 | 0.826 | 0.712 | 0.81 | 0.864 |
| -2 | 0.994 | 0.994 | 0.992 | 0.992 | 0.99 | 0.976 | 0.95 | 0.88 | 0.744 | 0.61 | 0.744 |
| -3 | 0.976 | 0.976 | 0.976 | 0.976 | 0.972 | 0.964 | 0.938 | 0.89 | 0.78 | 0.666 | 0.524 |
| -4 | 0.944 | 0.946 | 0.94 | 0.936 | 0.938 | 0.922 | 0.904 | 0.854 | 0.772 | 0.674 | 0.536 |


## Panel B, map 3 of 3 (fig_mc_gain_bias_maps, rows {'responsive'}): Responsive share (1 - pinned - silent), median over seeds, sfa3_stdc2. Rows: self-coupling w_self; columns: gain.

| | 0.05 | 0.0792 | 0.126 | 0.199 | 0.315 | 0.5 | 0.792 | 1.26 | 1.99 | 3.15 | 5 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 6 | 0.13 | 0.134 | 0.134 | 0.138 | 0.146 | 0.152 | 0.202 | 0.306 | 0.486 | 0.642 | 0.762 |
| 5 | 0.268 | 0.262 | 0.262 | 0.26 | 0.266 | 0.292 | 0.336 | 0.458 | 0.636 | 0.75 | 0.83 |
| 4 | 0.518 | 0.512 | 0.508 | 0.512 | 0.512 | 0.498 | 0.558 | 0.686 | 0.78 | 0.838 | 0.882 |
| 3 | 0.814 | 0.812 | 0.81 | 0.8 | 0.802 | 0.808 | 0.836 | 0.872 | 0.906 | 0.914 | 0.932 |
| 2 | 0.984 | 0.986 | 0.988 | 0.99 | 0.982 | 0.982 | 0.986 | 0.98 | 0.982 | 0.966 | 0.964 |
| 1 | 1 | 1 | 1 | 1 | 1 | 1 | 1 | 0.998 | 0.996 | 0.994 | 0.974 |
| 0 | 1 | 1 | 1 | 1 | 0.996 | 0.982 | 0.956 | 0.958 | 0.98 | 0.984 | 0.968 |
| -1 | 0.998 | 0.998 | 0.998 | 0.998 | 0.994 | 0.98 | 0.954 | 0.89 | 0.804 | 0.878 | 0.928 |
| -2 | 0.994 | 0.994 | 0.994 | 0.992 | 0.988 | 0.98 | 0.954 | 0.898 | 0.806 | 0.714 | 0.83 |
| -3 | 0.976 | 0.978 | 0.976 | 0.976 | 0.972 | 0.966 | 0.938 | 0.892 | 0.8 | 0.698 | 0.676 |
| -4 | 0.948 | 0.946 | 0.942 | 0.936 | 0.94 | 0.928 | 0.908 | 0.86 | 0.78 | 0.686 | 0.582 |


## Panel C, fig_mc_vs_lambda1 (fig_mc_sweep_scatter): memory capacity against lambda_1, every run of the grid: The statistics the source figure prints on its panels (not drawn here):

- No adaptation: Pearson r = 0.17, n = 605; Spearman \rho = 0.09; \lambda_1<0: r = 0.24, n = 547; \lambda_1>0: r = -0.32, n = 58; clipped 552, failed 0
- Single-timescale adaptation: Pearson r = -0.36, n = 605; Spearman \rho = -0.30; \lambda_1<0: r = 0.35, n = 412; \lambda_1>0: r = -0.59, n = 193; clipped 25, failed 0
- Multiple-timescale adaptation: Pearson r = -0.58, n = 605; Spearman \rho = -0.57; \lambda_1<0: r = 0.33, n = 258; \lambda_1>0: r = -0.68, n = 347; clipped 12, failed 0


## Panel C, for the caption: Open squares: runs with |\lambda_1| > 5, drawn at the edge (the source key's note, not drawn on the figure).


