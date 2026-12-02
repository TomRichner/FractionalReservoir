# Main Figure 7: memory

Main Figure 7, memory (drawn by fig_main7_memory; run `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir`, grids from `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir`; conditions no_adaptation, sfa1_std1, sfa3_stdc2). (A) Reconstruction score R^2 of the past input against delay, mean and band over trials as fig_memory_capacity draws them; dotted, the threshold of the memory horizon. (B) Its cumulative sum against delay, mean and band over trials: the memory capacity is the value it reaches. (C) Memory horizon per trial, the same trial joined across conditions, and the median per condition (bar); the conditions are named under the axis, in their colors. (D) Memory capacity of the preset network against the input noise sigma_u: median over networks and interquartile band; the axis is linear from 0 to the largest level, every level at its value. (E) Memory capacity (median over seeds) over gain by self-coupling w_self (in multiples of R_W), one map per condition; star: the preset. (F) lambda_1 with the task input on over the same grid (median over seeds; symmetric-log color scale with its darkest color at zero). The self-coupling axis of (E) and (F) is marked at -4, 0 and 6 (0 lies between grid levels). One key above the top row names the conditions. Panels (D) to (F) are fig_main_mc_grouped's, with its scales. Canvas 864 x 862 px (canvas_w of manuscript_style), type in points by role.

Data read:

- `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir\memory_capacity\MC_sample_hold_20261122_075019_trials15_results.mat`
- `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir\mc_gain_sweep_selfcoupling\mc_gain_sweep\mc_gain_sweep_results.mat`
- `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir\mc_gain_sweep_noise1d_wiener\mc_gain_sweep\mc_gain_sweep_results.mat`

## Panel A, fig_memory_capacity (second axes): reconstruction score R^2 against delay: The mean over trials, per condition. Read back from the axes drawn; x: Delay (s); y: Input reconstruction score (R^2).

| series | n | x | y |
|---|---|---|---|
| No adaptation | 50 | 0.3 to 15 | median 0.002144, range 0.0008349 to 0.00616 |
| Single-timescale adaptation | 50 | 0.3 to 15 | median 0.003899, range 0.001106 to 0.7447 |
| Multiple-timescale adaptation | 50 | 0.3 to 15 | median 0.03972, range 0.001267 to 0.9352 |


## Panel B, fig_memory_capacity (first axes): cumulative memory capacity against delay: The cumulative memory capacity, mean over trials, per condition. Read back from the axes drawn; x: Delay (s); y: Cumulative memory capacity.

| series | n | x | y |
|---|---|---|---|
| line 1 | 50 | 0.3 to 15 | median 0.06219, range 0.00616 to 0.1124 |
| line 2 | 50 | 0.3 to 15 | median 3.65, range 0.7447 to 3.712 |
| line 3 | 50 | 0.3 to 15 | median 7.762, range 0.9352 to 7.998 |


## Panel C, fig_memory_capacity (third axes): memory horizon, paired across conditions: One gray line per trial across the conditions, the points per condition and its median bar. Read back from the axes drawn; x: ; y: Memory horizon (s).

| series | n | x | y |
|---|---|---|---|
| line 1 | 3 | 0.99, 1.99, 2.99 | 0, 4.2, 6.6 |
| line 2 | 3 | 0.9887, 1.989, 2.989 | 0, 0.9, 3.9 |
| line 3 | 3 | 0.9636, 1.964, 2.964 | 0, 2.4, 6 |
| line 4 | 3 | 1.036, 2.036, 3.036 | 0, 1.8, 5.7 |
| line 5 | 3 | 1.01, 2.01, 3.01 | 0, 1.8, 2.7 |
| line 6 | 3 | 1.034, 2.034, 3.034 | 0, 3.3, 4.8 |
| line 7 | 3 | 1.009, 2.009, 3.009 | 0, 0.9, 2.4 |
| line 8 | 3 | 0.9792, 1.979, 2.979 | 0, 4.5, 8.1 |
| line 9 | 3 | 0.994, 1.994, 2.994 | 0, 1.5, 8.1 |
| line 10 | 3 | 1, 2, 3 | 0, 2.1, 4.5 |
| line 11 | 3 | 0.9963, 1.996, 2.996 | 0, 5.1, 7.5 |
| line 12 | 3 | 1.018, 2.018, 3.018 | 0, 1.2, 3.9 |
| line 13 | 3 | 0.9738, 1.974, 2.974 | 0, 0.3, 2.1 |
| line 14 | 3 | 0.9776, 1.978, 2.978 | 0, 1.8, 3 |
| line 15 | 3 | 0.992, 1.992, 2.992 | 0, 0.9, 3.9 |
| scatter 16 | 15 | 0.99, 0.9887, 0.9636, 1.036, 1.01, 1.034, 1.009, 0.9792, 0.994, 1, 0.9963, 1.018, 0.9738, 0.9776, 0.992 | 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0 |
| line 17 | 2 | 0.75, 1.25 | 0, 0 |
| scatter 18 | 15 | 1.99, 1.989, 1.964, 2.036, 2.01, 2.034, 2.009, 1.979, 1.994, 2, 1.996, 2.018, 1.974, 1.978, 1.992 | 4.2, 0.9, 2.4, 1.8, 1.8, 3.3, 0.9, 4.5, 1.5, 2.1, 5.1, 1.2, 0.3, 1.8, 0.9 |
| line 19 | 2 | 1.75, 2.25 | 1.8, 1.8 |
| scatter 20 | 15 | 2.99, 2.989, 2.964, 3.036, 3.01, 3.034, 3.009, 2.979, 2.994, 3, 2.996, 3.018, 2.974, 2.978, 2.992 | 6.6, 3.9, 6, 5.7, 2.7, 4.8, 2.4, 8.1, 8.1, 4.5, 7.5, 3.9, 2.1, 3, 3.9 |
| line 21 | 2 | 2.75, 3.25 | 4.5, 4.5 |


## Panel D, fig_main_mc_grouped (noise panel; fig_mc_noise_sweeps, grid noise1d_wiener): memory capacity against input noise: The median over networks per condition; x is the noise level sigma_u on a linear axis from 0. Read back from the axes drawn; x: Input noise \sigma_u; y: Memory capacity.

| series | n | x | y |
|---|---|---|---|
| No adaptation | 11 | 0, 0.000396, 0.000628, 0.000995, 0.00158, 0.0025, 0.00396, 0.00628, 0.00995, 0.0158, 0.025 | 0.1145, 0.106, 0.1001, 0.1112, 0.1128, 0.1011, 0.09978, 0.1075, 0.09665, 0.1145, 0.118 |
| Single-timescale adaptation | 11 | 0, 0.000396, 0.000628, 0.000995, 0.00158, 0.0025, 0.00396, 0.00628, 0.00995, 0.0158, 0.025 | 3.837, 3.363, 3.779, 4.039, 3.902, 3.653, 2.989, 2.297, 1.62, 1.07, 0.5409 |
| Multiple-timescale adaptation | 11 | 0, 0.000396, 0.000628, 0.000995, 0.00158, 0.0025, 0.00396, 0.00628, 0.00995, 0.0158, 0.025 | 10.38, 9.613, 9.12, 8.516, 7.833, 6.894, 5.624, 4.226, 2.572, 1.622, 0.8217 |


## Panel E, map 1 of 3 (fig_mc_gain_bias_maps): Memory capacity, median over seeds, no_adaptation. Rows: self_coupling; columns: gain.

| | 0.05 | 0.0792 | 0.126 | 0.199 | 0.315 | 0.5 | 0.792 | 1.26 | 1.99 | 3.15 | 5 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 6 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| 5 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| 4 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| 3 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| 2 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 |
| 1 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0 | 0.0898 |
| 0 | 3.13 | 4.07 | 5.44 | 7.78 | 9.52 | 0.114 | 0.122 | 0.104 | 0.0976 | 0.111 | 0.111 |
| -1 | 0.124 | 0.138 | 0.19 | 0.808 | 1.08 | 1.09 | 1.36 | 2.51 | 0.615 | 0.103 | 0.102 |
| -2 | 0.0999 | 0.0997 | 0.0993 | 0.1 | 0.102 | 0.142 | 0.817 | 1.07 | 1.22 | 3.07 | 0.11 |
| -3 | 0.0982 | 0.0981 | 0.098 | 0.0988 | 0.1 | 0.0997 | 0.132 | 0.463 | 0.981 | 1.12 | 1.15 |
| -4 | 0.0993 | 0.0994 | 0.0995 | 0.0996 | 0.0997 | 0.1 | 0.103 | 0.107 | 0.301 | 1.04 | 1.17 |


## Panel E, map 2 of 3 (fig_mc_gain_bias_maps): Memory capacity, median over seeds, sfa1_std1. Rows: self_coupling; columns: gain.

| | 0.05 | 0.0792 | 0.126 | 0.199 | 0.315 | 0.5 | 0.792 | 1.26 | 1.99 | 3.15 | 5 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 6 | 0 | 0 | 0 | 0 | 0 | 0 | 0.264 | 0 | 0 | 0.112 | 0 |
| 5 | 0.265 | 0.303 | 0.36 | 0.434 | 1.21 | 1.19 | 1.1 | 1.15 | 0 | 0.474 | 0.0897 |
| 4 | 2.21 | 2.55 | 2.65 | 2.97 | 3.17 | 2.87 | 4.24 | 2.49 | 1.6 | 0.124 | 0.0995 |
| 3 | 5.56 | 6.29 | 6.74 | 8.24 | 7.02 | 6.32 | 5.24 | 0.144 | 0.109 | 0.102 | 0.102 |
| 2 | 10.3 | 10.1 | 10.6 | 9.98 | 4.94 | 0.448 | 0.123 | 0.0987 | 0.109 | 0.0984 | 0.131 |
| 1 | 11.7 | 12 | 11.9 | 7.06 | 3.16 | 0.691 | 0.177 | 0.0869 | 0.109 | 0.11 | 0.102 |
| 0 | 6.06 | 6.2 | 6.47 | 7.05 | 8.11 | 10.5 | 14.9 | 0.329 | 0.123 | 0.102 | 0.0966 |
| -1 | 4.52 | 4.55 | 4.61 | 4.72 | 4.83 | 4.98 | 5.76 | 6.92 | 8.82 | 0.105 | 0.104 |
| -2 | 3.65 | 3.66 | 3.68 | 3.72 | 3.8 | 3.91 | 4.06 | 4.3 | 5.33 | 7.22 | 0.0886 |
| -3 | 2.85 | 2.86 | 2.86 | 2.88 | 2.9 | 2.96 | 3.07 | 3.29 | 3.61 | 4.9 | 4.43 |
| -4 | 2.34 | 2.34 | 2.34 | 2.35 | 2.36 | 2.38 | 2.43 | 2.54 | 2.81 | 3.34 | 4.81 |


## Panel E, map 3 of 3 (fig_mc_gain_bias_maps): Memory capacity, median over seeds, sfa3_stdc2. Rows: self_coupling; columns: gain.

| | 0.05 | 0.0792 | 0.126 | 0.199 | 0.315 | 0.5 | 0.792 | 1.26 | 1.99 | 3.15 | 5 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 6 | 6.81 | 6.45 | 6.83 | 7.08 | 6.53 | 3.76 | 0.112 | 0.0887 | 0.117 | 0.0953 | 0.093 |
| 5 | 7.7 | 8.82 | 8.49 | 8.91 | 7.63 | 2.17 | 0.14 | 0.112 | 0.113 | 0.106 | 0.115 |
| 4 | 9.85 | 10.9 | 11.2 | 9.62 | 5.34 | 1.93 | 0.276 | 0.107 | 0.119 | 0.11 | 0.105 |
| 3 | 11.7 | 11.8 | 10.1 | 7.35 | 4.63 | 1.44 | 0.285 | 0.137 | 0.12 | 0.102 | 0.105 |
| 2 | 12.2 | 12 | 9.27 | 6.58 | 4.16 | 1.45 | 0.303 | 0.133 | 0.123 | 0.129 | 0.137 |
| 1 | 11.9 | 11.5 | 12.7 | 9.44 | 5.21 | 1.93 | 0.363 | 0.14 | 0.115 | 0.106 | 0.0941 |
| 0 | 6.42 | 6.55 | 6.78 | 7.1 | 7.88 | 9.78 | 14.4 | 0.892 | 0.139 | 0.0958 | 0.107 |
| -1 | 4.59 | 4.61 | 4.67 | 4.78 | 5.01 | 5.39 | 5.82 | 7.33 | 10.9 | 0.117 | 0.131 |
| -2 | 3.36 | 3.36 | 3.38 | 3.41 | 3.46 | 3.54 | 3.77 | 4.5 | 5.8 | 7.76 | 0.101 |
| -3 | 2.4 | 2.4 | 2.4 | 2.42 | 2.44 | 2.49 | 2.59 | 2.78 | 3.68 | 5.38 | 1.11 |
| -4 | 1.82 | 1.82 | 1.82 | 1.83 | 1.85 | 1.88 | 1.95 | 2.04 | 2.22 | 3.66 | 5.83 |


## Panel F, map 1 of 3 (fig_mc_gain_bias_maps): lambda_1 with the task input on (s^-1), median over seeds, no_adaptation. Rows: self_coupling; columns: gain.

| | 0.05 | 0.0792 | 0.126 | 0.199 | 0.315 | 0.5 | 0.792 | 1.26 | 1.99 | 3.15 | 5 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 6 | -10 | -10 | -10 | -10 | -10 | -10 | -10 | -10 | -10 | -10 | -10 |
| 5 | -10 | -10 | -10 | -10 | -10 | -10 | -10 | -10 | -10 | -10 | -10 |
| 4 | -10 | -10 | -10 | -10 | -10 | -10 | -10 | -10 | -10 | -10 | -10 |
| 3 | -10 | -10 | -10 | -10 | -10 | -10 | -10 | -10 | -10 | -10 | -10 |
| 2 | -10 | -10 | -10 | -10 | -10 | -10 | -10 | -10 | -10 | -10 | -10 |
| 1 | -10 | -10 | -10 | -10 | -10 | -10 | -10 | -10 | -10 | 0.956 | 5.14 |
| 0 | -7.62 | -6.29 | -4.35 | -2.36 | -0.305 | 0.715 | 2.41 | 4.26 | 6.23 | 7.64 | 8.98 |
| -1 | -23.9 | -23.4 | -22.4 | -20.8 | -13.3 | -10 | -10 | -9.07 | -0.0106 | 4.72 | 8.68 |
| -2 | -32.9 | -32.4 | -31.7 | -30.5 | -28.4 | -21.1 | -10 | -10 | -10 | -3.86 | 6.03 |
| -3 | -39.9 | -39.5 | -38.9 | -37.9 | -36.2 | -33.1 | -18.2 | -10 | -10 | -10 | 0.051 |
| -4 | -45.9 | -45.5 | -45 | -44.1 | -42.6 | -40 | -31.4 | -10 | -10 | -10 | -10 |


## Panel F, map 2 of 3 (fig_mc_gain_bias_maps): lambda_1 with the task input on (s^-1), median over seeds, sfa1_std1. Rows: self_coupling; columns: gain.

| | 0.05 | 0.0792 | 0.126 | 0.199 | 0.315 | 0.5 | 0.792 | 1.26 | 1.99 | 3.15 | 5 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 6 | -1.92 | -1.92 | -1.92 | -1.65 | -0.375 | -0.289 | -0.308 | -0.254 | -0.295 | -0.297 | -0.0969 |
| 5 | -1.56 | -1.59 | -1.61 | -1.16 | -0.409 | -0.29 | -0.27 | -0.037 | -0.275 | -0.126 | 2.03 |
| 4 | -1.08 | -0.86 | -0.683 | -0.344 | -0.0205 | 0.000228 | -0.0079 | -0.0105 | 0.0785 | 2.34 | 3.99 |
| 3 | -0.652 | -0.191 | -0.188 | 0.0145 | 0.0639 | 0.0647 | 0.254 | 1.39 | 2.34 | 3.74 | 4.51 |
| 2 | -0.0175 | -0.0207 | -0.00884 | -0.0461 | 0.45 | 1.18 | 2.21 | 2.93 | 3.71 | 4.7 | 6.23 |
| 1 | -0.00338 | -0.00219 | -0.0118 | 0.0691 | 0.642 | 1.36 | 2.09 | 2.94 | 4.16 | 5.18 | 7.2 |
| 0 | -0.56 | -0.554 | -0.545 | -0.507 | -0.375 | -0.334 | -0.121 | 0.922 | 2.76 | 4.46 | 6.74 |
| -1 | -0.374 | -0.373 | -0.373 | -0.372 | -0.368 | -0.35 | -0.34 | -0.334 | -0.325 | 2.47 | 5.55 |
| -2 | -0.344 | -0.344 | -0.345 | -0.345 | -0.345 | -0.344 | -0.338 | -0.335 | -0.322 | -0.327 | 3.36 |
| -3 | -0.322 | -0.322 | -0.322 | -0.321 | -0.321 | -0.32 | -0.321 | -0.322 | -0.318 | -0.318 | -0.0808 |
| -4 | -0.316 | -0.316 | -0.316 | -0.316 | -0.316 | -0.315 | -0.314 | -0.312 | -0.314 | -0.316 | -0.31 |


## Panel F, map 3 of 3 (fig_mc_gain_bias_maps): lambda_1 with the task input on (s^-1), median over seeds, sfa3_stdc2. Rows: self_coupling; columns: gain.

| | 0.05 | 0.0792 | 0.126 | 0.199 | 0.315 | 0.5 | 0.792 | 1.26 | 1.99 | 3.15 | 5 |
|---|---|---|---|---|---|---|---|---|---|---|---|
| 6 | -0.0638 | -0.0932 | -0.0192 | 0.0214 | 0.128 | 0.164 | 0.234 | 0.351 | 1.4 | 2.19 | 3.01 |
| 5 | 0.116 | 0.0986 | 0.129 | 0.173 | 0.131 | 0.151 | 0.91 | 1.59 | 2.75 | 3.28 | 3.62 |
| 4 | 0.17 | 0.185 | 0.0781 | 0.143 | 0.249 | 0.58 | 1.45 | 2.11 | 2.4 | 3.43 | 4.36 |
| 3 | 0.215 | 0.118 | 0.149 | 0.224 | 0.433 | 0.927 | 1.67 | 2.86 | 3.3 | 3.73 | 4.53 |
| 2 | 0.0574 | 0.0872 | 0.144 | 0.133 | 0.333 | 1.03 | 1.53 | 2.45 | 3.85 | 4.16 | 4.61 |
| 1 | -5.06e-05 | 0.000874 | 0.00739 | 0.0339 | 0.207 | 0.625 | 0.967 | 1.61 | 2.87 | 3.76 | 5.3 |
| 0 | -0.1 | -0.1 | -0.1 | -0.1 | -0.1 | -0.0996 | -0.102 | 0.535 | 1.75 | 3.12 | 4.84 |
| -1 | -0.0985 | -0.0985 | -0.0985 | -0.0986 | -0.0988 | -0.0989 | -0.0994 | -0.101 | -0.11 | 1.92 | 4.25 |
| -2 | -0.098 | -0.098 | -0.098 | -0.098 | -0.098 | -0.0981 | -0.0983 | -0.0978 | -0.0984 | -0.101 | 2.75 |
| -3 | -0.0997 | -0.0997 | -0.0997 | -0.0997 | -0.0997 | -0.0997 | -0.0997 | -0.0995 | -0.0987 | -0.0986 | 0.345 |
| -4 | -0.101 | -0.101 | -0.101 | -0.101 | -0.101 | -0.101 | -0.101 | -0.101 | -0.1 | -0.0997 | -0.1 |


