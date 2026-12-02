# Main Figure 4: connectivity

Main Figure 4, connectivity (drawn by fig_main4_connectivity; run `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir`; conditions no_adaptation, sfa1_std1, sfa3_stdc2). (A) The leading Lyapunov exponent lambda_1 against each connectivity parameter, one varied at a time (1-D sweeps): median over repetitions (line) and interquartile range (band), conditions overlaid; dashed: zero growth; the short mark on the x axis: the preset's value. The y window is fixed, so a curve that leaves it is clipped. (B) Distribution of lambda_1 over the jointly varied configurations, one panel per condition (probability per bin; values beyond +-1.5 s^-1 are counted in the end bins), each bin stacked by the E:I weight ratio of its networks (color bar). (C) lambda_1 against mean population firing rate over the same configurations, one point per network colored by its E:I weight ratio; black: the median of lambda_1 in each bin of rate (bins of 0.1 holding at least three networks); dashed: zero growth. Canvas 864 x 950 px (canvas_w of manuscript_style), type in points by role.

Data read:

- `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir`
- `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir\param_space_nLevs_4_nov_22_26_07_01`
- `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir`

## Panel A, E:I neuron ratio (fig_sensitivity_medians): Median over repetitions of lambda_1 at each level, per condition. Read back from the axes drawn; x: E:I neuron ratio; y: \lambda_1 (s^{-1}).

| series | n | x | y |
|---|---|---|---|
| No adaptation | 11 | 0.2, 0.26, 0.32, 0.38, 0.44, 0.5, 0.56, 0.62, 0.68, 0.74, 0.8 | 1.558, 2.983, 3.347, 3.605, 4.077, 3.485, -1.601, -9.856, -9.999, -9.999, -9.999 |
| Single-timescale adaptation | 11 | 0.2, 0.26, 0.32, 0.38, 0.44, 0.5, 0.56, 0.62, 0.68, 0.74, 0.8 | -0.3758, -0.2971, 0.2572, 0.7762, 0.6635, 0.01608, -0.47, -0.5932, -1.646, -2.095, -2.159 |
| Multiple-timescale adaptation | 11 | 0.2, 0.26, 0.32, 0.38, 0.44, 0.5, 0.56, 0.62, 0.68, 0.74, 0.8 | -0.1085, 0.1163, 0.6302, 0.7546, 0.5045, -0.02752, -0.1239, -0.1159, -0.1102, -0.105, -0.1054 |
| line 4 | 2 | 0.5, 0.5 | -1.75, -1.575 |


## Panel A, network size (fig_sensitivity_medians): Median over repetitions of lambda_1 at each level, per condition. Read back from the axes drawn; x: Network size; y: .

| series | n | x | y |
|---|---|---|---|
| No adaptation | 11 | 100, 190, 280, 370, 460, 550, 640, 730, 820, 910, 1000 | -4.623, -0.3222, 2.292, 3.069, 3.352, 2.969, 3.497, 3.039, 3.706, 3.39, 3.516 |
| Single-timescale adaptation | 11 | 100, 190, 280, 370, 460, 550, 640, 730, 820, 910, 1000 | -0.5726, -0.4391, -0.1457, -0.1473, -0.0227, -0.007458, 0.2948, 0.326, 0.3394, 0.3019, 0.3241 |
| Multiple-timescale adaptation | 11 | 100, 190, 280, 370, 460, 550, 640, 730, 820, 910, 1000 | -0.1163, -0.124, -0.1297, -0.08226, -0.1146, -0.1271, 0.1926, 0.09156, 0.08317, 0.07215, 0.1948 |
| line 4 | 2 | 500, 500 | -1.75, -1.575 |


## Panel A, E to E (fig_sensitivity_medians): Median over repetitions of lambda_1 at each level, per condition. Read back from the axes drawn; x: E\rightarrowE; y: .

| series | n | x | y |
|---|---|---|---|
| No adaptation | 11 | 1.75, 2.8, 3.85, 4.9, 5.95, 7, 8.05, 9.1, 10.15, 11.2, 12.25 | 0.9937, 1.116, 1.856, 2.158, 3.263, 3.485, -1.209, -3.359, -4.059, -4.702, -4.437 |
| Single-timescale adaptation | 11 | 1.75, 2.8, 3.85, 4.9, 5.95, 7, 8.05, 9.1, 10.15, 11.2, 12.25 | -0.3699, -0.3893, -0.401, -0.2475, 0.436, 0.01608, -0.4317, -0.4093, -0.4247, -0.3705, -0.4173 |
| Multiple-timescale adaptation | 11 | 1.75, 2.8, 3.85, 4.9, 5.95, 7, 8.05, 9.1, 10.15, 11.2, 12.25 | -0.1145, -0.117, -0.1023, 0.2097, 0.6621, -0.02752, -0.1204, -0.1183, -0.1172, -0.1156, -0.1153 |
| line 4 | 2 | 7, 7 | -1.75, -1.575 |


## Panel A, I to E (fig_sensitivity_medians): Median over repetitions of lambda_1 at each level, per condition. Read back from the axes drawn; x: I\rightarrowE; y: \lambda_1 (s^{-1}).

| series | n | x | y |
|---|---|---|---|
| No adaptation | 11 | -12.25, -11.2, -10.15, -9.1, -8.05, -7, -5.95, -4.9, -3.85, -2.8, -1.75 | 0.6976, 1.14, 2.077, 2.627, 3.32, 3.485, -2.775, -3.615, -3.873, -4.903, -4.438 |
| Single-timescale adaptation | 11 | -12.25, -11.2, -10.15, -9.1, -8.05, -7, -5.95, -4.9, -3.85, -2.8, -1.75 | -0.3589, -0.3694, -0.3807, -0.3204, 0.5238, 0.01608, -0.4197, -0.4268, -0.4303, -0.3739, -0.4171 |
| Multiple-timescale adaptation | 11 | -12.25, -11.2, -10.15, -9.1, -8.05, -7, -5.95, -4.9, -3.85, -2.8, -1.75 | -0.1168, -0.116, -0.1113, 0.4512, 1.007, -0.02752, -0.1204, -0.1184, -0.1172, -0.1148, -0.1143 |
| line 4 | 2 | -7, -7 | -1.75, -1.575 |


## Panel A, E to I (fig_sensitivity_medians): Median over repetitions of lambda_1 at each level, per condition. Read back from the axes drawn; x: E\rightarrowI; y: .

| series | n | x | y |
|---|---|---|---|
| No adaptation | 11 | 1.75, 2.8, 3.85, 4.9, 5.95, 7, 8.05, 9.1, 10.15, 11.2, 12.25 | 0.7224, 0.3827, -1.147, -1.487, -0.4121, 3.485, 3.979, 3.594, 2.818, 3.215, 2.778 |
| Single-timescale adaptation | 11 | 1.75, 2.8, 3.85, 4.9, 5.95, 7, 8.05, 9.1, 10.15, 11.2, 12.25 | -0.3796, -0.3904, -0.4109, -0.415, -0.4159, 0.01608, 0.7198, 0.8191, 0.3823, 0.6413, 0.3093 |
| Multiple-timescale adaptation | 11 | 1.75, 2.8, 3.85, 4.9, 5.95, 7, 8.05, 9.1, 10.15, 11.2, 12.25 | -0.1068, -0.07873, -0.03997, 0.04587, -0.116, -0.02752, 0.5216, 0.9741, 1.148, 1.037, 0.8281 |
| line 4 | 2 | 7, 7 | -1.75, -1.575 |


## Panel A, I to I (fig_sensitivity_medians): Median over repetitions of lambda_1 at each level, per condition. Read back from the axes drawn; x: I\rightarrowI; y: .

| series | n | x | y |
|---|---|---|---|
| No adaptation | 11 | -12.25, -11.2, -10.15, -9.1, -8.05, -7, -5.95, -4.9, -3.85, -2.8, -1.75 | -0.3513, -0.9761, -0.7052, -0.4054, -0.2396, 3.485, 3.513, 1.586, -1.005, -3.025, -4 |
| Single-timescale adaptation | 11 | -12.25, -11.2, -10.15, -9.1, -8.05, -7, -5.95, -4.9, -3.85, -2.8, -1.75 | -0.188, -0.2525, -0.3773, -0.4267, -0.4308, 0.01608, 0.3593, -0.3766, -0.3658, -0.3602, -0.3598 |
| Multiple-timescale adaptation | 11 | -12.25, -11.2, -10.15, -9.1, -8.05, -7, -5.95, -4.9, -3.85, -2.8, -1.75 | 0.5483, 0.2279, 0.02459, -0.07174, -0.1131, -0.02752, 0.377, -0.1023, -0.1128, -0.1136, -0.1162 |
| line 4 | 2 | -7, -7 | -1.75, -1.575 |


## Panel B, no_adaptation (fig_EI_weights_param_space): lambda_1 over the 192 configurations of `no_adaptation` (s^-1): median -4.73, quartiles -8.51 to -0.562, range -10 to 7.2; share below zero 0.792; share in the end bins (beyond +-1.5): 0.719 below, 0.13 above.


## Panel B, sfa1_std1 (fig_EI_weights_param_space): lambda_1 over the 192 configurations of `sfa1_std1` (s^-1): median -0.365, quartiles -0.578 to -0.334, range -2.51 to 5.39; share below zero 0.896; share in the end bins (beyond +-1.5): 0.135 below, 0.0625 above.


## Panel B, sfa3_stdc2 (fig_EI_weights_param_space): lambda_1 over the 192 configurations of `sfa3_stdc2` (s^-1): median -0.102, quartiles -0.106 to -0.0968, range -0.12 to 5.09; share below zero 0.875; share in the end bins (beyond +-1.5): 0 below, 0.0677 above.


## Panel C, no_adaptation (fig_lle_vs_rate): lambda_1 against mean firing rate, one point per network of the joint sample, and the median per rate bin. Read back from the axes drawn; x: ; y: \lambda_1 (s^{-1}).

| series | n | x | y |
|---|---|---|---|
| scatter 1 | 103 | 0.009551 to 0.9379 | median -1.382, range -5.475 to 5.467 |
| zero_growth_line | 2 | -1, 2 | 0, 0 |
| Median per rate bin | 10 | 0.02456, 0.1492, 0.2601, 0.3488, 0.4328, 0.5878, 0.6875, 0.7591, 0.8677, 0.9965 | -2.82, 2.372, -0.3552, -5.475, -4.191, 2.61, -4.635, -0.8125, -3.708, -9.999 |


## Panel C, sfa1_std1 (fig_lle_vs_rate): lambda_1 against mean firing rate, one point per network of the joint sample, and the median per rate bin. Read back from the axes drawn; x: Mean pop. firing rate (normalized); y: .

| series | n | x | y |
|---|---|---|---|
| scatter 1 | 192 | 0.006362 to 0.9966 | median -0.3647, range -2.512 to 5.389 |
| zero_growth_line | 2 | -1, 2 | 0, 0 |
| Median per rate bin | 10 | 0.02968, 0.1418, 0.2167, 0.3496, 0.4513, 0.5523, 0.6347, 0.7558, 0.8356, 0.9965 | -0.3495, -0.3729, -0.3726, -0.6179, -0.339, -0.1076, -0.4094, -0.8673, -0.5129, -1.92 |


## Panel C, sfa3_stdc2 (fig_lle_vs_rate): lambda_1 against mean firing rate, one point per network of the joint sample, and the median per rate bin. Read back from the axes drawn; x: ; y: .

| series | n | x | y |
|---|---|---|---|
| scatter 1 | 192 | 0.006555 to 0.9966 | median -0.1016, range -0.12 to 5.089 |
| zero_growth_line | 2 | -1, 2 | 0, 0 |
| Median per rate bin | 10 | 0.03212, 0.1519, 0.268, 0.3446, 0.4308, 0.5278, 0.6667, 0.7487, 0.834, 0.9945 | -0.1023, -0.09978, -0.1078, -0.1068, 1.956, -0.1059, -0.1026, -0.1036, -0.1014, -0.09744 |


