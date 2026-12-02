# Supplementary Figure S4: sensitivity to each connectivity parameter

Supplementary Figure S4, sensitivity to each connectivity parameter (drawn by fig_supp4_grouped; run `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir`; conditions no_adaptation, sfa1_std1, sfa3_stdc2). (A) The leading Lyapunov exponent lambda_1 against each swept parameter, one parameter varied at a time: median over repetitions (line) and interquartile range (band), conditions overlaid; dashed: lambda_1 = 0; the short mark on the x axis: the preset's value. Top row: E:I neuron ratio, network size, all weights (the overall gain); bottom row: the mean of each block of the connectivity, read presynaptic to postsynaptic, as percent departure from the preset. The y window is fixed, so a curve that leaves it is clipped. (B) The mean firing rate for the same seven sweeps. The gain panel of each block is drawn by this function from the saved sweep, by the rule of fig_sensitivity_medians (which omits it), in the style of the panels beside it. Canvas 864 x 935 px (canvas_w of manuscript_style), type in points by role.

Data read:

- `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir`

## Panel A, E:I neuron ratio (fig_sensitivity_medians): Median over repetitions of LLE at each level, per condition (x in the sweep's own units). Read back from the axes drawn; x: E:I neuron ratio; y: \lambda_1 (s^{-1}).

| series | n | x | y |
|---|---|---|---|
| No adaptation | 11 | 0.2, 0.26, 0.32, 0.38, 0.44, 0.5, 0.56, 0.62, 0.68, 0.74, 0.8 | 1.558, 2.983, 3.347, 3.605, 4.077, 3.485, -1.601, -9.856, -9.999, -9.999, -9.999 |
| Single-timescale
adaptation | 11 | 0.2, 0.26, 0.32, 0.38, 0.44, 0.5, 0.56, 0.62, 0.68, 0.74, 0.8 | -0.3758, -0.2971, 0.2572, 0.7762, 0.6635, 0.01608, -0.47, -0.5932, -1.646, -2.095, -2.159 |
| Multiple-timescale
adaptation | 11 | 0.2, 0.26, 0.32, 0.38, 0.44, 0.5, 0.56, 0.62, 0.68, 0.74, 0.8 | -0.1085, 0.1163, 0.6302, 0.7546, 0.5045, -0.02752, -0.1239, -0.1159, -0.1102, -0.105, -0.1054 |
| line 4 | 2 | 0.5, 0.5 | -1.75, -1.575 |


## Panel A, network size (fig_sensitivity_medians): Median over repetitions of LLE at each level, per condition (x in the sweep's own units). Read back from the axes drawn; x: Network size; y: .

| series | n | x | y |
|---|---|---|---|
| No adaptation | 11 | 100, 190, 280, 370, 460, 550, 640, 730, 820, 910, 1000 | -4.623, -0.3222, 2.292, 3.069, 3.352, 2.969, 3.497, 3.039, 3.706, 3.39, 3.516 |
| Single-timescale adaptation | 11 | 100, 190, 280, 370, 460, 550, 640, 730, 820, 910, 1000 | -0.5726, -0.4391, -0.1457, -0.1473, -0.0227, -0.007458, 0.2948, 0.326, 0.3394, 0.3019, 0.3241 |
| Multiple-timescale adaptation | 11 | 100, 190, 280, 370, 460, 550, 640, 730, 820, 910, 1000 | -0.1163, -0.124, -0.1297, -0.08226, -0.1146, -0.1271, 0.1926, 0.09156, 0.08317, 0.07215, 0.1948 |
| line 4 | 2 | 500, 500 | -1.75, -1.575 |


## Panel A, all weights (overall gain) (drawn by fig_supp4_grouped): Median over repetitions of LLE at each level, per condition (x in the sweep's own units). Read back from the axes drawn; x: All weights; y: .

| series | n | x | y |
|---|---|---|---|
| No adaptation | 11 | 0.25, 0.4, 0.55, 0.7, 0.85, 1, 1.15, 1.3, 1.45, 1.6, 1.75 | -1.971, -0.3235, 0.4004, 2.343, 2.584, 3.485, 3.468, 3.524, 3.967, 4.737, 5.035 |
| Single-timescale adaptation | 11 | 0.25, 0.4, 0.55, 0.7, 0.85, 1, 1.15, 1.3, 1.45, 1.6, 1.75 | -0.4879, -0.4677, -0.4384, -0.4421, -0.3623, 0.01608, 0.4726, 0.8008, 1.071, 1.609, 1.984 |
| Multiple-timescale adaptation | 11 | 0.25, 0.4, 0.55, 0.7, 0.85, 1, 1.15, 1.3, 1.45, 1.6, 1.75 | -0.1234, -0.1221, -0.1251, -0.1285, -0.1428, -0.02752, 0.196, 0.6174, 0.68, 0.9489, 1.413 |
| line 4 | 2 | 1, 1 | -1.75, -1.575 |


## Panel A, E to E (fig_sensitivity_medians): Median over repetitions of LLE at each level, per condition (x in the sweep's own units). Read back from the axes drawn; x: E\rightarrowE; y: \lambda_1 (s^{-1}).

| series | n | x | y |
|---|---|---|---|
| No adaptation | 11 | 1.75, 2.8, 3.85, 4.9, 5.95, 7, 8.05, 9.1, 10.15, 11.2, 12.25 | 0.9937, 1.116, 1.856, 2.158, 3.263, 3.485, -1.209, -3.359, -4.059, -4.702, -4.437 |
| Single-timescale adaptation | 11 | 1.75, 2.8, 3.85, 4.9, 5.95, 7, 8.05, 9.1, 10.15, 11.2, 12.25 | -0.3699, -0.3893, -0.401, -0.2475, 0.436, 0.01608, -0.4317, -0.4093, -0.4247, -0.3705, -0.4173 |
| Multiple-timescale adaptation | 11 | 1.75, 2.8, 3.85, 4.9, 5.95, 7, 8.05, 9.1, 10.15, 11.2, 12.25 | -0.1145, -0.117, -0.1023, 0.2097, 0.6621, -0.02752, -0.1204, -0.1183, -0.1172, -0.1156, -0.1153 |
| line 4 | 2 | 7, 7 | -1.75, -1.575 |


## Panel A, I to E (fig_sensitivity_medians): Median over repetitions of LLE at each level, per condition (x in the sweep's own units). Read back from the axes drawn; x: I\rightarrowE; y: .

| series | n | x | y |
|---|---|---|---|
| No adaptation | 11 | -12.25, -11.2, -10.15, -9.1, -8.05, -7, -5.95, -4.9, -3.85, -2.8, -1.75 | 0.6976, 1.14, 2.077, 2.627, 3.32, 3.485, -2.775, -3.615, -3.873, -4.903, -4.438 |
| Single-timescale adaptation | 11 | -12.25, -11.2, -10.15, -9.1, -8.05, -7, -5.95, -4.9, -3.85, -2.8, -1.75 | -0.3589, -0.3694, -0.3807, -0.3204, 0.5238, 0.01608, -0.4197, -0.4268, -0.4303, -0.3739, -0.4171 |
| Multiple-timescale adaptation | 11 | -12.25, -11.2, -10.15, -9.1, -8.05, -7, -5.95, -4.9, -3.85, -2.8, -1.75 | -0.1168, -0.116, -0.1113, 0.4512, 1.007, -0.02752, -0.1204, -0.1184, -0.1172, -0.1148, -0.1143 |
| line 4 | 2 | -7, -7 | -1.75, -1.575 |


## Panel A, E to I (fig_sensitivity_medians): Median over repetitions of LLE at each level, per condition (x in the sweep's own units). Read back from the axes drawn; x: E\rightarrowI; y: .

| series | n | x | y |
|---|---|---|---|
| No adaptation | 11 | 1.75, 2.8, 3.85, 4.9, 5.95, 7, 8.05, 9.1, 10.15, 11.2, 12.25 | 0.7224, 0.3827, -1.147, -1.487, -0.4121, 3.485, 3.979, 3.594, 2.818, 3.215, 2.778 |
| Single-timescale adaptation | 11 | 1.75, 2.8, 3.85, 4.9, 5.95, 7, 8.05, 9.1, 10.15, 11.2, 12.25 | -0.3796, -0.3904, -0.4109, -0.415, -0.4159, 0.01608, 0.7198, 0.8191, 0.3823, 0.6413, 0.3093 |
| Multiple-timescale adaptation | 11 | 1.75, 2.8, 3.85, 4.9, 5.95, 7, 8.05, 9.1, 10.15, 11.2, 12.25 | -0.1068, -0.07873, -0.03997, 0.04587, -0.116, -0.02752, 0.5216, 0.9741, 1.148, 1.037, 0.8281 |
| line 4 | 2 | 7, 7 | -1.75, -1.575 |


## Panel A, I to I (fig_sensitivity_medians): Median over repetitions of LLE at each level, per condition (x in the sweep's own units). Read back from the axes drawn; x: I\rightarrowI; y: .

| series | n | x | y |
|---|---|---|---|
| No adaptation | 11 | -12.25, -11.2, -10.15, -9.1, -8.05, -7, -5.95, -4.9, -3.85, -2.8, -1.75 | -0.3513, -0.9761, -0.7052, -0.4054, -0.2396, 3.485, 3.513, 1.586, -1.005, -3.025, -4 |
| Single-timescale adaptation | 11 | -12.25, -11.2, -10.15, -9.1, -8.05, -7, -5.95, -4.9, -3.85, -2.8, -1.75 | -0.188, -0.2525, -0.3773, -0.4267, -0.4308, 0.01608, 0.3593, -0.3766, -0.3658, -0.3602, -0.3598 |
| Multiple-timescale adaptation | 11 | -12.25, -11.2, -10.15, -9.1, -8.05, -7, -5.95, -4.9, -3.85, -2.8, -1.75 | 0.5483, 0.2279, 0.02459, -0.07174, -0.1131, -0.02752, 0.377, -0.1023, -0.1128, -0.1136, -0.1162 |
| line 4 | 2 | -7, -7 | -1.75, -1.575 |


## Panel B, E:I neuron ratio (fig_sensitivity_medians): Median over repetitions of mean_rate at each level, per condition (x in the sweep's own units). Read back from the axes drawn; x: E:I neuron ratio; y: Mean pop. firing rate (normalized).

| series | n | x | y |
|---|---|---|---|
| No adaptation | 11 | 0.2, 0.26, 0.32, 0.38, 0.44, 0.5, 0.56, 0.62, 0.68, 0.74, 0.8 | 0.02251, 0.05006, 0.07562, 0.1002, 0.2267, 0.3957, 0.8463, 0.9854, 0.9931, 0.993, 0.993 |
| Single-timescale adaptation | 11 | 0.2, 0.26, 0.32, 0.38, 0.44, 0.5, 0.56, 0.62, 0.68, 0.74, 0.8 | 0.02259, 0.02971, 0.03903, 0.0544, 0.1093, 0.2391, 0.5977, 0.9, 0.9839, 0.993, 0.993 |
| Multiple-timescale adaptation | 11 | 0.2, 0.26, 0.32, 0.38, 0.44, 0.5, 0.56, 0.62, 0.68, 0.74, 0.8 | 0.02388, 0.0324, 0.0432, 0.06215, 0.1245, 0.2463, 0.5066, 0.7736, 0.927, 0.9833, 0.9925 |
| line 4 | 2 | 0.5, 0.5 | 0, 0.05 |


## Panel B, network size (fig_sensitivity_medians): Median over repetitions of mean_rate at each level, per condition (x in the sweep's own units). Read back from the axes drawn; x: Network size; y: .

| series | n | x | y |
|---|---|---|---|
| No adaptation | 11 | 100, 190, 280, 370, 460, 550, 640, 730, 820, 910, 1000 | 0.6689, 0.665, 0.4202, 0.413, 0.4079, 0.4041, 0.4639, 0.5295, 0.4389, 0.5227, 0.4505 |
| Single-timescale adaptation | 11 | 100, 190, 280, 370, 460, 550, 640, 730, 820, 910, 1000 | 0.2294, 0.3364, 0.2484, 0.2567, 0.2151, 0.2761, 0.2359, 0.2709, 0.2404, 0.2637, 0.2464 |
| Multiple-timescale adaptation | 11 | 100, 190, 280, 370, 460, 550, 640, 730, 820, 910, 1000 | 0.2207, 0.2826, 0.2835, 0.2544, 0.2419, 0.2726, 0.2492, 0.2579, 0.2691, 0.2637, 0.2583 |
| line 4 | 2 | 500, 500 | 0, 0.05 |


## Panel B, all weights (overall gain) (drawn by fig_supp4_grouped): Median over repetitions of mean_rate at each level, per condition (x in the sweep's own units). Read back from the axes drawn; x: All weights; y: .

| series | n | x | y |
|---|---|---|---|
| No adaptation | 11 | 0.25, 0.4, 0.55, 0.7, 0.85, 1, 1.15, 1.3, 1.45, 1.6, 1.75 | 0.3446, 0.4875, 0.5453, 0.3924, 0.4793, 0.3957, 0.5234, 0.5036, 0.5089, 0.5444, 0.5141 |
| Single-timescale adaptation | 11 | 0.25, 0.4, 0.55, 0.7, 0.85, 1, 1.15, 1.3, 1.45, 1.6, 1.75 | 0.1999, 0.2067, 0.2192, 0.2048, 0.2388, 0.2391, 0.2905, 0.2859, 0.2816, 0.3048, 0.3115 |
| Multiple-timescale adaptation | 11 | 0.25, 0.4, 0.55, 0.7, 0.85, 1, 1.15, 1.3, 1.45, 1.6, 1.75 | 0.2172, 0.2312, 0.2407, 0.2254, 0.2378, 0.2463, 0.2574, 0.266, 0.2842, 0.2843, 0.3258 |
| line 4 | 2 | 1, 1 | 0, 0.05 |


## Panel B, E to E (fig_sensitivity_medians): Median over repetitions of mean_rate at each level, per condition (x in the sweep's own units). Read back from the axes drawn; x: E\rightarrowE; y: .

| series | n | x | y |
|---|---|---|---|
| No adaptation | 11 | 1.75, 2.8, 3.85, 4.9, 5.95, 7, 8.05, 9.1, 10.15, 11.2, 12.25 | 0.02104, 0.02314, 0.0271, 0.03884, 0.0817, 0.3957, 0.8643, 0.8947, 0.903, 0.9078, 0.9044 |
| Single-timescale adaptation | 11 | 1.75, 2.8, 3.85, 4.9, 5.95, 7, 8.05, 9.1, 10.15, 11.2, 12.25 | 0.02341, 0.02483, 0.02809, 0.03556, 0.05967, 0.2391, 0.5853, 0.7087, 0.7541, 0.7638, 0.7735 |
| Multiple-timescale adaptation | 11 | 1.75, 2.8, 3.85, 4.9, 5.95, 7, 8.05, 9.1, 10.15, 11.2, 12.25 | 0.02541, 0.02702, 0.03075, 0.03984, 0.07469, 0.2463, 0.4307, 0.5531, 0.622, 0.659, 0.6888 |
| line 4 | 2 | 7, 7 | 0, 0.05 |


## Panel B, I to E (fig_sensitivity_medians): Median over repetitions of mean_rate at each level, per condition (x in the sweep's own units). Read back from the axes drawn; x: I\rightarrowE; y: .

| series | n | x | y |
|---|---|---|---|
| No adaptation | 11 | -12.25, -11.2, -10.15, -9.1, -8.05, -7, -5.95, -4.9, -3.85, -2.8, -1.75 | 0.01635, 0.01834, 0.0254, 0.04181, 0.09657, 0.3957, 0.8691, 0.8991, 0.9048, 0.91, 0.9044 |
| Single-timescale adaptation | 11 | -12.25, -11.2, -10.15, -9.1, -8.05, -7, -5.95, -4.9, -3.85, -2.8, -1.75 | 0.0157, 0.01662, 0.01868, 0.02557, 0.05372, 0.2391, 0.5797, 0.7056, 0.7594, 0.7699, 0.7765 |
| Multiple-timescale adaptation | 11 | -12.25, -11.2, -10.15, -9.1, -8.05, -7, -5.95, -4.9, -3.85, -2.8, -1.75 | 0.01676, 0.01797, 0.02091, 0.02912, 0.06912, 0.2463, 0.4298, 0.5481, 0.6122, 0.6612, 0.6937 |
| line 4 | 2 | -7, -7 | 0, 0.05 |


## Panel B, E to I (fig_sensitivity_medians): Median over repetitions of mean_rate at each level, per condition (x in the sweep's own units). Read back from the axes drawn; x: E\rightarrowI; y: .

| series | n | x | y |
|---|---|---|---|
| No adaptation | 11 | 1.75, 2.8, 3.85, 4.9, 5.95, 7, 8.05, 9.1, 10.15, 11.2, 12.25 | 0.6394, 0.7033, 0.7607, 0.8048, 0.7902, 0.3957, 0.1389, 0.07225, 0.04787, 0.04686, 0.03625 |
| Single-timescale adaptation | 11 | 1.75, 2.8, 3.85, 4.9, 5.95, 7, 8.05, 9.1, 10.15, 11.2, 12.25 | 0.543, 0.5606, 0.5712, 0.5359, 0.45, 0.2391, 0.1033, 0.05803, 0.04146, 0.04025, 0.03407 |
| Multiple-timescale adaptation | 11 | 1.75, 2.8, 3.85, 4.9, 5.95, 7, 8.05, 9.1, 10.15, 11.2, 12.25 | 0.4642, 0.4406, 0.4221, 0.3557, 0.3291, 0.2463, 0.1465, 0.08221, 0.05331, 0.04477, 0.03882 |
| line 4 | 2 | 7, 7 | 0, 0.05 |


## Panel B, I to I (fig_sensitivity_medians): Median over repetitions of mean_rate at each level, per condition (x in the sweep's own units). Read back from the axes drawn; x: I\rightarrowI; y: .

| series | n | x | y |
|---|---|---|---|
| No adaptation | 11 | -12.25, -11.2, -10.15, -9.1, -8.05, -7, -5.95, -4.9, -3.85, -2.8, -1.75 | 0.7684, 0.7829, 0.7968, 0.8095, 0.7838, 0.3957, 0.1297, 0.03129, 0.02092, 0.02135, 0.02802 |
| Single-timescale adaptation | 11 | -12.25, -11.2, -10.15, -9.1, -8.05, -7, -5.95, -4.9, -3.85, -2.8, -1.75 | 0.5905, 0.5809, 0.5742, 0.5194, 0.4326, 0.2391, 0.07258, 0.02877, 0.0229, 0.02466, 0.03324 |
| Multiple-timescale adaptation | 11 | -12.25, -11.2, -10.15, -9.1, -8.05, -7, -5.95, -4.9, -3.85, -2.8, -1.75 | 0.4303, 0.4212, 0.4162, 0.371, 0.3336, 0.2463, 0.1141, 0.03301, 0.02532, 0.02693, 0.03681 |
| line 4 | 2 | -7, -7 | 0, 0.05 |


