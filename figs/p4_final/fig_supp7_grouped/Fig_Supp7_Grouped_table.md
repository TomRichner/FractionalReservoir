# Supplementary Figure S7: the reined-in mode with the adaptive variables free; other structures; the dwell time beyond zero

Supplementary Figure S7. (A) The structural mode once the adaptive variables respond: every eigenvalue of the full Jacobian near zero as a rate (s^-1), in the condition's color; rows the networks reference, EEx1p5, columns the conditions; one seed, network seed [7 8]. Open circles: the structural mode with the gains frozen (the frozen-gain eigenvalue whose eigenvector overlaps most with the structural mode's; the mode panel B follows); filled circles: the eigenvalue of the full Jacobian it continues into; both drawn over the cloud with black edges. An arrow at an edge of a panel, pointing out, open or filled: that mark lies beyond the edge (panel A's section says where). (B) The same test for other structures: the structures of the gallery S3, in its order and under its titles (Reference, E-to-E × 1.5, I-to-E down, I-to-I up, E-I loop, Local outlier, Real low-rank mode, Rotating low-rank mode); dotted lines where the kind of structure changes (the balanced reference network; outliers of the block means; a local outlier of the sparse matrix; low-rank structure added to the weights). Top: detachment of the intended mode, its real part over the bulk radius, on a linear axis with the bulk (-1 to 1) shaded; open diamonds: the linear network of the same weights, Re lambda_mode(W)/R_W. Middle: responsive share of the E (filled) and I (open) neurons. Bottom: the mode's rate with the slow variables frozen (open) and free (filled). Markers: median; bars: range (min-max) over 5 network realizations. Conditions in their colors. (C) How long the rightmost eigenvalue of the reference network stays beyond zero. An excursion is a run of consecutive sampled time points at which the rightmost eigenvalue has a positive real part; the curves give the fraction of excursions lasting longer than the time on the horizontal axis (log), the median over 10 seeds of each seed's Kaplan-Meier estimate, the band the 25th to 75th percentile across seeds. Dashed, thin: the rightmost eigenvalue with the gains frozen (slow variables held); solid, thick: the full Jacobian's rightmost network mode (slow variables free); colors the conditions as in (A). An excursion cut off by the start or the end of the 200.05 and 200.1 s window is counted as still going at its observed length, not as ended there; a curve that ends above zero ends in a triangle: the excursions still going there were cut off by the window, and nothing is known beyond. Sampling step 0.05 s (gains frozen) and 0.1 s (full Jacobian): no excursion shorter than one step is seen. Figure 9.00 by 11.66 in.

Data read:

- `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir\outlier_spectra\ospec_index.mat`
- `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir\outlier_structures\ostruct_index.mat`
- `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir\outlier_spectra\ospec_index.mat`

## Panel A (fig_outlier_slow_variables): Fig_Outlier_Slow_Variables

Rows: the networks (reference, EEx1p5). Columns: the conditions. A close-up near the origin of the spectrum of the FULL Jacobian (adaptation and depression variables free to respond), in 1/s, at the 12 calibration states of one run, network seed [7 8] (500 neurons), overlaid. DOTS: every eigenvalue of the full Jacobian in the window, in the condition's color (dots drawn, per panel in reading order: 5644, 21917, 46328, 5944, 23223, 47087). OPEN CIRCLES: the STRUCTURAL MODE with the gains frozen: at each state, the eigenvalue of the frozen-gain effective connectivity whose eigenvector overlaps most with the eigenvector of the structural mode, as a rate (lambda - 1)/tau_d (slow variables held), with its conjugate when it is complex. The structural mode is the eigenvalue of the weight matrix that the network's structure makes: the outlier of the block means where there is one (E-to-E x 1.5), the rightmost eigenvalue of the weights in the reference network, which has no outlier. It is the mode the summary of the structures follows (fig_ostruct_summary), not in general the rightmost frozen-gain eigenvalue: the table says how often the two are the same. FILLED CIRCLES: the eigenvalue of the full Jacobian whose dendritic pattern overlaps most with that frozen mode (its continuation), with its conjugate. The circles are drawn last, with black edges. ARROWS at an edge of the window, pointing out: the mode lies beyond that edge, open for the frozen mode and filled for its continuation; the next paragraph says where. Without adaptation there are no slow variables, the two coincide, and the open circle lies under the filled one. With adaptation the full spectrum solves z = (lambda(M(z)) - 1)/tau_d with the gains filtered by the slow variables, so a frozen mode that is real, or nearly so, can continue as a complex pair, a slow oscillation in the band between the adaptation filter and the dendritic low-pass; the table says where each panel's continuation lies.

OFF SCALE (the arrows, at the edge the mark lies beyond; the window is fitted to the panels with slow variables, and a mark with a real part below -15 1/s does not widen it): reference, no_adaptation: the frozen mode at 8 of the marks (conjugates counted), real parts from -21.6 to -0.974 1/s, |Im| from 12.6 to 16.1 1/s; reference, no_adaptation: the continuation at 8 of the marks (conjugates counted), real parts from -21.6 to -0.974 1/s, |Im| from 12.6 to 16.1 1/s; EEx1p5, no_adaptation: the frozen mode at 12 of the marks (conjugates counted), real parts from -28.2 to -26.5 1/s, |Im| from 0 to 0 1/s; EEx1p5, no_adaptation: the continuation at 12 of the marks (conjugates counted), real parts from -28.2 to -26.5 1/s, |Im| from 0 to 0 1/s; EEx1p5, sfa1_std1: the frozen mode at 12 of the marks (conjugates counted), real parts from -58.7 to -55.7 1/s, |Im| from 0 to 0 1/s; EEx1p5, sfa1_std1: the continuation at 12 of the marks (conjugates counted), real parts from -61.7 to -58.7 1/s, |Im| from 0 to 0 1/s. A structural mode tens of 1/s left of zero belongs to a network whose carrier neurons sit on the floor or the ceiling of the nonlinearity: stable because pinned. Where the overlap of the frozen mode with the structural eigenvector is low (the table), as for the bulk-edge mode of the reference network without adaptation, the mark is a different eigenvalue of the bulk's edge from state to state.

AXES: through the origin (`complex_plane_axes`), one unit of Re as long as one unit of Im, identical in every panel, no break: real axis [-14.1, 7.48] 1/s, imaginary axis [-11.1, 11.1] 1/s. The imaginary axis is the stability boundary. The view is a cut: the spectrum continues to the left, above and below. One tick right of zero on the real axis and one near each end of the imaginary axis, clear of the bulk, labelled on the outer panels only (real: the bottom row; imaginary: the first column). TICKS PASSED OVER, in every panel, because an open or filled circle of a panel that carries the tick labels comes near where the label would be: on the imaginary axis at -10, -8, 8, 10 1/s; the largest clear tick is drawn. The window is unchanged. Marks (open or filled) outside the view, per panel in reading order: 16, 0, 0, 24, 24, 0. Data: `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir\outlier_spectra\ospec_index.mat`.

THE STRUCTURAL MODE (the circles and arrows), per panel, over the 10 seed(s) of the index: each run gives the median over its calibration states, and the table the median of those over seeds with [min, max]. `structural` is the real part of the structural eigenvalue of the weights as a rate, (lambda_0 - 1)/tau_d: the linear network; `frozen Re`, `frozen |Im|` the mode with the gains frozen; `free Re`, `free Im` its continuation in the full Jacobian; `overlap, frozen` the modulus of the inner product of the frozen mode's eigenvector with the structural one, each normalized (1: the same pattern; low: the pattern is spread over several eigenvalues and the choice among them is not sharp, as for the bulk-edge mode of the reference network); `overlap, free` the same between the continuation's dendritic pattern and the frozen mode's, per run and, in the next column, the smallest and largest over every state of every seed; `rightmost` the fraction of states at which the mode is the rightmost frozen-gain eigenvalue. Rates in 1/s.

| network | condition | seeds | structural | frozen Re | frozen \|Im\| | free Re | free Im | overlap, frozen | overlap, free | overlap, free, all states | rightmost |
|---|---|---|---|---|---|---|---|---|---|---|---|
| reference | no_adaptation | 10 | 38.1 [36.9, 43.1] | -1.42 [-10, 3.31] | 6.13 [0, 12.3] | -1.42 [-10, 3.31] | 6.13 [0, 12.3] | 0.16 [0.14, 0.23] | 1.00 [1.00, 1.00] | [1.00, 1.00] | 0.08 [0.08, 0.33] |
| reference | sfa1_std1 | 10 | 38.1 [36.9, 43.1] | 3.89 [2.45, 4.49] | 1.68 [0.416, 3.66] | 0.0471 [-1.3, 0.216] | 5.41 [4.25, 6.2] | 0.32 [0.27, 0.49] | 0.83 [0.75, 0.89] | [0.44, 0.98] | 0.25 [0.00, 0.50] |
| reference | sfa3_stdc2 | 10 | 38.1 [36.9, 43.1] | 0.944 [0.519, 2.69] | 1.37 [0, 1.89] | -0.511 [-1.02, 0.288] | 3.78 [3.21, 4.23] | 0.34 [0.30, 0.51] | 0.82 [0.77, 0.94] | [0.47, 0.99] | 0.29 [0.08, 0.50] |
| EEx1p5 | no_adaptation | 10 | 249 [244, 254] | -26.6 [-30.8, -18.6] | 0 | -26.6 [-30.8, -18.6] | 0 | 0.80 [0.68, 0.82] | 1.00 [1.00, 1.00] | [1.00, 1.00] | 0.00 |
| EEx1p5 | sfa1_std1 | 10 | 249 [244, 254] | -57.3 [-60.2, -53.5] | 0 | -60.3 [-63.2, -56.5] | 0 | 0.89 [0.88, 0.89] | 1.00 [1.00, 1.00] | [1.00, 1.00] | 0.00 |
| EEx1p5 | sfa3_stdc2 | 10 | 249 [244, 254] | 0.306 [-1.44, 0.786] | 0 | -1.97 [-2.57, -1.73] | 5.73 [5.48, 6.12] | 0.94 [0.85, 0.95] | 0.97 [0.90, 0.98] | [0.73, 1.00] | 1.00 [0.67, 1.00] |

THE RIGHTMOST FROZEN-GAIN EIGENVALUE (not drawn; the circles of this figure until Plan 4) and the spectrum, the same way. `frozen` is the real part of the rightmost frozen-gain rate; `continuation` the real and imaginary part of the full-Jacobian eigenvalue that carries its pattern; `overlap` the modulus of the inner product of the two dendritic patterns, each normalized (1: the same pattern), per run and, in the next column, the smallest and largest over every state of every seed; `x fraction` the share of the continuation's eigenvector in the dendritic variables; `beyond zero` the number of eigenvalues of the full Jacobian with positive real part and `unstable states` the fraction of states with any; `abscissa` its rightmost real part (with adaptation, in a stable network, a single-neuron slow mode); `same at 0.02`, `same at 0.3` the fraction of states at which the continuation is the same eigenvalue when a candidate needs that dendritic fraction instead of 0.1. Rates in 1/s.

| network | condition | seeds | frozen Re | continuation Re | continuation Im | overlap | overlap, all states | x fraction | beyond zero | unstable states | abscissa | same at 0.02 | same at 0.3 |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| reference | no_adaptation | 10 | 5.59 [3.9, 6.67] | 5.59 [3.9, 6.67] | 0 [0, 1.24] | 1.00 | [1.00, 1.00] | 1.00 [1.00, 1.00] | 8 [5, 11] | 1.00 | 5.59 [3.9, 6.67] | 1.00 | 1.00 |
| reference | sfa1_std1 | 10 | 4.87 [4.75, 5.77] | 0.614 [0.364, 1.08] | 4.15 [3.23, 5.11] | 0.90 [0.87, 0.94] | [0.52, 0.98] | 0.78 [0.76, 0.80] | 5.5 [4, 9] | 0.92 [0.83, 1.00] | 0.709 [0.431, 1.42] | 1.00 | 1.00 |
| reference | sfa3_stdc2 | 10 | 2.18 [1.65, 3.17] | 0.138 [-0.212, 0.521] | 3.68 [3.35, 4.05] | 0.92 [0.87, 0.94] | [0.61, 0.99] | 0.69 [0.66, 0.70] | 2 [0, 4] | 0.71 [0.42, 0.92] | 0.213 [-0.0289, 0.715] | 1.00 | 1.00 |
| EEx1p5 | no_adaptation | 10 | -4.57 [-6.03, -2.6] | -4.57 [-6.03, -2.6] | 1.18 [0, 5.62] | 1.00 [1.00, 1.00] | [1.00, 1.00] | 1.00 [1.00, 1.00] | 0 | 0.00 | -4.57 [-6.03, -2.6] | 1.00 | 1.00 |
| EEx1p5 | sfa1_std1 | 10 | -1.49 [-2.4, -0.0891] | -3.39 [-4.01, -2.38] | 4.95 [4.48, 7.01] | 0.88 [0.79, 0.94] | [0.50, 0.97] | 0.80 [0.79, 0.87] | 0 | 0.00 | -0.366 [-0.41, -0.323] | 1.00 | 1.00 |
| EEx1p5 | sfa3_stdc2 | 10 | 0.306 [-1.24, 0.786] | -1.97 [-2.52, -1.73] | 5.73 [5.56, 6.12] | 0.97 [0.87, 0.98] | [0.71, 0.99] | 0.78 [0.77, 0.80] | 0 | 0.00 | -0.053 [-0.0566, -0.0464] | 1.00 | 1.00 |


## Panel B (fig_ostruct_summary): The structures of panel B are those of the gallery in `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir\concept_examples\concept_examples.mat`, keys in the outlier_structures stage: reference, EEx1p5, EIx0p9, IIx1p25, EEx1p6-EIx1p33-IEx1p33, reference_w27, lrA1p5W0p0, lrA1p4W1p0.

# Fig_Ostruct_Summary

Is adaptation's reining in of outliers limited to outliers made by a mismatch of the E and I block means? Every network of the outlier_structures stage, in three groups separated by dotted lines: low-rank structure added to the weights on random patterns of neurons (a real eigenvalue and conjugate pairs of increasing rotation at about 1.4 bulk radii, then two at about 2.5), local outliers of the balanced sparse Dale matrix with the reference network on new weights for comparison, and outliers of the block means (single routes changed; the E-I loop strengthened with E-to-E). Within a network the conditions in their colors. Each marker is the median over 5 seeds of the run's value, the bar the range (minimum to maximum) over those network realizations. TOP: detachment of the INTENDED mode (the eigenvalue of the frozen-gain effective connectivity that carries the structural mode's eigenvector), its real part over the theoretical bulk radius of each state, median over the window; LINEAR axis, every value at its place (drawn range -6.35 to 5.28; 5 network-condition medians are below -1). Shaded band: the bulk, from -1 to 1 in these units (the eigenvalues are centered on 0); gray line: its right edge. A mode below -1 has left the bulk on the far side, which happens when the neurons that carry it are pinned at the floor or ceiling. Open diamonds: the linear network of the same weights (f(x) = x), the real part of the structural eigenvalue (the eigenvalue of W that defines the mode) over the theoretical bulk radius of W, Re lambda_mode(W)/R_W; the same in every condition. MIDDLE: the fraction of E (filled) and I (open) neurons off the floor and the ceiling of the nonlinearity. BOTTOM: the real part of the mode as a rate, slow variables frozen (open) and free (filled, the continuation in the full Jacobian, median over the calibration states); dashed: zero.

SEEDS: the drawn networks have 5 seeds per network and condition; the networks of the stage that are not drawn here have 4 to 5 seeds.

DRAWN HERE: 8 of the stage's 15 networks, left to right: reference, EEx1p5, EIx0p9, IIx1p25, EEx1p6-EIx1p33-IEx1p33, reference_w27, lrA1p5W0p0, lrA1p4W1p0 (under the names Reference, E-to-E × 1.5, I-to-E down, I-to-I up, E-I loop, Local outlier, Real low-rank mode, Rotating low-rank mode). Where the caption says "every network" read these; the dotted lines fall where the group changes in this order. Not drawn and not tabulated here (the stand-alone fig_ostruct_summary has them): lrA1p4W0p15, lrA1p4W0p35, lrA1p4W0p6, lrA2p5W0p0, lrA2p5W1p0, ind200_w25, EEx1p6-EIx1p31-IEx1p31.

Rates are in 1/s, rotation rates in rad/s, structural eigenvalues (lam0_*_R) in units of the structural bulk radius R of the drawn matrix; detachments (mode_rho*, right_rho*) are against the theoretical radius R_eff of each state. Each cell: median [min, max] over the seeds. Definitions: `src/analysis/outlier_structures/ostruct_mode_measures.m`; the networks and the seed convention: `src/analysis/outlier_structures_stage_plan.m`. Data: `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir\outlier_structures\ostruct_index.mat`.

| network | condition | seeds | lam0_re_R | lam0_im_R | lambda_1 | mode_rho | mode_rho_p05 | mode_rho_p95 | mode_ov | mode_frac_rightmost | rate_frozen | rate_full | frac_on_E | frac_on_I | on_top | on_rest | right_rho | full_abscissa | full_frac_unstable |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| reference | no_adaptation | 5 | 0.991 [0.976, 1.04] | 0.0539 [0, 0.194] | 2.38 [2.01, 3.46] | 0.176 [0, 0.634] | -0.487 [-1.32, 0] | 1.03 [0.889, 1.08] | 0.157 [0.14, 0.175] | 0.109 [0.0846, 0.199] | -7.48 [-10, -0.377] | -3.64 [-10, 0.0225] | 0.132 [0.104, 0.14] | 0.152 [0.12, 0.164] | 0.1 [0.08, 0.14] | 0.138 [0.129, 0.158] | 0.949 [0.889, 0.986] | 5.98 [3.25, 6.36] | 1 |
| reference | sfa1_std1 | 5 | 0.991 [0.976, 1.04] | 0.0539 [0, 0.194] | 0.0456 [-0.195, 0.131] | 0.893 [0.83, 0.929] | 0.652 [0.606, 0.66] | 1.04 [1, 1.05] | 0.304 [0.285, 0.381] | 0.249 [0.144, 0.328] | 3.8 [2.53, 3.99] | -0.571 [-1.59, -0.135] | 0.788 [0.78, 0.84] | 0.808 [0.792, 0.824] | 0.78 [0.72, 0.86] | 0.802 [0.784, 0.838] | 0.984 [0.972, 0.999] | 0.54 [0.333, 1.7] | 0.875 [0.625, 1] |
| reference | sfa3_stdc2 | 5 | 0.991 [0.976, 1.04] | 0.0539 [0, 0.194] | -0.104 [-0.116, -0.077] | 0.87 [0.86, 0.902] | 0.616 [0.594, 0.649] | 1.02 [0.992, 1.03] | 0.34 [0.328, 0.382] | 0.224 [0.159, 0.328] | 0.758 [0.602, 1.38] | -0.384 [-0.899, 0.13] | 0.912 [0.884, 0.944] | 0.908 [0.9, 0.924] | 0.9 [0.86, 0.92] | 0.913 [0.896, 0.94] | 0.976 [0.973, 0.99] | 0.496 [0.29, 0.626] | 0.75 [0.625, 1] |
| EEx1p5 | no_adaptation | 5 | 4.61 [4.57, 4.66] | 0 | -5.14 [-5.92, -3.22] | -1.93 [-2.26, -1.51] | -2.08 [-2.43, -1.62] | -1.87 [-2.03, -1.39] | 0.793 [0.777, 0.812] | 0 | -25.6 [-28.4, -21.5] | -26.6 [-28, -21.3] | 0 | 0.068 [0.06, 0.084] | 0 | 0.0356 [0.0333, 0.0467] | 0.579 [0.54, 1.04] | -4.72 [-6.24, -3.43] | 0 |
| EEx1p5 | sfa1_std1 | 5 | 4.61 [4.57, 4.66] | 0 | -0.414 [-0.432, -0.355] | -5.7 [-5.73, -5.55] | -5.8 [-5.82, -5.63] | -5.57 [-5.64, -5.42] | 0.885 [0.882, 0.892] | 0 | -57.5 [-59.9, -56] | -60.6 [-62.4, -59.2] | 0.152 [0.108, 0.168] | 0.868 [0.84, 0.884] | 0 [0, 0.02] | 0.567 [0.527, 0.582] | 0.975 [0.967, 1.09] | -0.361 [-0.381, -0.326] | 0 |
| EEx1p5 | sfa3_stdc2 | 5 | 4.61 [4.57, 4.66] | 0 | -0.0998 [-0.103, -0.0973] | 1.29 [1.07, 1.39] | 1.19 [-4.53, 1.25] | 1.37 [1.19, 1.5] | 0.938 [0.837, 0.948] | 0.99 [0.602, 1] | 0.577 [-1.38, 0.779] | -1.79 [-2.55, -1.7] | 0.872 [0.828, 0.892] | 0.968 [0.968, 0.976] | 0.62 [0.54, 0.68] | 0.956 [0.94, 0.962] | 1.29 [1.08, 1.38] | -0.053 [-0.0564, -0.0464] | 0 |
| EIx0p9 | no_adaptation | 5 | 1.72 [1.7, 1.78] | 0 | -2 [-3.39, -0.324] | -1.62 [-1.94, 0.684] | -1.86 [-2.25, -0.841] | 0.271 [-1.7, 0.749] | 0.435 [0.391, 0.639] | 0 [0, 0.229] | -26 [-34.6, -3.23] | -22.6 [-35.3, -3.38] | 0.044 [0.028, 0.068] | 0.08 [0.056, 0.132] | 0 | 0.0622 [0.0578, 0.0978] | 0.784 [0.691, 0.812] | -1.91 [-3.09, -0.394] | 0 [0, 0.375] |
| EIx0p9 | sfa1_std1 | 5 | 1.72 [1.7, 1.78] | 0 | -0.374 [-0.425, -0.336] | 0.964 [0.951, 1.03] | 0.794 [-1.99, 0.939] | 1.05 [1.03, 1.1] | 0.682 [0.606, 0.748] | 0.517 [0.368, 0.756] | 1.88 [1.19, 2.49] | -1.71 [-2.21, -1.16] | 0.916 [0.876, 0.944] | 0.892 [0.868, 0.912] | 0.78 [0.72, 0.88] | 0.913 [0.904, 0.933] | 0.995 [0.979, 1.03] | -0.323 [-0.358, -0.248] | 0 |
| EIx0p9 | sfa3_stdc2 | 5 | 1.72 [1.7, 1.78] | 0 | -0.102 [-0.107, -0.0992] | 1.01 [0.95, 1.05] | 0.924 [0.818, 0.948] | 1.09 [1.04, 1.15] | 0.739 [0.687, 0.83] | 0.701 [0.294, 0.846] | 0.593 [0.0495, 0.818] | -0.984 [-1.18, -0.688] | 0.988 [0.988, 0.992] | 0.956 [0.948, 0.96] | 1 | 0.969 [0.964, 0.971] | 1.02 [1.01, 1.05] | -0.0539 [-0.0596, -0.0458] | 0 [0, 0.25] |
| IIx1p25 | no_adaptation | 5 | 1.96 [1.93, 2] | 0 | -0.131 [-1.61, 0.43] | -1.85 [-2.33, -0.851] | -2.42 [-2.65, -1.35] | -1.16 [-2.01, 0.728] | 0.597 [0.46, 0.694] | 0 [0, 0.0796] | -32.8 [-43.2, -20.4] | -33.2 [-45.1, -21.3] | 0.032 [0.032, 0.044] | 0.108 [0.088, 0.132] | 0 | 0.0778 [0.0733, 0.0889] | 0.728 [0.707, 0.876] | 0.387 [-1.32, 1.14] | 0.625 [0, 0.75] |
| IIx1p25 | sfa1_std1 | 5 | 1.96 [1.93, 2] | 0 | -0.401 [-0.458, -0.309] | -3.09 [-3.28, 0.825] | -3.39 [-3.5, -3.07] | 0.977 [-2.98, 1.09] | 0.655 [0.626, 0.671] | 0.0647 [0.00498, 0.408] | -53.3 [-55.3, 0.554] | -55.4 [-57.6, -23.9] | 0.876 [0.844, 0.908] | 0.832 [0.82, 0.856] | 0.7 [0.64, 0.8] | 0.869 [0.862, 0.896] | 0.973 [0.955, 1.01] | -0.257 [-0.348, 9.67e-05] | 0.125 [0, 0.5] |
| IIx1p25 | sfa3_stdc2 | 5 | 1.96 [1.93, 2] | 0 | -0.114 [-0.126, -0.11] | 0.973 [-2.96, 1] | -3.26 [-3.34, -3.17] | 1.09 [1.05, 1.15] | 0.737 [0.661, 0.773] | 0.537 [0.219, 0.711] | 1.71 [-46.3, 2.15] | -0.323 [-48.9, -0.23] | 0.988 [0.984, 0.992] | 0.876 [0.876, 0.88] | 1 | 0.922 [0.922, 0.927] | 1.01 [0.98, 1.01] | 0.0707 [0.0213, 0.405] | 0.625 [0.5, 0.875] |
| EEx1p6-EIx1p33-IEx1p33 | no_adaptation | 5 | 1.26 [1.1, 1.28] | 1.15 [1.04, 1.21] | 4.4 [4.06, 4.8] | -0.0158 [-0.0669, 0.317] | -1.12 [-1.15, -0.97] | 1.16 [1.1, 1.21] | 0.454 [0.445, 0.461] | 0.129 [0.0945, 0.204] | -10.3 [-11.2, -3.53] | -6.79 [-21.4, -1.21] | 0.096 [0.092, 0.108] | 0.156 [0.152, 0.168] | 0.12 [0.1, 0.14] | 0.127 [0.12, 0.133] | 0.971 [0.946, 0.992] | 8.15 [7.4, 11.6] | 1 |
| EEx1p6-EIx1p33-IEx1p33 | sfa1_std1 | 5 | 1.26 [1.1, 1.28] | 1.15 [1.04, 1.21] | 0.71 [0.125, 1.1] | 0.654 [0.553, 0.749] | -0.121 [-0.927, 0.223] | 1.2 [1.09, 1.31] | 0.609 [0.544, 0.694] | 0.179 [0.119, 0.249] | -0.917 [-1.45, 2.02] | 0.00246 [-4.59, 0.611] | 0.564 [0.444, 0.62] | 0.76 [0.708, 0.816] | 0.74 [0.74, 0.78] | 0.649 [0.547, 0.711] | 1.02 [0.988, 1.03] | 2.55 [1.06, 3.67] | 0.875 [0.625, 1] |
| EEx1p6-EIx1p33-IEx1p33 | sfa3_stdc2 | 5 | 1.26 [1.1, 1.28] | 1.15 [1.04, 1.21] | 0.0775 [-0.0973, 0.145] | 0.85 [0.804, 0.966] | 0.442 [0.145, 0.531] | 1.36 [1.31, 1.55] | 0.814 [0.741, 0.866] | 0.328 [0.209, 0.483] | -0.161 [-0.65, -0.08] | -0.675 [-1.23, 0.628] | 0.812 [0.76, 0.908] | 0.94 [0.92, 0.968] | 0.92 [0.88, 0.94] | 0.876 [0.838, 0.942] | 1.03 [1, 1.07] | 0.836 [-0.0449, 1.72] | 0.625 [0.375, 0.75] |
| reference_w27 | no_adaptation | 5 | 1.33 | 0 | -0.137 [-0.515, 0.219] | -0.0718 [-1.12, -0.0187] | -1.84 [-1.89, -1.76] | 0.845 [0.335, 0.89] | 0.294 [0.287, 0.32] | 0.104 [0.0149, 0.179] | -10.9 [-24.4, -10.2] | -11.6 [-25.2, 0.172] | 0.08 [0.068, 0.08] | 0.104 [0.104, 0.116] | 0.04 [0, 0.04] | 0.0978 [0.0978, 0.102] | 0.828 [0.817, 0.876] | 0.673 [0.0444, 0.98] | 0.625 [0.625, 0.75] |
| reference_w27 | sfa1_std1 | 5 | 1.33 | 0 | -0.127 [-0.186, 0.0575] | 1.02 [1.02, 1.02] | 0.761 [0.564, 0.834] | 1.17 [1.14, 1.17] | 0.625 [0.604, 0.638] | 0.582 [0.547, 0.642] | 4.56 [4.36, 4.76] | 0.382 [0.116, 0.558] | 0.868 [0.864, 0.876] | 0.832 [0.832, 0.844] | 0.98 | 0.838 [0.836, 0.844] | 1.04 [1.04, 1.05] | 0.788 [0.372, 0.959] | 0.875 [0.625, 0.875] |
| reference_w27 | sfa3_stdc2 | 5 | 1.33 | 0 | -0.105 [-0.118, -0.0925] | 1.02 [1.01, 1.02] | 0.821 [0.81, 0.832] | 1.15 [1.15, 1.17] | 0.615 [0.599, 0.624] | 0.627 [0.572, 0.642] | 2.31 [2.23, 2.38] | 0.0326 [-0.135, 0.62] | 0.932 [0.928, 0.936] | 0.924 [0.924, 0.932] | 0.98 | 0.922 [0.922, 0.929] | 1.04 [1.03, 1.05] | 0.472 [-0.0349, 0.731] | 0.75 [0.375, 0.875] |
| lrA1p5W0p0 | no_adaptation | 5 | 1.49 [1.4, 1.54] | 0 | 2.32 [1.68, 2.92] | 0.6 [0.499, 0.74] | -1.05 [-1.4, -0.012] | 1.08 [1.04, 1.12] | 0.215 [0.186, 0.248] | 0.229 [0.194, 0.239] | -1.06 [-2.5, 0.801] | -3.32 [-9.3, 2.45] | 0.124 [0.108, 0.144] | 0.132 [0.12, 0.152] | 0.1 [0.1, 0.12] | 0.131 [0.122, 0.149] | 0.961 [0.95, 1] | 4.4 [3.23, 5.96] | 1 |
| lrA1p5W0p0 | sfa1_std1 | 5 | 1.49 [1.4, 1.54] | 0 | -0.098 [-0.224, 0.339] | 0.984 [0.926, 1.06] | -0.308 [-1.04, 0.775] | 1.26 [1.24, 1.33] | 0.466 [0.372, 0.515] | 0.507 [0.403, 0.776] | 3.69 [3.31, 5.38] | -0.126 [-0.963, 0.204] | 0.74 [0.716, 0.772] | 0.752 [0.736, 0.784] | 0.62 [0.56, 0.72] | 0.749 [0.74, 0.782] | 1.03 [1.02, 1.07] | 0.499 [0.164, 0.507] | 0.75 [0.625, 1] |
| lrA1p5W0p0 | sfa3_stdc2 | 5 | 1.49 [1.4, 1.54] | 0 | -0.0172 [-0.111, 0.114] | 1 [0.965, 1.07] | 0.587 [-1.05, 0.905] | 1.24 [1.21, 1.37] | 0.498 [0.465, 0.558] | 0.572 [0.468, 0.796] | 1.51 [1.2, 2.31] | -0.356 [-0.942, 0.0139] | 0.876 [0.84, 0.9] | 0.88 [0.856, 0.892] | 0.74 [0.7, 0.86] | 0.889 [0.86, 0.904] | 1.05 [1.02, 1.06] | 0.00491 [-0.0384, 0.329] | 0.5 [0.375, 0.625] |
| lrA1p4W1p0 | no_adaptation | 5 | 1.42 [1.37, 1.46] | 1.01 [0.937, 1.02] | 2.75 [1.93, 3.54] | 0.661 [0.592, 0.674] | -0.907 [-0.975, -0.0135] | 1.06 [1, 1.08] | 0.268 [0.215, 0.295] | 0.184 [0.109, 0.229] | -0.144 [-0.644, 1.01] | 0.385 [-2.62, 2.92] | 0.14 [0.1, 0.148] | 0.156 [0.12, 0.164] | 0.12 [0.1, 0.16] | 0.142 [0.116, 0.16] | 0.971 [0.956, 0.992] | 5.52 [4.67, 5.89] | 1 |
| lrA1p4W1p0 | sfa1_std1 | 5 | 1.42 [1.37, 1.46] | 1.01 [0.937, 1.02] | 0.0345 [-0.0101, 0.047] | 0.864 [0.843, 0.967] | 0.535 [0.239, 0.7] | 1.14 [1.06, 1.15] | 0.598 [0.573, 0.627] | 0.229 [0.149, 0.418] | 1.68 [0.986, 3.11] | -0.98 [-3.25, 0.108] | 0.696 [0.668, 0.756] | 0.712 [0.66, 0.768] | 0.54 [0.54, 0.66] | 0.724 [0.676, 0.771] | 1.03 [1.02, 1.05] | 0.222 [0.0508, 0.43] | 0.5 [0.5, 0.75] |
| lrA1p4W1p0 | sfa3_stdc2 | 5 | 1.42 [1.37, 1.46] | 1.01 [0.937, 1.02] | -0.018 [-0.0416, -0.00204] | 0.958 [0.925, 1.04] | 0.764 [0.686, 0.872] | 1.13 [1.08, 1.18] | 0.732 [0.727, 0.759] | 0.403 [0.383, 0.701] | 0.915 [0.597, 2.08] | -0.503 [-1.29, 0.976] | 0.86 [0.82, 0.896] | 0.864 [0.828, 0.896] | 0.74 [0.72, 0.88] | 0.876 [0.836, 0.898] | 1.03 [1.01, 1.04] | 0.217 [-0.0433, 0.976] | 0.625 [0.375, 0.75] |

## The structural check of the weight draws

| network | seeds | lam0 / R | expected / R | distance | passed | reason |
|---|---|---|---|---|---|---|
| lrA1p5W0p0 | 7-8 | 1.4+0i | 1.5+0i | 0.066 | 1 |  |
| lrA1p4W0p15 | 7-8 | 1.36+0.113i | 1.4+0.15i | 0.039 | 1 |  |
| lrA1p4W0p35 | 7-8 | 1.37+0.358i | 1.4+0.35i | 0.02 | 1 |  |
| lrA1p4W0p6 | 7-8 | 1.39+0.621i | 1.4+0.6i | 0.015 | 1 |  |
| lrA1p4W1p0 | 7-8 | 1.41+1.02i | 1.4+1i | 0.0096 | 1 |  |
| lrA2p5W0p0 | 7-8 | 2.45+0i | 2.5+0i | 0.019 | 1 |  |
| lrA2p5W1p0 | 7-8 | 2.48+0.992i | 2.5+1i | 0.0077 | 1 |  |
| reference_w27 | 27-28 | 1.33+0i | 1.33+0i | 0.00015 | 1 |  |
| ind200_w25 | 25-26 | 1.16+0.641i | 1.16+0.64i | 0.0011 | 1 |  |
| reference | 7-8 | 1.02+0.0539i | none | NaN | 1 | no outlier intended |
| EEx1p5 | 7-8 | 4.66+0i | 4.63+0i | 0.0047 | 1 |  |
| EIx0p9 | 7-8 | 1.78+0i | 1.76+0i | 0.0081 | 1 |  |
| IIx1p25 | 7-8 | 2+0i | 1.98+0i | 0.01 | 1 |  |
| EEx1p6-EIx1p33-IEx1p33 | 7-8 | 1.26+1.15i | 1.21+1.14i | 0.03 | 1 |  |
| EEx1p6-EIx1p31-IEx1p31 | 7-8 | 1.31+0.657i | 1.22+0.657i | 0.067 | 1 |  |
| lrA1p5W0p0 | 1-2 | 1.45+0i | 1.5+0i | 0.033 | 1 |  |
| lrA1p4W0p15 | 1-2 | 1.44+0i | 1.4+0.15i | 0.11 | 1 |  |
| lrA1p4W0p35 | 1-2 | 1.38+0.245i | 1.4+0.35i | 0.074 | 1 |  |
| lrA1p4W0p6 | 1-2 | 1.37+0.514i | 1.4+0.6i | 0.059 | 1 |  |
| lrA1p4W1p0 | 1-2 | 1.37+0.937i | 1.4+1i | 0.04 | 1 |  |
| lrA2p5W0p0 | 1-2 | 2.44+0i | 2.5+0i | 0.023 | 1 |  |
| lrA2p5W1p0 | 1-2 | 2.48+0.925i | 2.5+1i | 0.029 | 1 |  |
| reference | 1-2 | 0.991+0.0232i | none | NaN | 1 | no outlier intended |
| EEx1p5 | 1-2 | 4.61+0i | 4.63+0i | 0.0043 | 1 |  |
| EIx0p9 | 1-2 | 1.7+0i | 1.76+0i | 0.035 | 1 |  |
| IIx1p25 | 1-2 | 1.95+0i | 1.98+0i | 0.017 | 1 |  |
| EEx1p6-EIx1p33-IEx1p33 | 1-2 | 1.28+1.04i | 1.21+1.14i | 0.071 | 1 |  |
| EEx1p6-EIx1p31-IEx1p31 | 1-2 | 1.41+0.649i | 1.22+0.657i | 0.14 | 1 |  |
| lrA1p5W0p0 | 2-3 | 1.54+0i | 1.5+0i | 0.029 | 1 |  |
| lrA1p4W0p15 | 2-3 | 1.41+0.174i | 1.4+0.15i | 0.019 | 1 |  |
| lrA1p4W0p35 | 2-3 | 1.42+0.378i | 1.4+0.35i | 0.023 | 1 |  |
| lrA1p4W0p6 | 2-3 | 1.43+0.627i | 1.4+0.6i | 0.025 | 1 |  |
| lrA1p4W1p0 | 2-3 | 1.44+1.01i | 1.4+1i | 0.023 | 1 |  |
| lrA2p5W0p0 | 2-3 | 2.5+0i | 2.5+0i | 0.0015 | 1 |  |
| lrA2p5W1p0 | 2-3 | 2.49+0.993i | 2.5+1i | 0.0041 | 1 |  |
| reference | 2-3 | 1.04+0i | none | NaN | 1 | no outlier intended |
| EEx1p5 | 2-3 | 4.57+0i | 4.63+0i | 0.015 | 1 |  |
| EIx0p9 | 2-3 | 1.71+0i | 1.76+0i | 0.031 | 1 |  |
| IIx1p25 | 2-3 | 1.93+0i | 1.98+0i | 0.023 | 1 |  |
| EEx1p6-EIx1p33-IEx1p33 | 2-3 | 1.1+1.12i | 1.21+1.14i | 0.071 | 1 |  |
| EEx1p6-EIx1p31-IEx1p31 | 2-3 | 1.23+0.707i | 1.22+0.657i | 0.037 | 1 |  |
| lrA1p5W0p0 | 3-4 | 1.54+0i | 1.5+0i | 0.026 | 1 |  |
| lrA1p4W0p15 | 3-4 | 1.41+0.215i | 1.4+0.15i | 0.047 | 1 |  |
| lrA1p4W0p35 | 3-4 | 1.44+0.412i | 1.4+0.35i | 0.051 | 1 |  |
| lrA1p4W0p6 | 3-4 | 1.46+0.647i | 1.4+0.6i | 0.049 | 1 |  |
| lrA1p4W1p0 | 3-4 | 1.46+1.02i | 1.4+1i | 0.038 | 1 |  |
| lrA2p5W0p0 | 3-4 | 2.55+0i | 2.5+0i | 0.02 | 1 |  |
| lrA2p5W1p0 | 3-4 | 2.51+1i | 2.5+1i | 0.0035 | 1 |  |
| reference | 3-4 | 0.976+0.0713i | none | NaN | 1 | no outlier intended |
| EEx1p5 | 3-4 | 4.63+0i | 4.63+0i | 0.0011 | 1 |  |
| EIx0p9 | 3-4 | 1.72+0i | 1.76+0i | 0.026 | 1 |  |
| IIx1p25 | 3-4 | 1.96+0i | 1.98+0i | 0.011 | 1 |  |
| EEx1p6-EIx1p33-IEx1p33 | 3-4 | 1.2+1.21i | 1.21+1.14i | 0.044 | 1 |  |
| EEx1p6-EIx1p31-IEx1p31 | 3-4 | 1.22+0.727i | 1.22+0.657i | 0.05 | 1 |  |
| lrA1p5W0p0 | 4-5 | 1.49+0i | 1.5+0i | 0.0077 | 1 |  |
| lrA1p4W0p15 | 4-5 | 1.44+0.12i | 1.4+0.15i | 0.039 | 1 |  |
| lrA1p4W0p35 | 4-5 | 1.43+0.329i | 1.4+0.35i | 0.024 | 1 |  |
| lrA1p4W0p6 | 4-5 | 1.42+0.589i | 1.4+0.6i | 0.015 | 1 |  |
| lrA1p4W1p0 | 4-5 | 1.42+0.989i | 1.4+1i | 0.013 | 1 |  |
| lrA2p5W0p0 | 4-5 | 2.45+0i | 2.5+0i | 0.02 | 1 |  |
| lrA2p5W1p0 | 4-5 | 2.49+0.987i | 2.5+1i | 0.0069 | 1 |  |
| reference | 4-5 | 0.986+0.194i | none | NaN | 1 | no outlier intended |
| EEx1p5 | 4-5 | 4.6+0i | 4.63+0i | 0.0075 | 1 |  |
| EIx0p9 | 4-5 | 1.72+0i | 1.76+0i | 0.023 | 1 |  |
| IIx1p25 | 4-5 | 1.96+0i | 1.98+0i | 0.0072 | 1 |  |
| EEx1p6-EIx1p33-IEx1p33 | 4-5 | 1.26+1.19i | 1.21+1.14i | 0.042 | 1 |  |
| EEx1p6-EIx1p31-IEx1p31 | 4-5 | 1.36+0.818i | 1.22+0.657i | 0.15 | 0 | the intended eigenvalue is at (1.36+0.818i) R, 15% from the expected (1.22+0.657i) R (tolerance 15%) |

## Runs not drawn

| network | condition | seeds | why |
|---|---|---|---|
| EEx1p6-EIx1p31-IEx1p31 | no_adaptation | 4-5 | skipped: the weight draw failed the structural check |
| EEx1p6-EIx1p31-IEx1p31 | sfa1_std1 | 4-5 | skipped: the weight draw failed the structural check |
| EEx1p6-EIx1p31-IEx1p31 | sfa3_stdc2 | 4-5 | skipped: the weight draw failed the structural check |


## Panel C (fig_outlier_dwell): Fig_Outlier_Dwell

One panel per network drawn (reference; by default the reference only, Tom 2026-11-23). An excursion is a run of consecutive sampled states at which the rightmost eigenvalue has positive real part. The curves give the fraction of excursions that last longer than the time on the horizontal axis (log). Colors are the conditions (No adaptation, Single-timescale adaptation, Multiple-timescale adaptation). DASHED, thin: the rightmost eigenvalue of the frozen-gain effective connectivity (slow variables held). SOLID, thick: the rightmost network mode of the full Jacobian (slow variables free). Each curve is the median across seeds of the per-seed Kaplan-Meier estimate. Bands: the 25th to 75th percentile across seeds of the per-seed estimates. An excursion that contains the first or the last sample of the window was cut off by it and is CENSORED: it counts as still going at its observed length and is not counted as having ended there. Where a seed's longest excursion was cut, its estimate ends there; the median is drawn while at least half of the seeds that have excursions contribute. A curve that ends above zero ends in a right-pointing TRIANGLE: the excursions still going there were cut off by the window. A condition without a curve has no excursion in any seed. BEYOND ZERO FOR THE WHOLE WINDOW IN EVERY SEED (a level line at 1 ending in a triangle at the window's length; its dwell time is longer than the window, and no more is known): reference, sfa1_std1, frozen gains.

Length of the series 200 s (samples times step, after settling); 10 seed(s): [7 8], [1 2], [2 3], [3 4], [4 5], [5 6], [6 7], [8 9], [9 10], [10 11]. Lengths are numbers of samples times the sampling step (`step`), so the resolution is one step. Data: `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir\outlier_spectra\ospec_index.mat`.

`time beyond zero`: fraction of the sampled states with the eigenvalue beyond zero, median over seeds [min, max]. `excursions`: the total over seeds (and per seed, median [min, max]). `cut`: of those, how many the window cut off, as start / end / both (both: one excursion spanning the whole window). `dwell q25, median, q75` (s): quartiles of the dwell time from the Kaplan-Meier estimate on the excursions of all seeds pooled, censoring respected; `> x` means the estimate does not fall that far within the longest observed excursion x, so the quartile is longer than that. `median per seed`: the same median from each seed's own estimate, median over the seeds where it is reached [min, max], and the number of seeds where it is. `longest`: the longest observed length, cut or not.

| network | condition | series | step (s) | seeds | seeds with excursions | time beyond zero | excursions | cut (start / end / both) | dwell q25 | dwell median | dwell q75 | median per seed | longest (s) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| reference | no_adaptation | frozen gains | 0.05 | 10 | 10 | 1.000 [0.998, 1.000] | 29 (1.5 [1, 9]) | 15 (5 / 5 / 5) | 21.2 | 128 | > 200 | 27.3 [21.2, 27.4] (3) | 200 |
| reference | no_adaptation | full Jacobian | 0.1 | 10 | 10 | 1.000 [0.998, 1.000] | 18 (1 [1, 5]) | 14 (4 / 4 / 6) | > 200 | > 200 | > 200 | 67.1 (1) | 200 |
| reference | sfa1_std1 | frozen gains | 0.05 | 10 | 10 | 1.000 | 10 (1) | 10 (0 / 0 / 10) | > 200 | > 200 | > 200 | - | 200 |
| reference | sfa1_std1 | full Jacobian | 0.1 | 10 | 10 | 0.896 [0.753, 0.907] | 1535 (132 [117, 236]) | 20 (10 / 10 / 0) | 0.5 | 0.8 | 1.5 | 0.9 [0.5, 1.5] (10) | 8.8 |
| reference | sfa3_stdc2 | frozen gains | 0.05 | 10 | 10 | 0.999 [0.942, 1.000] | 145 (4.5 [1, 96]) | 19 (9 / 9 / 1) | 0.2 | 2.35 | 12 | 26.1 [1.6, 160] (8) | 200 |
| reference | sfa3_stdc2 | full Jacobian | 0.1 | 10 | 10 | 0.662 [0.499, 0.835] | 2844 (278.5 [194, 393]) | 15 (10 / 5 / 0) | 0.2 | 0.3 | 0.6 | 0.4 [0.2, 0.6] (10) | 5 |


