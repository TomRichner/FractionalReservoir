# Main Figure 5: mechanism

Main Figure 5. (A) What adaptation does to the effective connectivity. Rows: the networks reference, EEx1p5. FIRST COLUMN, the linear network of the row's weights (f(x) = x: no adaptation, no depression, slope 1): the eigenvalues of its Jacobian (-I + W)/tau_d as rates (s^-1), gray left of the imaginary axis, black right of it, an outlier clear of the bulk larger and green; gray circle: the theoretical bulk of W. This column has its own window and scale, and a break in its real axis in the row whose weights make an outlier. OTHER COLUMNS, the conditions in their colors: eigenvalues of W D (each neuron's outgoing weights times its gain at a state the network visits, slow variables held) as rates (s^-1), so the imaginary axis is the stability boundary; solid gray circle: the theoretical bulk (the dashed calibrated radius of the appendix figure is not drawn here); no break in the real axis. ONE SEED IS DRAWN in (A): network seed [7 8], the first of the stage's index unless another was asked for. Under each condition panel: the neurons on their response curve, excitatory above the curve (E) and inhibitory below it (I). (B) to (D), every seed of the stage: against the structural outlier over the bulk radius, (B) the detachment of the rightmost frozen-gain eigenvalue, and on the black line with open diamonds that of the linear network, Re lambda_1(W)/R_W, (C) the responsive share of the excitatory neurons, (D) the mean excitatory gain over the mean inhibitory gain. The sections below are the sidecars of the two source figures, with every number.

Data read:

- `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir\outlier_spectra\ospec_index.mat`

## Panel A (fig_outlier_plane): Fig_Outlier_Plane

FIRST COLUMN, "Linear (f(x) = x)": the network with the row's weights and a linear unit in place of the neuron (no adaptation, no depression, slope 1 everywhere). Its Jacobian is (-I + W)/tau_d, so the dots are the eigenvalues of the weight matrix W drawn as rates (lambda - 1)/tau_d in 1/s, one spectrum per network (no state enters), network seed [7 8]. SOLID GRAY CIRCLE: the theoretical bulk of W, centered on -1/tau_d = -10 1/s, radius R_W/tau_d. GRAY DOTS: eigenvalues left of the imaginary axis; BLACK DOTS: right of it, directions that grow in the linear network; LARGER GREEN DOT: an outlier, an eigenvalue farther from the center than 1.2 bulk radii and right of the bulk. This column is what the weights alone do; the condition columns show what is left of it at the states the network visits. THE COLUMN HAS ITS OWN WINDOW AND SCALE (the bulk of W is about three times as wide as the frozen-gain ones): real axis [-74.8, 64.5] 1/s, imaginary axis [-89.9, 89.9] 1/s, one unit of Re as long as one of Im; ticks at -80, 80 1/s on the imaginary axis and, per row, at 60 / 250 1/s on the real axis. In a row with a break the real-axis tick at 60 1/s gives way to the one at the outlier. ITS REAL AXIS IS BROKEN in the rows with an eigenvalue far right of the bulk (EEx1p5: the stretch from 64.5 to 235 1/s is left out and the segment beyond it runs from 235 to 269 1/s; the gap has a slanted stroke on each side, the scale is the same on both sides); the other rows keep the room of that segment empty, so that the rows share one scale. No inset in this column: a linear unit has no operating point.

The linear network per row, median over the 10 seed(s) with [min, max]: the bulk radius R_W/tau_d, the rightmost real part of its eigenvalues, the number of eigenvalues right of zero, the number of outliers and the rightmost outlier; then, for the drawn seed, the dots in view (gray, black, green) and those not drawn.

| network | seeds | bulk radius (1/s) | rightmost Re (1/s) | right of zero | outliers | outlier Re (1/s) | drawn: radius (1/s) | drawn: rightmost Re (1/s) | drawn: gray | drawn: black | drawn: green | not drawn |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| reference | 10 | 48 [47.9, 48.1] | 38.1 [36.87, 43.15] | 183 [177, 188] | 0 | - | 47.99 | 38.8 | 318 | 182 | 0 | 0 |
| EEx1p5 | 10 | 56.3 [56.1, 56.4] | 249.4 [244.2, 254.5] | 190 [186, 193] | 1 | 249.4 [244.2, 254.5] | 56.35 | 252.3 | 308 | 190 | 1 | 1 |

Rows: the networks (reference, EEx1p5). Columns: the linear network of the row's weights, then the conditions. THE CONDITION COLUMNS: each panel overlays the 12 calibration states of one run, network seed [7 8] (500 neurons; the states are spread evenly over the measured window, 200 s). DOTS: every eigenvalue of the frozen-gain effective connectivity (each neuron's outgoing weights times its gain at that state, slow variables held), drawn as a rate (lambda - 1)/tau_d in 1/s, so the imaginary axis is the stability boundary. SOLID GRAY CIRCLE: the theoretical bulk, centered on -1/tau_d = -10 1/s, radius R_eff/tau_d predicted from the gains, the median over the drawn states, with no finite-size factor. NO DASHED CIRCLE is drawn; the window and the ticks are still sized from the circle of that radius times kappa, how far the rightmost eigenvalue of a structureless matrix with the same entries and gains reaches (95th percentile of the null draws). OPAQUE, LARGER DOTS: eigenvalues farther from the center than 1.03 times the theoretical radius of THEIR OWN state, in any direction (so a marked dot can lie inside the drawn median circle and an unmarked one outside it). The rightmost eigenvalue of each state is not ringed, and nothing marks where the mode would be with equal gains: what the weights alone do is the first column.

AXES OF THE CONDITION PANELS: through the origin (`complex_plane_axes`), one unit of Re as long as one unit of Im, identical in every condition panel: real axis [-31.4, 11.4] 1/s, imaginary axis [-21.4, 21.4] 1/s; ticks only outside the largest such circle (radius 17.8 1/s). There is no break in the real axis of the condition panels. EIGENVALUES LEFT OF THE WINDOW ARE NOT DRAWN (there is no break on the left). Over all seeds: reference, no_adaptation: 0 [0, 0.25] per state, real parts from -36.5 to -31.5 1/s; reference, sfa1_std1: 0 [0, 0.083] per state, real parts from -31.5 to -31.5 1/s; EEx1p5, no_adaptation: 0 [0, 0.33] per state, real parts from -34.8 to -31.4 1/s; EEx1p5, sfa1_std1: 1 per state, real parts from -60.9 to -52.6 1/s; EEx1p5, sfa3_stdc2: 1 per state, real parts from -49.3 to -40.8 1/s. TICKS LEFT OUT, in every condition panel, because an eigenvalue dot of some panel lies where the tick's label would be: on the real axis at -30 1/s and on the imaginary axis at -20, 20 1/s. The window is unchanged.

INSET (lower right of each panel; the letters E and I mark the two cell types). The black curve is the firing-rate nonlinearity, the piecewise sigmoid (S_a = 0.8): rate 0 (floor) below u = -0.6, quadratic up to -0.4, slope 1 up to 0.4, quadratic up to 0.6, rate 1 (ceiling) above. Each dot is one neuron at one of the drawn states, at its operating point; excitatory neurons in orange-red ABOVE the curve, inhibitory ones in blue BELOW it (the one E and one I color of `manuscript_style`, E_color and I_color; they are not the condition colors). Horizontal: u = x - (c/K) sum_k a_k - S_c, the argument of the nonlinearity relative to the neuron's own setpoint, so that every neuron lies on the one curve; shown from -1.5 to 1.5. Vertical: the rate, plus a uniform random offset of 0 to 0.12 away from the curve (up for E, down for I; fixed seed 1): the dots are ON the curve, and the band at a flat part is one rate. A neuron beyond the shown range of u is drawn in the short strip past the gap in the floor line (left) or the ceiling line (right), at a random place in it. The operating points are the stage's saved states; nothing is re-simulated.

Numbers per panel: the median over the 10 seed(s) of the index, with [min, max] where the seeds differ (seeds: [7 8], [1 2], [2 3], [3 4], [4 5], [5 6], [6 7], [8 9], [9 10], [10 11]). Counts of eigenvalues are means per state over a run's calibration states. `radius` is the median over those states (the solid circle of that seed); `detachment` is Re lambda_1 over the state's own R_eff, median over the whole window; `marked` the eigenvalues beyond 1.03 own radii, of which `right of center` (Re > -1/tau_d) and `right of zero` (locally unstable with the slow variables held); `beyond 1.00` those beyond the own radius itself; `null` the count beyond 1.03 own radii for the structureless matrices saved with each state (what chance alone marks); `left of window` the eigenvalues with real part below -31.4 1/s. Data: `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir\outlier_spectra\ospec_index.mat`.

| network | condition | seeds | radius (1/s) | kappa | detachment | marked | right of center | right of zero | beyond 1.00 | null | left of window |
|---|---|---|---|---|---|---|---|---|---|---|---|
| reference | no_adaptation | 10 | 16.6 [14.3, 17.4] | 1.121 [1.097, 1.135] | 0.967 [0.921, 0.987] | 4.2 [3.5, 4.9] | 1.7 [1.2, 2.1] | 0.5 [0.2, 1.2] | 5.8 [4.8, 7.1] | 1.7 [1.2, 2.4] | 0.00 [0.00, 0.25] |
| reference | sfa1_std1 | 10 | 15.3 [14.6, 15.7] | 1.068 [1.058, 1.079] | 0.992 [0.972, 1.016] | 5.8 [4.8, 7.2] | 2.1 [1.4, 3.2] | 1.0 [0.3, 1.6] | 10.6 [9.1, 13.3] | 1.7 [1.4, 2.2] | 0.00 [0.00, 0.08] |
| reference | sfa3_stdc2 | 10 | 12.5 [11.3, 13.2] | 1.069 [1.056, 1.076] | 0.977 [0.960, 1.054] | 5.5 [4.6, 7.0] | 1.9 [1.0, 2.7] | 0.5 [0.2, 0.8] | 10.2 [8.0, 11.0] | 1.5 [1.1, 1.8] | 0.00 |
| EEx1p5 | no_adaptation | 10 | 7.97 [6.52, 8.88] | 1.208 [1.162, 1.240] | 0.661 [0.552, 1.039] | 1.7 [1.0, 3.5] | 0.0 [0.0, 1.0] | 0.0 | 1.9 [1.0, 3.6] | 1.0 [0.8, 1.3] | 0.00 [0.00, 0.33] |
| EEx1p5 | sfa1_std1 | 10 | 8.46 [7.93, 8.95] | 1.085 [1.077, 1.101] | 0.988 [0.937, 1.248] | 3.2 [1.8, 5.7] | 1.2 [0.4, 2.3] | 0.0 [0.0, 0.4] | 5.6 [3.0, 8.6] | 1.6 [1.4, 2.7] | 1.00 |
| EEx1p5 | sfa3_stdc2 | 10 | 8.02 [7.48, 8.36] | 1.088 [1.069, 1.100] | 1.288 [1.082, 1.387] | 4.6 [3.2, 6.0] | 2.2 [1.0, 2.5] | 0.8 [0.0, 1.0] | 7.4 [5.8, 9.3] | 1.7 [1.4, 2.1] | 1.00 |

The neurons on the response curve: fractions of neuron-states (all neurons, all calibration states) on the sloped part (slope > 0), the floor (rate 0) and the ceiling (rate 1), by cell type, and the fraction beyond the inset's range of u (drawn in the strips). Median over seeds [min, max].

| network | condition | E sloped | E floor | E ceiling | I sloped | I floor | I ceiling | beyond u range |
|---|---|---|---|---|---|---|---|---|
| reference | no_adaptation | 0.138 [0.108, 0.156] | 0.413 [0.302, 0.623] | 0.446 [0.238, 0.590] | 0.152 [0.122, 0.183] | 0.426 [0.342, 0.566] | 0.437 [0.271, 0.515] | 0.656 [0.585, 0.707] |
| reference | sfa1_std1 | 0.789 [0.762, 0.872] | 0.203 [0.113, 0.237] | 0.005 [0.001, 0.015] | 0.809 [0.766, 0.858] | 0.186 [0.129, 0.232] | 0.006 [0.001, 0.013] | 0.002 [0.000, 0.003] |
| reference | sfa3_stdc2 | 0.909 [0.888, 0.941] | 0.091 [0.059, 0.112] | 0.000 [0.000, 0.008] | 0.916 [0.900, 0.935] | 0.084 [0.061, 0.100] | 0.000 [0.000, 0.004] | 0.000 |
| EEx1p5 | no_adaptation | 0.000 | 0.000 | 1.000 | 0.072 [0.055, 0.091] | 0.141 [0.114, 0.148] | 0.793 [0.778, 0.803] | 0.913 [0.893, 0.935] |
| EEx1p5 | sfa1_std1 | 0.150 [0.101, 0.169] | 0.000 | 0.850 [0.831, 0.899] | 0.872 [0.821, 0.894] | 0.044 [0.028, 0.057] | 0.080 [0.068, 0.145] | 0.206 [0.186, 0.228] |
| EEx1p5 | sfa3_stdc2 | 0.867 [0.826, 0.898] | 0.000 [0.000, 0.001] | 0.133 [0.102, 0.173] | 0.973 [0.962, 0.989] | 0.027 [0.011, 0.038] | 0.000 [0.000, 0.002] | 0.000 [0.000, 0.001] |

The drawn panels (seed [7 8]): the radii of the two circles, the marked dots in view, and the eigenvalue dots outside the window on any side (not drawn), totals over the 12 states.

| network | condition | solid radius (1/s) | kappa times radius (1/s; not drawn) | marked, in view | not drawn |
|---|---|---|---|---|---|
| reference | no_adaptation | 15.8 | 17.8 | 54 | 0 |
| reference | sfa1_std1 | 15.3 | 16.4 | 76 | 0 |
| reference | sfa3_stdc2 | 12.6 | 13.5 | 77 | 0 |
| EEx1p5 | no_adaptation | 8.88 | 10.6 | 12 | 0 |
| EEx1p5 | sfa1_std1 | 8.36 | 9.04 | 39 | 12 |
| EEx1p5 | sfa3_stdc2 | 7.72 | 8.41 | 56 | 12 |


## Panels B to D (fig_outlier_dose): Fig_Outlier_Dose

The E-to-E mean at 5 levels (reference, EEx1p1, EEx1p25, EEx1p5, EEx1p75; `reference` is 1), each placed on the horizontal axis by what it does to the weights: the structural outlier (largest real part of the eigenvalues of the realized block-mean matrix) over the structural bulk radius, the median across seeds. Below 1 the outlier is inside the bulk. Colors are the conditions (No adaptation, Single-timescale adaptation, Multiple-timescale adaptation). Thick lines with filled markers: the median across the 10 seed(s). Thin lines: each seed, its points at that seed's own structural ratio (the levels of one seed are the same random network with the E-to-E mean changed, so a thin line is a dose curve within one network). LEFT: detachment of the rightmost frozen-gain eigenvalue, its real part over the THEORETICAL radius of the bulk R_eff of the same state, with no finite-size enlargement (median over the measured window, 200 s (reference, EEx1p5), 20 s (EEx1p1, EEx1p25, EEx1p75), of the per-state ratio; log axis; gray line: at the theoretical radius). Open diamonds on the black line: the LINEAR network of the same weights (f(x) = x: no adaptation, no depression, slope 1), the rightmost real part of the eigenvalues of W over the theoretical bulk radius of W, Re lambda_1(W)/R_W; one value per level, the same in every condition (median over seeds). Where the E-to-E mean makes an outlier it equals the horizontal position; in the reference network, which has none, it is the edge of the bulk, about 1. MIDDLE: the fraction of excitatory neurons off the floor and ceiling of the nonlinearity (nonzero slope). RIGHT: mean gain of the excitatory neurons over that of the inhibitory ones. The left panel shows 0.4 to 7.15; 0 run(s) with a detachment below that are drawn at the bottom of the axis (their values are in the table). 500 neurons. Data: `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir\outlier_spectra\ospec_index.mat`.

Median over seeds, with [min, max] where they differ. `structural ratio` is the horizontal position; `linear` the linear network's detachment Re lambda_1(W)/R_W (the diamonds); `lambda_1` the largest Lyapunov exponent (1/s).

| network | condition | seeds | structural ratio | detachment | linear | responsive E | responsive I | gain E/I | kappa | lambda_1 |
|---|---|---|---|---|---|---|---|---|---|---|
| reference | no_adaptation | 10 | 0.0291 [-0.0718, 0.501] | 0.967 [0.921, 0.987] | 1 [0.976, 1.11] | 0.136 [0.108, 0.164] | 0.154 [0.124, 0.180] | 0.890 [0.746, 1.055] | 1.121 [1.097, 1.135] | +3.002 [+2.378, +4.105] |
| reference | sfa1_std1 | 10 | 0.0291 [-0.0718, 0.501] | 0.992 [0.972, 1.016] | 1 [0.976, 1.11] | 0.786 [0.748, 0.884] | 0.806 [0.772, 0.864] | 0.972 [0.940, 1.055] | 1.068 [1.058, 1.079] | +0.080 [-0.200, +0.240] |
| reference | sfa3_stdc2 | 10 | 0.0291 [-0.0718, 0.501] | 0.977 [0.960, 1.054] | 1 [0.976, 1.11] | 0.906 [0.884, 0.944] | 0.916 [0.900, 0.940] | 1.005 [0.951, 1.036] | 1.069 [1.056, 1.076] | -0.109 [-0.118, -0.071] |
| EEx1p1 | no_adaptation | 10 | 1.93 [1.86, 2.01] | 0.817 [0.724, 0.946] | 1.91 [1.76, 2.11] | 0.060 [0.028, 0.076] | 0.096 [0.072, 0.132] | 0.484 [0.272, 0.864] | 1.157 [1.128, 1.196] | -0.939 [-2.405, +0.660] |
| EEx1p1 | sfa1_std1 | 10 | 1.93 [1.86, 2.01] | 0.998 [0.971, 1.068] | 1.91 [1.76, 2.11] | 0.884 [0.840, 0.920] | 0.900 [0.868, 0.920] | 0.838 [0.757, 0.904] | 1.068 [1.057, 1.076] | -0.380 [-0.427, -0.297] |
| EEx1p1 | sfa3_stdc2 | 10 | 1.93 [1.86, 2.01] | 1.044 [0.980, 1.242] | 1.91 [1.76, 2.11] | 0.980 [0.956, 0.984] | 0.954 [0.948, 0.964] | 0.863 [0.816, 0.924] | 1.071 [1.058, 1.081] | -0.103 [-0.109, -0.064] |
| EEx1p25 | no_adaptation | 10 | 3.23 [3.16, 3.28] | 0.671 [0.551, 1.023] | 3.22 [3.11, 3.33] | 0.014 [0.008, 0.024] | 0.076 [0.048, 0.092] | 0.169 [0.122, 0.402] | 1.205 [1.166, 1.240] | -4.029 [-5.744, -1.282] |
| EEx1p25 | sfa1_std1 | 10 | 3.23 [3.16, 3.28] | 0.977 [0.924, 1.061] | 3.22 [3.11, 3.33] | 0.568 [0.512, 0.600] | 0.892 [0.844, 0.916] | 0.439 [0.381, 0.459] | 1.079 [1.072, 1.096] | -0.405 [-0.481, -0.356] |
| EEx1p25 | sfa3_stdc2 | 10 | 3.23 [3.16, 3.28] | 1.379 [1.154, 1.557] | 3.22 [3.11, 3.33] | 0.988 [0.980, 0.996] | 0.968 [0.960, 0.980] | 0.629 [0.587, 0.684] | 1.073 [1.068, 1.088] | -0.101 [-0.115, -0.099] |
| EEx1p5 | no_adaptation | 10 | 4.62 [4.55, 4.66] | 0.661 [0.552, 1.039] | 4.62 [4.53, 4.69] | 0.000 | 0.072 [0.052, 0.092] | 0.000 | 1.208 [1.162, 1.240] | -4.746 [-5.922, -2.871] |
| EEx1p5 | sfa1_std1 | 10 | 4.62 [4.55, 4.66] | 0.988 [0.937, 1.248] | 4.62 [4.53, 4.69] | 0.150 [0.104, 0.168] | 0.872 [0.820, 0.896] | 0.090 [0.068, 0.112] | 1.085 [1.077, 1.101] | -0.413 [-0.495, -0.355] |
| EEx1p5 | sfa3_stdc2 | 10 | 4.62 [4.55, 4.66] | 1.288 [1.082, 1.387] | 4.62 [4.53, 4.69] | 0.872 [0.828, 0.900] | 0.972 [0.964, 0.988] | 0.365 [0.337, 0.385] | 1.088 [1.069, 1.100] | -0.100 [-0.104, -0.097] |
| EEx1p75 | no_adaptation | 10 | 5.5 [5.45, 5.55] | 0.673 [0.542, 1.041] | 5.5 [5.42, 5.57] | 0.000 | 0.072 [0.052, 0.092] | 0.000 | 1.190 [1.164, 1.261] | -4.746 [-5.923, -2.871] |
| EEx1p75 | sfa1_std1 | 10 | 5.5 [5.45, 5.55] | 0.987 [0.918, 1.247] | 5.5 [5.42, 5.57] | 0.028 [0.016, 0.036] | 0.872 [0.812, 0.892] | 0.017 [0.005, 0.020] | 1.092 [1.083, 1.106] | -0.412 [-0.495, -0.355] |
| EEx1p75 | sfa3_stdc2 | 10 | 5.5 [5.45, 5.55] | 0.978 [0.952, 1.049] | 5.5 [5.42, 5.57] | 0.534 [0.484, 0.604] | 0.972 [0.968, 0.988] | 0.172 [0.141, 0.191] | 1.090 [1.079, 1.114] | -0.098 [-0.101, -0.095] |

Where each level is drawn, and the linear network (the diamonds):

| network | structural ratio, median over seeds | per seed | linear network, Re lambda_1(W)/R_W (diamond) |
|---|---|---|---|
| reference | 0.02914 | 0.2233, 0.5014, -0.07181, 0.02547, 0.3646, 0.006445, -0.03888, 0.03281, 0.4458, 0.01613 | 1.001 |
| EEx1p1 | 1.932 | 1.999, 2.001, 1.87, 1.951, 1.971, 1.858, 1.862, 1.903, 2.012, 1.912 | 1.913 |
| EEx1p25 | 3.235 | 3.28, 3.251, 3.158, 3.248, 3.237, 3.183, 3.161, 3.232, 3.279, 3.216 | 3.222 |
| EEx1p5 | 4.619 | 4.665, 4.621, 4.552, 4.639, 4.617, 4.592, 4.558, 4.644, 4.662, 4.612 | 4.616 |
| EEx1p75 | 5.502 | 5.549, 5.501, 5.447, 5.527, 5.503, 5.49, 5.452, 5.541, 5.548, 5.501 | 5.501 |

Per seed (the thin lines):

| network | condition | seed | structural ratio | detachment | linear | responsive E | gain E/I |
|---|---|---|---|---|---|---|---|
| reference | no_adaptation | 7-8 | 0.2233 | 0.9342 | 1.017 | 0.1200 | 0.7808 |
| reference | no_adaptation | 1-2 | 0.5014 | 0.9752 | 0.9911 | 0.1400 | 0.8634 |
| reference | no_adaptation | 2-3 | -0.07181 | 0.9286 | 1.037 | 0.1080 | 0.7461 |
| reference | no_adaptation | 3-4 | 0.02547 | 0.9866 | 0.9762 | 0.1320 | 1.0553 |
| reference | no_adaptation | 4-5 | 0.3646 | 0.9213 | 0.9856 | 0.1400 | 0.8794 |
| reference | no_adaptation | 5-6 | 0.006445 | 0.9841 | 1.008 | 0.1600 | 1.0451 |
| reference | no_adaptation | 6-7 | -0.03888 | 0.9775 | 0.9847 | 0.1640 | 0.8997 |
| reference | no_adaptation | 8-9 | 0.03281 | 0.9682 | 0.9939 | 0.1400 | 0.9153 |
| reference | no_adaptation | 9-10 | 0.4458 | 0.9667 | 1.106 | 0.1320 | 0.8281 |
| reference | no_adaptation | 10-11 | 0.01613 | 0.9468 | 1.056 | 0.1320 | 0.9043 |
| reference | sfa1_std1 | 7-8 | 0.2233 | 0.9925 | 1.017 | 0.7800 | 0.9636 |
| reference | sfa1_std1 | 1-2 | 0.5014 | 0.9966 | 0.9911 | 0.7840 | 1.0028 |
| reference | sfa1_std1 | 2-3 | -0.07181 | 0.9806 | 1.037 | 0.7840 | 0.9511 |
| reference | sfa1_std1 | 3-4 | 0.02547 | 0.9948 | 0.9762 | 0.8400 | 1.0445 |
| reference | sfa1_std1 | 4-5 | 0.3646 | 0.9721 | 0.9856 | 0.8120 | 0.9449 |
| reference | sfa1_std1 | 5-6 | 0.006445 | 0.9999 | 1.008 | 0.7880 | 0.9401 |
| reference | sfa1_std1 | 6-7 | -0.03888 | 0.9816 | 0.9847 | 0.7480 | 0.9690 |
| reference | sfa1_std1 | 8-9 | 0.03281 | 0.9916 | 0.9939 | 0.7600 | 0.9742 |
| reference | sfa1_std1 | 9-10 | 0.4458 | 1.0164 | 1.106 | 0.8840 | 1.0555 |
| reference | sfa1_std1 | 10-11 | 0.01613 | 0.9873 | 1.056 | 0.8120 | 1.0039 |
| reference | sfa3_stdc2 | 7-8 | 0.2233 | 0.9754 | 1.017 | 0.9040 | 1.0109 |
| reference | sfa3_stdc2 | 1-2 | 0.5014 | 0.9782 | 0.9911 | 0.9160 | 1.0252 |
| reference | sfa3_stdc2 | 2-3 | -0.07181 | 0.9775 | 1.037 | 0.8840 | 0.9702 |
| reference | sfa3_stdc2 | 3-4 | 0.02547 | 0.9884 | 0.9762 | 0.9400 | 1.0104 |
| reference | sfa3_stdc2 | 4-5 | 0.3646 | 0.9773 | 0.9856 | 0.9080 | 0.9699 |
| reference | sfa3_stdc2 | 5-6 | 0.006445 | 0.9911 | 1.008 | 0.8840 | 0.9508 |
| reference | sfa3_stdc2 | 6-7 | -0.03888 | 0.9623 | 0.9847 | 0.9000 | 1.0363 |
| reference | sfa3_stdc2 | 8-9 | 0.03281 | 0.9597 | 0.9939 | 0.8920 | 0.9643 |
| reference | sfa3_stdc2 | 9-10 | 0.4458 | 1.0537 | 1.106 | 0.9440 | 1.0216 |
| reference | sfa3_stdc2 | 10-11 | 0.01613 | 0.9770 | 1.056 | 0.9080 | 0.9991 |
| EEx1p1 | no_adaptation | 7-8 | 1.999 | 0.8335 | 1.975 | 0.0600 | 0.4917 |
| EEx1p1 | no_adaptation | 1-2 | 2.001 | 0.8341 | 1.92 | 0.0600 | 0.6220 |
| EEx1p1 | no_adaptation | 2-3 | 1.87 | 0.8681 | 1.9 | 0.0680 | 0.4770 |
| EEx1p1 | no_adaptation | 3-4 | 1.951 | 0.7772 | 1.917 | 0.0320 | 0.3647 |
| EEx1p1 | no_adaptation | 4-5 | 1.971 | 0.7999 | 1.909 | 0.0360 | 0.4479 |
| EEx1p1 | no_adaptation | 5-6 | 1.858 | 0.9464 | 1.825 | 0.0360 | 0.3067 |
| EEx1p1 | no_adaptation | 6-7 | 1.862 | 0.7964 | 1.757 | 0.0760 | 0.7302 |
| EEx1p1 | no_adaptation | 8-9 | 1.903 | 0.7427 | 1.802 | 0.0640 | 0.8645 |
| EEx1p1 | no_adaptation | 9-10 | 2.012 | 0.8504 | 2.114 | 0.0280 | 0.2722 |
| EEx1p1 | no_adaptation | 10-11 | 1.912 | 0.7245 | 1.945 | 0.0600 | 0.5446 |
| EEx1p1 | sfa1_std1 | 7-8 | 1.999 | 0.9887 | 1.975 | 0.9080 | 0.8579 |
| EEx1p1 | sfa1_std1 | 1-2 | 2.001 | 1.0434 | 1.92 | 0.8880 | 0.8950 |
| EEx1p1 | sfa1_std1 | 2-3 | 1.87 | 0.9871 | 1.9 | 0.9200 | 0.8334 |
| EEx1p1 | sfa1_std1 | 3-4 | 1.951 | 0.9945 | 1.917 | 0.8720 | 0.8425 |
| EEx1p1 | sfa1_std1 | 4-5 | 1.971 | 1.0025 | 1.909 | 0.8480 | 0.8109 |
| EEx1p1 | sfa1_std1 | 5-6 | 1.858 | 1.0681 | 1.825 | 0.8800 | 0.7571 |
| EEx1p1 | sfa1_std1 | 6-7 | 1.862 | 0.9933 | 1.757 | 0.9080 | 0.9041 |
| EEx1p1 | sfa1_std1 | 8-9 | 1.903 | 0.9707 | 1.802 | 0.9160 | 0.8611 |
| EEx1p1 | sfa1_std1 | 9-10 | 2.012 | 1.0189 | 2.114 | 0.8400 | 0.7859 |
| EEx1p1 | sfa1_std1 | 10-11 | 1.912 | 1.0155 | 1.945 | 0.8640 | 0.8137 |
| EEx1p1 | sfa3_stdc2 | 7-8 | 1.999 | 1.0421 | 1.975 | 0.9800 | 0.8874 |
| EEx1p1 | sfa3_stdc2 | 1-2 | 2.001 | 1.0654 | 1.92 | 0.9840 | 0.8733 |
| EEx1p1 | sfa3_stdc2 | 2-3 | 1.87 | 1.0395 | 1.9 | 0.9760 | 0.8617 |
| EEx1p1 | sfa3_stdc2 | 3-4 | 1.951 | 1.1006 | 1.917 | 0.9840 | 0.8155 |
| EEx1p1 | sfa3_stdc2 | 4-5 | 1.971 | 1.0180 | 1.909 | 0.9800 | 0.8331 |
| EEx1p1 | sfa3_stdc2 | 5-6 | 1.858 | 1.0467 | 1.825 | 0.9560 | 0.8173 |
| EEx1p1 | sfa3_stdc2 | 6-7 | 1.862 | 1.0419 | 1.757 | 0.9800 | 0.9240 |
| EEx1p1 | sfa3_stdc2 | 8-9 | 1.903 | 0.9804 | 1.802 | 0.9800 | 0.8648 |
| EEx1p1 | sfa3_stdc2 | 9-10 | 2.012 | 1.2423 | 2.114 | 0.9600 | 0.8308 |
| EEx1p1 | sfa3_stdc2 | 10-11 | 1.912 | 1.0691 | 1.945 | 0.9800 | 0.8718 |
| EEx1p25 | no_adaptation | 7-8 | 3.28 | 0.7602 | 3.267 | 0.0160 | 0.1694 |
| EEx1p25 | no_adaptation | 1-2 | 3.251 | 0.6034 | 3.231 | 0.0120 | 0.1688 |
| EEx1p25 | no_adaptation | 2-3 | 3.158 | 0.5511 | 3.176 | 0.0160 | 0.1966 |
| EEx1p25 | no_adaptation | 3-4 | 3.248 | 0.7340 | 3.23 | 0.0120 | 0.1404 |
| EEx1p25 | no_adaptation | 4-5 | 3.237 | 1.0232 | 3.209 | 0.0080 | 0.1216 |
| EEx1p25 | no_adaptation | 5-6 | 3.183 | 0.6930 | 3.174 | 0.0120 | 0.1356 |
| EEx1p25 | no_adaptation | 6-7 | 3.161 | 0.6354 | 3.111 | 0.0160 | 0.1932 |
| EEx1p25 | no_adaptation | 8-9 | 3.232 | 0.8370 | 3.218 | 0.0160 | 0.1426 |
| EEx1p25 | no_adaptation | 9-10 | 3.279 | 0.5921 | 3.329 | 0.0120 | 0.2630 |
| EEx1p25 | no_adaptation | 10-11 | 3.216 | 0.6488 | 3.227 | 0.0240 | 0.4022 |
| EEx1p25 | sfa1_std1 | 7-8 | 3.28 | 0.9724 | 3.267 | 0.6000 | 0.4533 |
| EEx1p25 | sfa1_std1 | 1-2 | 3.251 | 0.9884 | 3.231 | 0.5880 | 0.4514 |
| EEx1p25 | sfa1_std1 | 2-3 | 3.158 | 0.9368 | 3.176 | 0.5840 | 0.4331 |
| EEx1p25 | sfa1_std1 | 3-4 | 3.248 | 1.0229 | 3.23 | 0.5120 | 0.4021 |
| EEx1p25 | sfa1_std1 | 4-5 | 3.237 | 0.9819 | 3.209 | 0.5480 | 0.4442 |
| EEx1p25 | sfa1_std1 | 5-6 | 3.183 | 0.9726 | 3.174 | 0.5960 | 0.4593 |
| EEx1p25 | sfa1_std1 | 6-7 | 3.161 | 0.9237 | 3.111 | 0.5560 | 0.4584 |
| EEx1p25 | sfa1_std1 | 8-9 | 3.232 | 0.9527 | 3.218 | 0.5800 | 0.4199 |
| EEx1p25 | sfa1_std1 | 9-10 | 3.279 | 1.0614 | 3.329 | 0.5160 | 0.3808 |
| EEx1p25 | sfa1_std1 | 10-11 | 3.216 | 1.0082 | 3.227 | 0.5200 | 0.4207 |
| EEx1p25 | sfa3_stdc2 | 7-8 | 3.28 | 1.4077 | 3.267 | 0.9840 | 0.6427 |
| EEx1p25 | sfa3_stdc2 | 1-2 | 3.251 | 1.3943 | 3.231 | 0.9880 | 0.6206 |
| EEx1p25 | sfa3_stdc2 | 2-3 | 3.158 | 1.3434 | 3.176 | 0.9880 | 0.6303 |
| EEx1p25 | sfa3_stdc2 | 3-4 | 3.248 | 1.3642 | 3.23 | 0.9920 | 0.5875 |
| EEx1p25 | sfa3_stdc2 | 4-5 | 3.237 | 1.1544 | 3.209 | 0.9800 | 0.6168 |
| EEx1p25 | sfa3_stdc2 | 5-6 | 3.183 | 1.3487 | 3.174 | 0.9880 | 0.6354 |
| EEx1p25 | sfa3_stdc2 | 6-7 | 3.161 | 1.4061 | 3.111 | 0.9920 | 0.6840 |
| EEx1p25 | sfa3_stdc2 | 8-9 | 3.232 | 1.3028 | 3.218 | 0.9960 | 0.6264 |
| EEx1p25 | sfa3_stdc2 | 9-10 | 3.279 | 1.5568 | 3.329 | 0.9880 | 0.6279 |
| EEx1p25 | sfa3_stdc2 | 10-11 | 3.216 | 1.3993 | 3.227 | 0.9960 | 0.6386 |
| EEx1p5 | no_adaptation | 7-8 | 4.665 | 0.5619 | 4.656 | 0.0000 | 0.0000 |
| EEx1p5 | no_adaptation | 1-2 | 4.621 | 0.6699 | 4.614 | 0.0000 | 0.0000 |
| EEx1p5 | no_adaptation | 2-3 | 4.552 | 1.0392 | 4.566 | 0.0000 | 0.0000 |
| EEx1p5 | no_adaptation | 3-4 | 4.639 | 0.5517 | 4.629 | 0.0000 | 0.0000 |
| EEx1p5 | no_adaptation | 4-5 | 4.617 | 0.5764 | 4.599 | 0.0000 | 0.0000 |
| EEx1p5 | no_adaptation | 5-6 | 4.592 | 0.7557 | 4.586 | 0.0000 | 0.0000 |
| EEx1p5 | no_adaptation | 6-7 | 4.558 | 0.6526 | 4.525 | 0.0000 | 0.0000 |
| EEx1p5 | no_adaptation | 8-9 | 4.644 | 0.8243 | 4.641 | 0.0000 | 0.0000 |
| EEx1p5 | no_adaptation | 9-10 | 4.662 | 0.5946 | 4.694 | 0.0000 | 0.0000 |
| EEx1p5 | no_adaptation | 10-11 | 4.612 | 0.6890 | 4.617 | 0.0000 | 0.0000 |
| EEx1p5 | sfa1_std1 | 7-8 | 4.665 | 0.9774 | 4.656 | 0.1480 | 0.0828 |
| EEx1p5 | sfa1_std1 | 1-2 | 4.621 | 1.0848 | 4.614 | 0.1680 | 0.0848 |
| EEx1p5 | sfa1_std1 | 2-3 | 4.552 | 0.9677 | 4.566 | 0.1600 | 0.0945 |
| EEx1p5 | sfa1_std1 | 3-4 | 4.639 | 1.0335 | 4.629 | 0.1080 | 0.0769 |
| EEx1p5 | sfa1_std1 | 4-5 | 4.617 | 0.9794 | 4.599 | 0.1520 | 0.1010 |
| EEx1p5 | sfa1_std1 | 5-6 | 4.592 | 0.9371 | 4.586 | 0.1440 | 0.1036 |
| EEx1p5 | sfa1_std1 | 6-7 | 4.558 | 0.9659 | 4.525 | 0.1680 | 0.1117 |
| EEx1p5 | sfa1_std1 | 8-9 | 4.644 | 0.9959 | 4.641 | 0.1640 | 0.0852 |
| EEx1p5 | sfa1_std1 | 9-10 | 4.662 | 1.2480 | 4.694 | 0.1040 | 0.0684 |
| EEx1p5 | sfa1_std1 | 10-11 | 4.612 | 0.9957 | 4.617 | 0.1400 | 0.0988 |
| EEx1p5 | sfa3_stdc2 | 7-8 | 4.665 | 1.3867 | 4.656 | 0.8920 | 0.3778 |
| EEx1p5 | sfa3_stdc2 | 1-2 | 4.621 | 1.3450 | 4.614 | 0.8760 | 0.3594 |
| EEx1p5 | sfa3_stdc2 | 2-3 | 4.552 | 1.2916 | 4.566 | 0.8920 | 0.3740 |
| EEx1p5 | sfa3_stdc2 | 3-4 | 4.639 | 1.1967 | 4.629 | 0.8680 | 0.3374 |
| EEx1p5 | sfa3_stdc2 | 4-5 | 4.617 | 1.0821 | 4.599 | 0.8320 | 0.3503 |
| EEx1p5 | sfa3_stdc2 | 5-6 | 4.592 | 1.2841 | 4.586 | 0.8800 | 0.3739 |
| EEx1p5 | sfa3_stdc2 | 6-7 | 4.558 | 1.3599 | 4.525 | 0.8640 | 0.3853 |
| EEx1p5 | sfa3_stdc2 | 8-9 | 4.644 | 1.2331 | 4.641 | 0.9000 | 0.3630 |
| EEx1p5 | sfa3_stdc2 | 9-10 | 4.662 | 1.2716 | 4.694 | 0.8280 | 0.3601 |
| EEx1p5 | sfa3_stdc2 | 10-11 | 4.612 | 1.3042 | 4.617 | 0.8640 | 0.3662 |
| EEx1p75 | no_adaptation | 7-8 | 5.549 | 0.5608 | 5.542 | 0.0000 | 0.0000 |
| EEx1p75 | no_adaptation | 1-2 | 5.501 | 0.6761 | 5.497 | 0.0000 | 0.0000 |
| EEx1p75 | no_adaptation | 2-3 | 5.447 | 1.0414 | 5.46 | 0.0000 | 0.0000 |
| EEx1p75 | no_adaptation | 3-4 | 5.527 | 0.5416 | 5.52 | 0.0000 | 0.0000 |
| EEx1p75 | no_adaptation | 4-5 | 5.503 | 0.5782 | 5.489 | 0.0000 | 0.0000 |
| EEx1p75 | no_adaptation | 5-6 | 5.49 | 0.7682 | 5.484 | 0.0000 | 0.0000 |
| EEx1p75 | no_adaptation | 6-7 | 5.452 | 0.6694 | 5.424 | 0.0000 | 0.0000 |
| EEx1p75 | no_adaptation | 8-9 | 5.541 | 0.8280 | 5.541 | 0.0000 | 0.0000 |
| EEx1p75 | no_adaptation | 9-10 | 5.548 | 0.5928 | 5.574 | 0.0000 | 0.0000 |
| EEx1p75 | no_adaptation | 10-11 | 5.501 | 0.6831 | 5.504 | 0.0000 | 0.0000 |
| EEx1p75 | sfa1_std1 | 7-8 | 5.549 | 0.9880 | 5.542 | 0.0320 | 0.0131 |
| EEx1p75 | sfa1_std1 | 1-2 | 5.501 | 1.0824 | 5.497 | 0.0160 | 0.0051 |
| EEx1p75 | sfa1_std1 | 2-3 | 5.447 | 1.0113 | 5.46 | 0.0280 | 0.0172 |
| EEx1p75 | sfa1_std1 | 3-4 | 5.527 | 1.0151 | 5.52 | 0.0280 | 0.0167 |
| EEx1p75 | sfa1_std1 | 4-5 | 5.503 | 0.9607 | 5.489 | 0.0280 | 0.0184 |
| EEx1p75 | sfa1_std1 | 5-6 | 5.49 | 0.9184 | 5.484 | 0.0360 | 0.0195 |
| EEx1p75 | sfa1_std1 | 6-7 | 5.452 | 0.9467 | 5.424 | 0.0280 | 0.0181 |
| EEx1p75 | sfa1_std1 | 8-9 | 5.541 | 0.9768 | 5.541 | 0.0200 | 0.0122 |
| EEx1p75 | sfa1_std1 | 9-10 | 5.548 | 1.2469 | 5.574 | 0.0200 | 0.0151 |
| EEx1p75 | sfa1_std1 | 10-11 | 5.501 | 0.9856 | 5.504 | 0.0240 | 0.0176 |
| EEx1p75 | sfa3_stdc2 | 7-8 | 5.549 | 1.0057 | 5.542 | 0.5640 | 0.1781 |
| EEx1p75 | sfa3_stdc2 | 1-2 | 5.501 | 1.0487 | 5.497 | 0.5640 | 0.1725 |
| EEx1p75 | sfa3_stdc2 | 2-3 | 5.447 | 0.9741 | 5.46 | 0.5440 | 0.1711 |
| EEx1p75 | sfa3_stdc2 | 3-4 | 5.527 | 0.9640 | 5.52 | 0.5040 | 0.1407 |
| EEx1p75 | sfa3_stdc2 | 4-5 | 5.503 | 0.9600 | 5.489 | 0.5080 | 0.1607 |
| EEx1p75 | sfa3_stdc2 | 5-6 | 5.49 | 1.0223 | 5.484 | 0.6040 | 0.1906 |
| EEx1p75 | sfa3_stdc2 | 6-7 | 5.452 | 0.9543 | 5.424 | 0.5040 | 0.1693 |
| EEx1p75 | sfa3_stdc2 | 8-9 | 5.541 | 0.9817 | 5.541 | 0.5560 | 0.1747 |
| EEx1p75 | sfa3_stdc2 | 9-10 | 5.548 | 1.0322 | 5.574 | 0.4840 | 0.1580 |
| EEx1p75 | sfa3_stdc2 | 10-11 | 5.501 | 0.9516 | 5.504 | 0.5240 | 0.1728 |


