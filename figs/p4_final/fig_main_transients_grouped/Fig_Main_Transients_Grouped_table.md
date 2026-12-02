# Main figure: brief transient expansions, reshaped spectra, selective amplification

Main figure (merged transients). Columns of rows (A) to (D): no_adaptation, sfa1_std1, sfa3_stdc2, in their colors. (A) Input to 12 E and 12 I neurons; it changes every 5 s. Steps marked with a letter are not random: P push-pull (excite E / inhibit I), S shared (excite E / excite I), W worst case (the optimal input direction of the active propagator, per condition); each has the L2 norm 5.3, the root mean square of the random patterns' norms. Steps: random, random, push_pull, random, shared, random, worst_case, random. (B) Expansion: the positive local growth rates summed over the 150 tracked directions, in bits/s; above each column the Lyapunov exponent lambda_1 over the whole window, [0, 40] s. One axis for the three columns, on a square-root scale (ticks in bits/s); nothing is clipped. The letters mark the moments of the switches to P, S and W. (C) Eigenvalues of the full Jacobian at 40 states of that run (one per second), pooled, as a density; dashed green: zero. Over it the predicted edge of the bulk: dashed gray, with the adaptive variables frozen (a circle about -1/tau_d); solid in the condition's color, with them active (the curve R(z) = |1 + tau_d z|). Without adaptation the two are one circle. Medians over the 40 states. (D) The same eigenvalues by real part, per snapshot, logarithmic counts. (E) Non-normal amplification margin of the dendritic block of the Jacobian, numerical minus spectral abscissa, per sampled state: line 5 to 95 %, box the interquartile range, bar the median. (F) Gain of the active dendritic propagator against time after a perturbation, medians over the regular states, for the three inputs of row (A), under the same letters and in the letters' colors: P, opposite-signed input to E and I (excite E / inhibit I); S, shared input (excite E / excite I); W, the worst case, the largest gain over all inputs at each time (the W step of (A) applies the one direction that attains it at its peak); the first 2 s; dashed gray: unity. Every gain is per unit input: the stage transient_gain divides each direction by its L2 norm, so every curve starts at 1 and the worst case is at or above the others at every time. Read from `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir`.

Data read:

- `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir\local_lyapunov\local_lyapunov_spectra.mat`
- `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir\local_lyapunov\local_lyapunov_data.mat`
- `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir\eig_heatmap\eig_heatmap_data.mat`
- `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir\transient_gain\transient_gain_data.mat`
- `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir\switch_boundary\switch_boundary_data.mat`

## Rows A to D (fig_main3_stability: local_lyapunov, its spectra): Paper layout, without the lambda_1 row (show_lambda_row false, the default since FD-031). Switching data: top-K QR, K=150 tracked directions; accumulation [0,40] s; saved segment-start timestamps retained. Settings are read from the completed saved analysis.

Rows, top to bottom: (A) input, 24 fixed actual neurons (12 evenly spaced E and 12 I), identical indices across conditions; (B) expansive transients: sum(max(saved local QR rates,0),2)/log(2), the positive local growth summed over the K = 150 tracked QR directions, in bits/s; a lower bound when more than K directions expand; it is not a measurement of KS entropy or information transmission; the small label in each (B) panel is the accumulated leading Lyapunov exponent lambda_1 at the end of the accumulation window (the value the removed row printed); (C) eigenvalue density heat map. Eigenvalue and switching stages are separate examples.

Columns, left to right: no_adaptation, sfa1_std1, sfa3_stdc2 (titled and coloured by condition name; heat-map tiles taken by condition).

spectra_source local_lyapunov (FD-034): the heat map and its Ritz values are NOT a separate example. They are taken at states of the switching run of the expansion row, and the Ritz values come from the top-150 pass whose positive local rates that row sums. That pass: alignment over [-10, 0] s, accumulation over [0, 40] s.

Row (D): for each condition, the real parts of the eigenvalues of the Jacobian at the sampled states of row (C), as a histogram (bars: eigenvalues per snapshot in each bin of (C)'s real axis, logarithmic count axis), drawn over [-11, 3] s^-1. Dashed: zero. Eigenvalues right of zero per snapshot against the expectation of a uniform disk (the network's n eigenvalues, centered at -1/tau_d, its radius the random-matrix radius of the connectivity times the root-mean-square frozen gain at those snapshots): no_adaptation 8.55 against 67.45; sfa1_std1 3.05 against 42.80; sfa3_stdc2 1.70 against 8.93 (the table's last column; its other columns give the disk and the rest).

# Jacobian eigenvalues projected on the real axis, against a uniform disk

States: 40 per condition along the switching-input run of the local_lyapunov stage, at t = 1 to 40 s (run_local_lyapunov; the states of the eigenvalue density drawn from the same file). That run accumulates over [0, 40] s after 10 s of alignment over [-10, 0] s.

Histogram: Re(lambda) of the eigenvalues of the full Jacobian at the sampled states, counts per state, 200 bins of width 0.1516 1/s over [-26.67, 3.643] 1/s (the density figure's window). Dotted curve: the projection of a uniform disk holding n eigenvalues, radius drawn: `gain` (reference false: the curve is not drawn on this figure). Count axis: `log`.

| Condition | eigenvalues per state | n in the disk | center c (1/s) | radius drawn (1/s) | radius, unit gain | radius, rms gain | rms gain | outside the disk's real-axis extent | Re > 0 | Re(lambda) 0.1 and 99.9 percentiles | within the extent: histogram / n | peak bin: histogram / curve at the center | right of zero: histogram / curve |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| No adaptation | 500 | 500 | -10 | 16.3 | 48 | 16.3 | 0.339 | 0.4% | 1.71% (8.55 per state) | -28.4, +6.29 | 1.00 | 427 / 2.97 | 8.55 / 67.45 per state |
| Single-timescale adaptation | 2000 | 500 | -10 | 13.9 | 48 | 13.9 | 0.29 | 0.5% | 0.15% (3.05 per state) | -26, +0.244 | 3.98 | 116 / 3.47 | 3.05 / 42.80 per state |
| Multiple-timescale adaptation | 4000 | 500 | -10 | 11.1 | 48 | 11.1 | 0.231 | 0.2% | 0.04% (1.70 per state) | -21.7, -0.0451 | 7.99 | 69.5 / 4.36 | 1.70 / 8.93 per state |

Columns. **eigenvalues per state**: the state dimension N. **n in the disk**: the number of neurons, the eigenvalues the reference describes. **radius, unit gain**: R / tau_d, R the theoretical bulk radius of W. **radius, rms gain**: R rms(d) / tau_d, d the frozen gains (slope times the route's output factor), rms over neurons, mean over states (NaN when the run holds no gains). **outside the extent**: share of all eigenvalues with Re outside [c - rho, c + rho]. **within the extent: histogram / n**: eigenvalues per state inside that range over n; above 1 because the slow variables' eigenvalues lie there too. **peak bin**: counts per state in the bin at the center against the curve there. **right of zero**: eigenvalues per state with Re > 0 against the n the uniform disk puts there.

## Caption paragraph, to adapt

Histograms: real parts of the eigenvalues of the Jacobian at the sampled states (the eigenvalues of the density figure, projected on the real axis; counts per state). Dotted: the projection expected if the network's n eigenvalues filled a disk uniformly, as the eigenvalues of a random matrix do: a semicircle centered at -1/tau_d whose radius is the random-matrix radius of the connectivity times the root-mean-square gain of the neurons at the sampled states. The curve describes only the n eigenvalues of the dendritic block; the adaptation and depression variables add the others, which appear as the narrow peaks near their own rates. Dashed: zero.

## Row (D) of the composite

Row (D): for each condition, the real parts of the eigenvalues of the Jacobian at the sampled states of row (C), as a histogram (bars: eigenvalues per snapshot in each bin of (C)'s real axis, logarithmic count axis), drawn over [-11, 3] s^-1. Dashed: zero. Eigenvalues right of zero per snapshot against the expectation of a uniform disk (the network's n eigenvalues, centered at -1/tau_d, its radius the random-matrix radius of the connectivity times the root-mean-square frozen gain at those snapshots): no_adaptation 8.55 against 67.45; sfa1_std1 3.05 against 42.80; sfa3_stdc2 1.70 against 8.93 (the table's last column; its other columns give the disk and the rest).


## The predicted edge in row C (switch_boundary): The predicted edge of the bulk on row (C)

Stage switch_boundary (`C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir\switch_boundary\switch_boundary_data.mat`): the switching run of the local_lyapunov stage made again and its 40 sampled states taken (t = 1 to 40 s); same run as the eigenvalues': frozen gains at the 40 states agree to 0 (relative). R_median is the median over the sampled states of the predicted bulk radius R(z) at each grid point; inside the curve R_median(z) = |1 + tau_d z| at least half of the states are predicted to hold bulk eigenvalues at z. R_frozen_median is the median frozen radius: the circle |1 + tau_d z| = R_frozen_median.

Dashed: |1 + tau_d z| = R_frozen, the median over the states of the frozen radius. Solid, condition color: R(z) = |1 + tau_d z| for the median over the states of the predicted radius R(z). Edge = the largest real part on the curve. "Off the real axis" = |Im| > 0.5 s^-1 inside the grid.

| condition | frozen edge (s^-1) | predicted edge, median boundary (s^-1) | predicted edge per state, min to max (s^-1) | rightmost eigenvalue per state, median (max) (s^-1) | eigenvalues off the real axis: share outside the boundary | their 99.9 % real part (s^-1) | eigenvalues right of zero per state | of them outside the boundary |
|---|---|---|---|---|---|---|---|---|
| no_adaptation | +6.06 | +6.06 | +4.37 to +8.08 | +4.87 (+9.57) | 10.54 % of 2542 | +7.01 | 8.55 | 1.98 |
| sfa1_std1 | +4.09 | +0.10 | -0.70 to +1.80 | +0.07 (+3.11) | 3.41 % of 24692 | +0.97 | 3.05 | 2.85 |
| sfa3_stdc2 | +0.85 | -0.20 | -0.20 to +2.20 | -0.03 (+2.93) | 5.07 % of 23412 | +0.49 | 1.70 | 1.70 |


## Panels E and F (eig_heatmap, transient_gain): Numbers of panels E and F

Panel E: the non-normal margin omega(J_xx) - alpha(J_xx) in 1/s over the states the stage eig_heatmap sampled (`C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir\eig_heatmap\eig_heatmap_data.mat`).

| condition | states | 5 % | 25 % | median | 75 % | 95 % |
|---|---|---|---|---|---|---|
| no_adaptation | 80 | 65.3 | 71 | 74.8 | 78.3 | 81.4 |
| sfa1_std1 | 80 | 59.3 | 65.5 | 69.8 | 73 | 79.4 |
| sfa3_stdc2 | 80 | 49.2 | 53.6 | 57.3 | 60.6 | 64.7 |

Panel F: the gain of the active dendritic propagator, medians over the regular states of the stage transient_gain (`C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir\transient_gain\transient_gain_data.mat`; saved horizon 5 s).

| condition | direction | regular states | largest median gain in the first 2 s | median gain at 2 s |
|---|---|---|---|---|
| no_adaptation | P: excite E / inhibit I | 6 | 719 | 719 |
| no_adaptation | S: excite E / excite I | 6 | 84.4 | 84.4 |
| no_adaptation | W: worst case | 6 | 8.11e+03 | 8.11e+03 |
| sfa1_std1 | P: excite E / inhibit I | 6 | 6.54 | 3.61 |
| sfa1_std1 | S: excite E / excite I | 6 | 1 | 0.612 |
| sfa1_std1 | W: worst case | 6 | 22.7 | 18.2 |
| sfa3_stdc2 | P: excite E / inhibit I | 6 | 4.36 | 1.32 |
| sfa3_stdc2 | S: excite E / excite I | 6 | 1 | 0.138 |
| sfa3_stdc2 | W: worst case | 6 | 8.59 | 4.45 |


