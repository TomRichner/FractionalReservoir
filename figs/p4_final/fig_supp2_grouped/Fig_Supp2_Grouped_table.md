# Supplementary Figure S2: numerical checks

Supplementary Figure S2, numerical checks (drawn by fig_supp2_grouped; run `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir`), one column per condition. (A) Step refinement of the solver: rms error of the fixed-step SRA1 solution reshot from a tight ode45 reference over 0.02 s, against the step, without noise (filled circles) and with the input noise (open squares), with the reference slopes: 2 (the pale band behind the noise-free data, which lie on it) and 1.5 (the lower bound of SRA1 with noise; the measured slopes are steeper, close to 2). (B) The leading exponent by two estimators on the reduced network: the local rate of Benettin's method (thick, the condition's colour) with the local lambda_1 of the QR method on top of it (thin, dark gray), and both accumulated values (horizontal lines: Benettin dashed, QR dotted). The y axis is zoomed and clips the first transient. (C) The analytic Jacobian against central finite differences at 15 sampled time points (snapshots) along the run: relative Frobenius error and mismatch of the leading eigenvalues. Without adaptation the reduced network settles to a fixed point, so its exponents equal -1/tau_d and its snapshots coincide. The numbers the source figures print in their titles and legends are in this table. Canvas 864 x 902 px (canvas_w of manuscript_style), type in points by role.

Data read:

- `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir\numerics_verification\numerics_verification_data.mat`
- `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir\numerics_verification\numerics_verification_data.mat`
- `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir\numerics_verification\numerics_verification_data.mat`

## Panel A, fig_numerics_verification, variant 'solver' (its bottom row): convergence of the reshooting error with the step: What the source figure writes on its panels (titles and legends, every row of the source):

- row 1, column 1: No adaptation; \lambda_1: ode45 +3.406, SRA1 +3.474; 6 trials: ode45 +2.98\pm0.67, SRA1 +3.09\pm0.69
  - legend: ode45, tol 1e-10; SRA1, 400 Hz
- row 1, column 2: Single-timescale adaptation; \lambda_1: ode45 +0.383, SRA1 +0.425; 6 trials: ode45 +0.33\pm0.14, SRA1 +0.37\pm0.19
- row 1, column 3: Multiple-timescale adaptation; \lambda_1: ode45 +0.055, SRA1 +0.056; 6 trials: ode45 +0.04\pm0.04, SRA1 +0.04\pm0.08
- row 2, column 1: SRA1 400 Hz reshot from ode45
  - legend: x (rms 3.1)
- row 2, column 2: SRA1 400 Hz reshot from ode45
  - legend: x (rms 0.41); a (rms 0.27); b (rms 0.56)
- row 2, column 3: SRA1 400 Hz reshot from ode45
  - legend: x (rms 0.31); a (rms 0.23); b (rms 0.64)
- row 3, column 1: convergence of the reshooting error
  - legend: noise-free, slope 2.01; slope 2 (RK2 drift); noise \sigma_u = 0.025, slope 1.98; slope 1.5 (SRA1 lower bound)
- row 3, column 2: convergence of the reshooting error
  - legend: noise-free, slope 2.00; slope 2 (RK2 drift); noise \sigma_u = 0.025, slope 1.89; slope 1.5 (SRA1 lower bound)
- row 3, column 3: convergence of the reshooting error
  - legend: noise-free, slope 2.00; slope 2 (RK2 drift); noise \sigma_u = 0.025, slope 1.90; slope 1.5 (SRA1 lower bound)

Column 1, No adaptation. Read back from the axes drawn; x: Step (s); y: RMS /Error/ over 0.02 s.

| series | n | x | y |
|---|---|---|---|
| slope 2 (RK2 drift) | 3 | 0.0025, 0.00125, 0.000625 | 3.644e-05, 9.11e-06, 2.277e-06 |
| noise-free | 3 | 0.0025, 0.00125, 0.000625 | 3.676e-05, 9.137e-06, 2.277e-06 |
| noise \sigma_u = 0.025 | 3 | 0.0025, 0.00125, 0.000625 | 3.921e-05, 1.004e-05, 2.521e-06 |
| slope 1.5 (SRA1 lower bound) | 3 | 0.0025, 0.00125, 0.000625 | 2.017e-05, 7.13e-06, 2.521e-06 |

Column 2, Single-timescale adaptation. Read back from the axes drawn; x: Step (s); y: .

| series | n | x | y |
|---|---|---|---|
| slope 2 (RK2 drift) | 3 | 0.0025, 0.00125, 0.000625 | 1.382e-06, 3.454e-07, 8.635e-08 |
| noise-free, slope 2.00 | 3 | 0.0025, 0.00125, 0.000625 | 1.386e-06, 3.458e-07, 8.635e-08 |
| noise \sigma_u = 0.025, slope 1.89 | 3 | 0.0025, 0.00125, 0.000625 | 1.09e-05, 2.859e-06, 7.887e-07 |
| slope 1.5 (SRA1 lower bound) | 3 | 0.0025, 0.00125, 0.000625 | 6.31e-06, 2.231e-06, 7.887e-07 |

Column 3, Multiple-timescale adaptation. Read back from the axes drawn; x: Step (s); y: .

| series | n | x | y |
|---|---|---|---|
| slope 2 (RK2 drift) | 3 | 0.0025, 0.00125, 0.000625 | 6.68e-07, 1.67e-07, 4.175e-08 |
| noise-free, slope 2.00 | 3 | 0.0025, 0.00125, 0.000625 | 6.713e-07, 1.673e-07, 4.175e-08 |
| noise \sigma_u = 0.025, slope 1.90 | 3 | 0.0025, 0.00125, 0.000625 | 6.585e-06, 1.732e-06, 4.722e-07 |
| slope 1.5 (SRA1 lower bound) | 3 | 0.0025, 0.00125, 0.000625 | 3.778e-06, 1.336e-06, 4.722e-07 |


## Panel B, fig_numerics_verification, variant 'lya_method' (its top row): local rates of Benettin's and the QR method: What the source figure writes on its panels (titles and legends, every row of the source):

- row 1, column 1: No adaptation; Benettin -9.9303   QR \lambda_1 -9.9303; 6 trials: /\Delta\lambda_1/ = 0.004\pm0.011
  - legend: Benettin local \lambda_1; Benettin \lambda_1; QR local \lambda_1; QR \lambda_1
- row 1, column 2: Single-timescale adaptation; Benettin -0.0474   QR \lambda_1 -0.0479; 6 trials: /\Delta\lambda_1/ = 0.013\pm0.028
- row 1, column 3: Multiple-timescale adaptation; Benettin -0.1551   QR \lambda_1 -0.1037; 6 trials: /\Delta\lambda_1/ = 0.025\pm0.018
- row 2, column 1: QR spectrum, 30 exponents of 30 states; /\Delta\lambda_1/ = 0.0000
  - legend: QR spectrum; QR \lambda_1; Benettin LLE
- row 2, column 2: QR spectrum, 120 exponents of 120 states; /\Delta\lambda_1/ = 0.0005
- row 2, column 3: QR spectrum, 240 exponents of 240 states; /\Delta\lambda_1/ = 0.0514

Drawn on y limits [-15 5] (no adaptation) and [-4 4] (the other columns): the first transient of the local rates is clipped. The table rows below give the whole range of each trace.

Column 1, No adaptation. Read back from the axes drawn; x: Time (s); y: Local growth rate (s^{-1}).

| series | n | x | y |
|---|---|---|---|
| Benettin local \lambda_1 | 1000 | -10 to 9.98 | median -9.899, range -9.95 to 19.94 |
| QR local \lambda_1 | 200 | -10 to 9.9 | median -9.899, range -9.95 to 9.484 |

Column 2, Single-timescale adaptation. Read back from the axes drawn; x: Time (s); y: .

| series | n | x | y |
|---|---|---|---|
| Benettin local \lambda_1 | 1000 | -10 to 9.98 | median 0.02198, range -5.929 to 8.379 |
| QR local \lambda_1 | 200 | -10 to 9.9 | median 0.03929, range -5.31 to 5.075 |

Column 3, Multiple-timescale adaptation. Read back from the axes drawn; x: Time (s); y: .

| series | n | x | y |
|---|---|---|---|
| Benettin local \lambda_1 | 1000 | -10 to 9.98 | median -0.1707, range -7.108 to 7.782 |
| QR local \lambda_1 | 200 | -10 to 9.9 | median -0.1574, range -5.782 to 5.218 |


## Panel C, fig_numerics_verification, variant 'jacobian': analytic Jacobian against central finite differences: What the source figure writes on its panels (titles and legends, every row of the source):

- row 1, column 1: No adaptation; 0 kink rows excluded, h = 1e-06
  - legend: relative Frobenius error; top-20 eigenvalue mismatch; threshold 1e-06
- row 1, column 2: Single-timescale adaptation; 0 kink rows excluded, h = 1e-06
  - legend: relative Frobenius error; top-20 eigenvalue mismatch; threshold 1e-06
- row 1, column 3: Multiple-timescale adaptation; 0 kink rows excluded, h = 1e-06
  - legend: relative Frobenius error; top-20 eigenvalue mismatch; threshold 1e-06

Every column on y limits 1e-12 to 1e-08; 0 point(s) fall outside them. The acceptance threshold the source draws (see the legends above) is not drawn here.

Column 1, No adaptation. Read back from the axes drawn; x: Snapshot; y: Error.

| series | n | x | y |
|---|---|---|---|
| relative Frobenius error | 15 | 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15 | 6.039e-11, 6.039e-11, 6.039e-11, 6.039e-11, 6.039e-11, 6.039e-11, 6.039e-11, 6.039e-11, 6.039e-11, 6.039e-11, 6.039e-11, 6.039e-11, 6.039e-11, 6.039e-11, 6.039e-11 |
| top-20 eigenvalue mismatch | 15 | 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15 | 1.398e-09, 1.398e-09, 1.398e-09, 1.398e-09, 1.398e-09, 1.398e-09, 1.398e-09, 1.398e-09, 1.398e-09, 1.398e-09, 1.398e-09, 1.398e-09, 1.398e-09, 1.398e-09, 1.398e-09 |

Column 2, Single-timescale adaptation. Read back from the axes drawn; x: Snapshot; y: .

| series | n | x | y |
|---|---|---|---|
| relative Frobenius error | 15 | 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15 | 4.254e-11, 4.107e-11, 4.174e-11, 4.041e-11, 3.917e-11, 3.535e-11, 4.14e-11, 4.32e-11, 4.221e-11, 4.099e-11, 4.32e-11, 3.972e-11, 3.952e-11, 4.596e-11, 4.283e-11 |
| top-20 eigenvalue mismatch | 15 | 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15 | 9.154e-11, 3.779e-10, 9.682e-11, 1.704e-10, 1.189e-10, 1.775e-10, 1.06e-10, 2.827e-10, 1.438e-10, 2.256e-10, 3.001e-10, 2.99e-10, 2.703e-10, 1.96e-10, 2.871e-10 |

Column 3, Multiple-timescale adaptation. Read back from the axes drawn; x: Snapshot; y: .

| series | n | x | y |
|---|---|---|---|
| relative Frobenius error | 15 | 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15 | 4.691e-11, 4.978e-11, 4.975e-11, 4.329e-11, 4.778e-11, 4.742e-11, 4.337e-11, 4.762e-11, 4.356e-11, 4.759e-11, 4.636e-11, 4.508e-11, 5.015e-11, 4.716e-11, 4.343e-11 |
| top-20 eigenvalue mismatch | 15 | 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15 | 3.958e-11, 7.674e-12, 4.067e-12, 1.58e-10, 4.87e-12, 4.372e-12, 2.025e-10, 3.678e-12, 3.27e-12, 6.159e-12, 3.83e-12, 3.122e-12, 3.233e-12, 4.286e-12, 4.209e-12 |


## For the caption (Tom's review of 2026-11-22, S2 notes 1 and 9): - (A) The order of the solver with noise is at least 1.5 (what SRA1 guarantees for additive noise, the lower bound drawn) and close to 2 over the steps tested, where the error of the drift (order 2) dominates. The measured slopes are in the legends listed under Panel A.
- (B, C) Without adaptation this small network (the reduced network of the checks) settles to a fixed point, so its exponents equal -1/tau_d and the sampled time points coincide: the errors of (C) are the same at every snapshot of that column. This is expected.
- (B) (Tom, 2026-11-23) Both estimators start from the same perturbation vector. A local growth rate belongs to its vector until the vector has aligned with the leading direction, which takes about 1/(lambda_1 - lambda_2); for the nearly equal leading exponents of the multiple-timescale network that is far longer than the window shown, so the local rates are those of this one vector, and the accumulated values are the check of the exponent.


