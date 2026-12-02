# Supplementary figure: the leading direction

Supplementary figure on the leading direction (drawn by fig_supp_leading_grouped; run `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir`; conditions no_adaptation, sfa1_std1, sfa3_stdc2). (A) The leading Lyapunov exponent lambda_1 against the longest SFA time constant in the tau sweep (sfa3_stdc2): median line, interquartile band and gray binned counts; the lower y limit is -0.2 and the mean markers of the source figure are not drawn. (B) The share of the squared norm of the leading Lyapunov vector in the spike-frequency adaptation, depression and dendritic coordinates against the same time constant (the state coordinates have their own colours and markers). (C) For each condition, the share of the leading perturbation in the dendritic coordinates against lambda_1, one point per configuration of the joint sample (symmetric-logarithmic axis, linear within 0.05 1/s of zero); dashed: zero growth; the uncoupled rate is not drawn (it is in the table). Canvas 864 x 636 px (canvas_w of manuscript_style), type in points by role.

Data read:

- `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir\tau_sensitivity_tau_timescales_tau_a_EI_max_nLevs_11_nov_22_26_06_50`
- `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir\param_space_nLevs_4_nov_22_26_07_01`
- `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir\uncoupled_reference\uncoupled_reference_data.mat`

## Panel A, fig_sfa_EOC_allStd (first figure): lambda_1 against the longest SFA time constant, tau sweep: The median over repetitions at each level of the sweep. Read back from the axes drawn; x: Longest SFA time constant (s); y: Growth rate, \lambda_1 (s^{-1}).

| series | n | x | y |
|---|---|---|---|
| line 1 | 11 | 1, 3.9, 6.8, 9.7, 12.6, 15.5, 18.4, 21.3, 24.2, 27.1, 30 | -0.1574, -0.156, -0.1305, -0.09662, -0.07871, -0.06522, -0.05754, -0.05067, -0.04563, -0.04273, -0.03892 |


## Panel B, fig_sfa_EOC_allStd (second figure): leading-vector squared-norm fractions against the longest SFA time constant: The squared-norm fraction of the leading Lyapunov vector in each block of state variables. Read back from the axes drawn; x: Longest SFA time constant (s); y: Leading-vector squared-norm fraction.

| series | n | x | y |
|---|---|---|---|
| Spike-frequency
adaptation | 11 | 1, 3.9, 6.8, 9.7, 12.6, 15.5, 18.4, 21.3, 24.2, 27.1, 30 | 0.06407, 0.08416, 0.6118, 0.644, 0.7754, 0.7855, 0.6997, 0.7485, 0.7358, 0.7913, 0.8237 |
| Depression | 11 | 1, 3.9, 6.8, 9.7, 12.6, 15.5, 18.4, 21.3, 24.2, 27.1, 30 | 0.8043, 0.7199, 0.262, 0.2578, 0.1509, 0.1582, 0.1744, 0.1536, 0.1374, 0.1316, 0.132 |
| Dendritic state | 11 | 1, 3.9, 6.8, 9.7, 12.6, 15.5, 18.4, 21.3, 24.2, 27.1, 30 | 0.1316, 0.1988, 0.08346, 0.09488, 0.06061, 0.05623, 0.1259, 0.07215, 0.09446, 0.04536, 0.04671 |


## Panel C, fig_leading_direction: dendritic share of the leading perturbation against lambda_1, joint sample: What decays slowly: the dendritic share of the leading perturbation against the leading growth rate

Joint parameter-space sample: `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir\param_space_nLevs_4_nov_22_26_07_01`. One point per configuration that ran. Vertical: `lead_frac_x`, the share of the leading tangent vector's squared norm in the dendritic coordinates (the rest is in the adaptation and depression variables). Horizontal: the leading growth rate, on a symmetric-logarithmic axis (linear within 0.05 1/s of zero; |lambda_1| above 10 1/s drawn at 10). Dashed: zero growth. The uncoupled rate is not drawn (Tom, 2026-11-21); it is in the table.

Uncoupled reference: `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir\uncoupled_reference\uncoupled_reference_data.mat`. The same network with every recurrent weight scaled to [0.01 0.05] of the preset's (level_of_chaos), 8 repetitions (network seeds) per value, n = 500, T = [0, 20] s, Lyapunov window [10, 20] s, 500 Hz, sra1. The reference is the median at the first value.

| Condition | runs | median lambda_1 (1/s) | lambda_1 < 0 | median dendritic share | dendritic share < 0.1 | same, among lambda_1 < 0 | same, among lambda_1 > 0 | uncoupled lambda_1 (1/s): median [min, max], runs | at each gain | runs within 25% of it | runs with lambda_1 < 0 within 25% of it | drawn at the clip |
|---|---|---|---|---|---|---|---|---|---|---|---|---|
| No adaptation | 192 | -4.730 | 0.79 | 1.000 | 0.00 | 0.00 | 0.00 | -9.513 [-9.531, -9.448], 8 | 0.01: -9.513; 0.05: -7.579 | 0.37 | 0.47 | 0 |
| Single-timescale adaptation | 192 | -0.365 | 0.90 | 0.001 | 0.76 | 0.84 | 0.00 | -0.595 [-0.667, -0.503], 8 | 0.01: -0.595; 0.05: -0.583 | 0.10 | 0.11 | 0 |
| Multiple-timescale adaptation | 192 | -0.102 | 0.88 | 0.002 | 0.83 | 0.95 | 0.00 | -0.110 [-0.112, -0.108], 8 | 0.01: -0.110; 0.05: -0.109 | 0.85 | 0.98 | 0 |

Columns. **dendritic share < 0.1**: share of runs whose leading perturbation is less than 10% dendritic. **uncoupled lambda_1**: over the reference's repetitions at its lowest gain. **at each gain**: the median at every gain the stage ran, to show that the rate has stopped changing. **within 25%**: |lambda_1 - reference| below a quarter of |reference|.

## Caption sentence, to adapt

For each condition, the share of the leading perturbation that lies in the dendritic coordinates against the leading growth rate, one point per configuration of the joint sample (symmetric-logarithmic axis). Dashed: zero growth.


