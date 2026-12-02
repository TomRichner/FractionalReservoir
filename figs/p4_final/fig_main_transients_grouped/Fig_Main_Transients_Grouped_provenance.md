# Merged transients figure

Run: `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir`

- Source: `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir\local_lyapunov\local_lyapunov_spectra.mat`
- Source: `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir\local_lyapunov\local_lyapunov_data.mat`
- Source: `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir\eig_heatmap\eig_heatmap_data.mat`
- Source: `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir\transient_gain\transient_gain_data.mat`
- Source: `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir\switch_boundary\switch_boundary_data.mat`

Paper layout, without the lambda_1 row (show_lambda_row false, the default since FD-031). Switching data: top-K QR, K=150 tracked directions; accumulation [0,40] s; saved segment-start timestamps retained. Settings are read from the completed saved analysis.

Rows, top to bottom: (A) input, 24 fixed actual neurons (12 evenly spaced E and 12 I), identical indices across conditions; (B) expansive transients: sum(max(saved local QR rates,0),2)/log(2), the positive local growth summed over the K = 150 tracked QR directions, in bits/s; a lower bound when more than K directions expand; it is not a measurement of KS entropy or information transmission; the small label in each (B) panel is the accumulated leading Lyapunov exponent lambda_1 at the end of the accumulation window (the value the removed row printed); (C) eigenvalue density heat map. Eigenvalue and switching stages are separate examples.

Columns, left to right: no_adaptation, sfa1_std1, sfa3_stdc2 (titled and coloured by condition name; heat-map tiles taken by condition).

spectra_source local_lyapunov (FD-034): the heat map and its Ritz values are NOT a separate example. They are taken at states of the switching run of the expansion row, and the Ritz values come from the top-150 pass whose positive local rates that row sums. That pass: alignment over [-10, 0] s, accumulation over [0, 40] s.

Row (D): for each condition, the real parts of the eigenvalues of the Jacobian at the sampled states of row (C), as a histogram (bars: eigenvalues per snapshot in each bin of (C)'s real axis, logarithmic count axis), drawn over [-11, 3] s^-1. Dashed: zero. Eigenvalues right of zero per snapshot against the expectation of a uniform disk (the network's n eigenvalues, centered at -1/tau_d, its radius the random-matrix radius of the connectivity times the root-mean-square frozen gain at those snapshots): no_adaptation 8.55 against 67.45; sfa1_std1 3.05 against 42.80; sfa3_stdc2 1.70 against 8.93 (the table's last column; its other columns give the disk and the rest).

