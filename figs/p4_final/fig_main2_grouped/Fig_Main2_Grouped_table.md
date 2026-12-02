# Figure 2: the illustrative pulse run

| Setting | Value |
|---|---|
| Preset | `celltype_pairs_sfaEI_Sc0p2sig0p1_tauSpread0p25_stdSpread0p25_noStim_noise0p025_chainStd_4cond_mu7chain` |
| Uniform input step | amplitude 0.5, on over [6.667, 13.33] s, to every neuron |
| Wiener noise sigma_u | 0.0125 (saved with the run) |
| Seeds (network, noise derived) | [1 2] |
| Simulated / shown | [-15, 20] s / [0, 20] s |
| Integration rate | 500 Hz |
| Integrator | sra1 |
| lambda_1 | top-K (K = 15), lya_dt 0.05 s, accumulated over [0, 20] s after 10 s of alignment |

| Condition | lambda_1 over the window (s^-1) |
|---|---|
| no_adaptation | +3.109 |
| sfa1_std1 | -0.205 |
| sfa3_stdc2 | -0.099 |
