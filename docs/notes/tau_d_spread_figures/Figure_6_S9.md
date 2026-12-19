# Figure 6 (`fig_main7_grouped`) and S9 (`fig_supp9_grouped`) with a tau_d spread

The memory task's constants stay at the **nominal tau_d** (item 14): the
hold of the sample-and-hold input (3 tau_d), the band-limited input's
cutoff `1/(2 pi tau_d)`, and the post hoc filter of the release readout. The
input noise is per neuron (`sigma_u / tau_i`). The Methods should say
"nominal" where they give these.

The numbers move as other realizations: memory capacity per trial and the
gain maps' cells near the edge of chaos (median relative change 6 %),
S9 A's R^2 at long delays (3.0 s: 0.15 -> 0.21). `mc_gain_sweep` records
the spread only in each job's `model_args`; the per-neuron values are not
saved there (they follow from the seeds).
