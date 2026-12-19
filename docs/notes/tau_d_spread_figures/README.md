# Figure notes: what to consider when the tau_d spread is enabled

Tom, 2026-12-19: the figures and analyses are **not** changed because of
the tau_d spread results; whether the spread goes into the paper is not
decided. These notes record, figure by figure, where a figure drawn from a
run with `tau_d_spread > 0` represents something differently from what its
legend or the manuscript says, or where a number needs care. With the
spread off (every paper run so far), none of this applies: every figure
and every printed number is identical to before the spread was added
(checked 2026-12-19: the 15 drawable figures of the Rust fastmedium run,
drawn with the code before and after, same MATLAB session: 0 pixels and 0
printed numbers differ).

Sources: `../../../../FractionalReservoirRust/docs/TAU_D_SPREAD_DEFINITIONS.md`
(the definitions and their derivations, items 1 to 16) and
`.../FractionalReservoirRust/docs/TAU_D_SPREAD_RUN_2026-12-18.md` (a full
fastmedium run at spread 0.1 against the same run without it).

The spread applies only inside the paper's scope (item 1): the reference
network family (Figures 2 to 5, S4 to S8) and the memory networks
(Figure 6, S9). Figures 1, 7, S1, S2 (A), S3 and S10 keep one time
constant; their stages refuse a spread.

| Figure | Registry entry | Note | Kind of issue |
|---|---|---|---|
| 4 | `fig_main5_grouped` | `Figure_4.md` | a count that measures the spread, not structure; a nominal circle |
| 5 | `fig_main_transients_grouped` | `Figure_5.md` | a spike that becomes a band; nominal reference disk |
| 6, S9 | `fig_main7_grouped`, `fig_supp9_grouped` | `Figure_6_S9.md` | task constants at the nominal tau_d |
| S6 | `fig_supp_leading_grouped` | `S6.md` | the passive reference is no longer -1/tau_d |
| S7 | `fig_supp7_grouped` | `S7.md` | same count as Figure 4; mode rates scatter |
| S8 | `fig_supp6_grouped` | `S8.md` | loop gain and threshold definitions |
| Table S1, Methods | `write_manuscript_tables` | `Table_S1.md` | quantities printed at the nominal value |

Not listed: Figures 2, 3, S4, S5. With a spread their curves near
lambda_1 = 0 and their finite-time statistics move as another realization
would (a 10 % change of each neuron's time constant); nothing in them is
represented differently.
