# Main group 2

Run: `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir`

- Source: `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir\representative_dynamics\representative_dynamics_data.mat`

Native saved representative trajectories; neuron identity and E/I palettes preserved across state rows.

Time shown: 0 to 20 s; the scale bar under row (G) is 5 s.

Numeric rendering draws the first 30 percent of the saved neurons of each type (round(0.3*25): 25 saved -> 8 displayed; Tom, 2026-11-22: about 60 percent of the 13 drawn before), the same indices in every state row, in the model's own E/I palettes (excitatory_colormap / inhibitory_colormap, the colours SRNNModel2.plot uses). Row (A) is the uniform input step. Row (G): the local rate is low-pass filtered at 2 Hz (2nd-order Butterworth, zero phase) for display only and drawn in a lighter tint of the column's condition color; the finite-time (accumulated) lambda_1 is unfiltered, in the condition color. The E/I key is one line at the top right of row (B) of the last column, inside the axes. The green dashed 0.5-point zero reference and the y labels (words in the figure typeface, symbols in italics) apply to both sources. Y ticks: 0 and 1 on the unit axes, 0 and the step 0.5 on the input row (limits 0 to 0.7, 1.4 times the step); tick labels on the left column only, except row (G), where no adaptation is on plus or minus 5 and the adapting conditions are on plus or minus 1 with their own tick labels (the local rate is clipped there).

Columns, left to right: no_adaptation, sfa1_std1, sfa3_stdc2 (titled and coloured by condition name).

Row (F), Synaptic depression: b1, the first depression variable (available resources, 0 to 1) of each neuron's first outgoing route, field `b1` of the saved results, for every condition: the only b of a one-variable route, the releasable pool of a chained route, the first factor of a product route. Not the route's depression factor `std`. Blank where the condition has no depression.

