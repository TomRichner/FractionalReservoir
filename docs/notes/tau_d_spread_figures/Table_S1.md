# Table S1 and the Methods (`write_manuscript_tables`) with a tau_d spread

With `tau_d_spread` given, the table writer prints the dendritic time
constant as "(nominal)", adds a spread row, and gives `sigma_x =
sigma_u / sqrt(2 tau_d)` at the nominal value with the per-neuron range (at
0.1: about 0.056 nominal, 0.048 to 0.066 across neurons) (item 13). Every
other place where a figure or the text prints tau_d prints the nominal
value (item 16); where a reader could take it for every neuron's, it should
say "nominal".

`make_all_paper_figures` does not yet pass `tau_d_spread` to
`fig_doc_tables`, so the tables drawn by the figure driver do not show the
spread row: pass it if a spread run is drawn for the paper.
