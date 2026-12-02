# Supplementary Figure S1: one neuron, and depression with one pool against a reserve

Supplementary Figure S1, one neuron (drawn by fig_supp1_grouped; run `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir`, preset `celltype_pairs_sfaEI_Sc0p2sig0p1_tauSpread0p25_stdSpread0p25_noStim_noise0p025_chainStd_4cond_mu7chain`). (A) One unconnected neuron driven by a pulse of input, with no adaptation, with SFA alone (one timescale) and with depression alone (one pool): rows input u, raw rate r, synaptic output. SFA lowers the firing rate; depression leaves the rate and lowers the synaptic output. Within a row the three columns share one y axis that starts at 0. The two single mechanisms are not conditions of the paper and have colours of their own, named by the column titles: SFA alone purple [0.56 0.27 0.68], depression alone bluish green [0 0.62 0.45]. (B) Depression with one pool (single-timescale condition) and with a reserve pool behind it (the chain, multiple-timescale condition) through three steps of the rate: the depression factor (above) and the synaptic output (below); gray: the rate; dotted: the steady state of each step; dashed: the reserve. Canvas 864 x 848 px (canvas_w of manuscript_style), type in points by role.

Data read:

- `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir\single_neuron\single_neuron_data.mat`
- `preset: celltype_pairs_sfaEI_Sc0p2sig0p1_tauSpread0p25_stdSpread0p25_noStim_noise0p025_chainStd_4cond_mu7chain`

## Panel A, row 1, column 1 (fig_single_neuron_revised): input u, no_adaptation; y axis 0 to 0.56, shared by the row. Read back from the axes drawn; x: ; y: Input u.

| series | n | x | y |
|---|---|---|---|
| line 1 | 8751 | -15 to 20 | median 0, range 0 to 0.5 |


## Panel A, row 1, column 2 (fig_single_neuron_revised): input u, sfa1_std0; y axis 0 to 0.56, shared by the row. Read back from the axes drawn; x: ; y: .

| series | n | x | y |
|---|---|---|---|
| line 1 | 8751 | -15 to 20 | median 0, range 0 to 0.5 |


## Panel A, row 1, column 3 (fig_single_neuron_revised): input u, sfa0_std1; y axis 0 to 0.56, shared by the row. Read back from the axes drawn; x: ; y: .

| series | n | x | y |
|---|---|---|---|
| line 1 | 8751 | -15 to 20 | median 0, range 0 to 0.5 |


## Panel A, row 2, column 1 (fig_single_neuron_revised): raw rate r, no_adaptation; y axis 0 to 0.896, shared by the row. Read back from the axes drawn; x: ; y: Raw rate r.

| series | n | x | y |
|---|---|---|---|
| line 1 | 8751 | -15 to 20 | median 0.3, range 0.3 to 0.8 |


## Panel A, row 2, column 2 (fig_single_neuron_revised): raw rate r, sfa1_std0; y axis 0 to 0.896, shared by the row. Read back from the axes drawn; x: ; y: .

| series | n | x | y |
|---|---|---|---|
| line 1 | 8751 | -15 to 20 | median 0.2, range 0.1679 to 0.5654 |


## Panel A, row 2, column 3 (fig_single_neuron_revised): raw rate r, sfa0_std1; y axis 0 to 0.896, shared by the row. Read back from the axes drawn; x: ; y: .

| series | n | x | y |
|---|---|---|---|
| line 1 | 8751 | -15 to 20 | median 0.3, range 0.3 to 0.8 |


## Panel A, row 3, column 1 (fig_single_neuron_revised): synaptic output, no_adaptation; y axis 0 to 0.896, shared by the row. Read back from the axes drawn; x: Time (s); y: Synaptic output.

| series | n | x | y |
|---|---|---|---|
| line 1 | 8751 | -15 to 20 | median 0.3, range 0.3 to 0.8 |


## Panel A, row 3, column 2 (fig_single_neuron_revised): synaptic output, sfa1_std0; y axis 0 to 0.896, shared by the row. Read back from the axes drawn; x: Time (s); y: .

| series | n | x | y |
|---|---|---|---|
| line 1 | 8751 | -15 to 20 | median 0.2, range 0.1679 to 0.5654 |


## Panel A, row 3, column 3 (fig_single_neuron_revised): synaptic output, sfa0_std1; y axis 0 to 0.896, shared by the row. Read back from the axes drawn; x: Time (s); y: .

| series | n | x | y |
|---|---|---|---|
| line 1 | 8751 | -15 to 20 | median 0.08824, range 0.05805 to 0.3 |


## Panel B, plot 1 (fig_STD_steady_state): Depression factor through three steps of the rate. Read back from the axes drawn; x: ; y: Depression factor.

| series | n | x | y |
|---|---|---|---|
| Rate r(t) | 65000 | 0.001 to 65 | median 0, range 0 to 1 |
| line 2 | 2 | 5, 10 | 0.2, 0.2 |
| line 3 | 2 | 25, 30 | 0.1056, 0.1056 |
| line 4 | 2 | 45, 50 | 0.05418, 0.05418 |
| Reserve b_2 (chain) | 65000 | 0.001 to 65 | median 0.7561, range 0.5128 to 1 |
| Multiple-timescale
adaptation | 65000 | 0.001 to 65 | median 0.8546, range 0.06212 to 1 |
| line 7 | 2 | 5, 10 | 0.3333, 0.3333 |
| line 8 | 2 | 25, 30 | 0.2, 0.2 |
| line 9 | 2 | 45, 50 | 0.1111, 0.1111 |
| Single-timescale
adaptation | 65000 | 0.001 to 65 | median 0.9583, range 0.1111 to 1 |


## Panel B, plot 2 (fig_STD_steady_state): Synaptic output through the same steps. Read back from the axes drawn; x: Time (s); y: Synaptic output \theta = r F.

| series | n | x | y |
|---|---|---|---|
| line 1 | 65000 | 0.001 to 65 | median 0, range 0 to 1 |
| line 2 | 2 | 5, 10 | 0.05, 0.05 |
| line 3 | 2 | 25, 30 | 0.05279, 0.05279 |
| line 4 | 2 | 45, 50 | 0.05418, 0.05418 |
| line 5 | 65000 | 0.001 to 65 | median 0, range 0 to 0.9924 |
| line 6 | 2 | 5, 10 | 0.08333, 0.08333 |
| line 7 | 2 | 25, 30 | 0.1, 0.1 |
| line 8 | 2 | 45, 50 | 0.1111, 0.1111 |
| line 9 | 65000 | 0.001 to 65 | median 0, range 0 to 0.9956 |


## Panel B, its key: - Single-timescale adaptation
- Multiple-timescale adaptation
- Reserve b_2 (chain)
- Rate r(t)
- Steady state


