# Fig_Supp3_Connectivity_Gallery

Source: `C:\Users\m218089\Desktop\github_repos\FractionalReservoir\data\mu7chain_AC_fastmedium_p4dir\concept_examples\concept_examples.mat` (stage concept_examples: the gallery, structure only, and the examples, which were also run). Preset `celltype_pairs_sfaEI_Sc0p2sig0p1_tauSpread0p25_stdSpread0p25_noStim_noise0p025_chainStd_4cond_mu7chain`, condition `no_adaptation`.

Top of each tile: a 30 x 30 piece of the weights (submatrix on half E, half I neurons, image seed 1) as the balanced matrix of the network's own draw (color range +-0.69, every tile) plus the matrix the structure added (from the construction; color range +- the "Added range" column, per tile). A tile with nothing added shows the matrix alone. Bottom: the eigenvalues of J = (-I + W)/tau_d with every gain 1 (1/s); gray circle radius R/tau_d about -1/tau_d; dots gray left of the stability boundary, black right of it; larger and green: an outlier far to the right (farther from the center than R/tau_d + 12.9 1/s and right of the bulk's edge). Window Re [-183.95, 117.24], Im [-80.4349, 80.4349] 1/s in every tile.

| Structure | Network | Level of chaos | Weight seed | R/tau_d (1/s) | Eigenvalues clear of the bulk (1/s) | Added mode (1/s) | Block means x n_pre: K (EE, EI, IE, II) | Added | Shift of each connection (EE, EI, IE, II) | Added range on the piece | Largest added entry (network) |
|---|---|---|---|---|---|---|---|---|---|---|---|
| Reference, gain 0.15 | `reference` (reference) | 0.15 | [7 8] | 7.20 | none |  | 3.93, -3.90, 3.92, -3.90 | none | 0.0000, 0.0000, 0.0000, 0.0000 | 0 | 0 |
| Reference | `reference` (reference) | 1 | [7 8] | 47.99 | none |  | 26.20, -26.02, 26.13, -25.98 | none | 0.0000, 0.0000, 0.0000, 0.0000 | 0 | 0 |
| E-to-E × 1.5 | `EEx1p5` (E-to-E \times 1.5) | 1 | [7 8] | 56.35 | 252.3+0.0i, -141.1+0.0i |  | 39.29, -26.02, 26.13, -25.98 | blockmean | 0.2609, 0.0000, 0.0000, 0.0000 | 0.2609 | 0.2609 |
| Strong rotating mode | `lrA2p5W1p0` (rank two, (2.5 \pm 1i) R) | 1 | [7 8] | 48.69 | 110.8-48.3i | 110.0+48.0i | 26.29, -25.97, 26.19, -25.95 | lowrank | 0.0000, 0.0000, 0.0000, 0.0000 | 0.1071 | 0.2904 |
| I-to-E down | `EIx0p9` (I-to-E \times 0.9) | 1 | [7 8] | 46.84 | -96.0+0.0i, 73.2+0.0i |  | 26.20, -23.42, 26.13, -25.98 | blockmean | 0.0000, 0.0522, 0.0000, 0.0000 | 0.05217 | 0.05217 |
| I-to-I up | `IIx1p25` (I-to-I \times 1.25) | 1 | [7 8] | 51.45 | -177.5+0.0i, 92.9+0.0i |  | 26.20, -26.02, 26.13, -32.48 | blockmean | 0.0000, 0.0000, 0.0000, -0.1304 | 0.1304 | 0.1304 |
| E-I loop | `EEx1p6-EIx1p33-IEx1p33` (E-to-E \times 1.6, I-to-E \times 1.33, E-to-I \times 1.33) | 1 | [7 8] | 64.56 | 71.5-74.0i |  | 41.91, -34.61, 34.75, -25.98 | blockmean | 0.3130, -0.1722, 0.1722, 0.0000 | 0.313 | 0.313 |
| Local outlier | `reference` (reference) | 1 | [27 28] | 48.04 | 53.9+0.0i |  | 26.08, -26.05, 26.18, -26.28 | none | 0.0000, 0.0000, 0.0000, 0.0000 | 0 | 0 |
| Real low-rank mode | `lrA1p5W0p0` (rank one, 1.5 R) | 1 | [7 8] | 48.09 | 57.4+0.0i | 62.0+0.0i | 26.21, -26.01, 26.13, -25.98 | lowrank | 0.0000, 0.0000, 0.0000, 0.0000 | 0.0572 | 0.1365 |
| Rotating low-rank mode | `lrA1p4W1p0` (rank two, (1.4 \pm 1i) R) | 1 | [7 8] | 48.28 | 57.9-49.0i | 57.2+48.0i | 26.25, -25.99, 26.16, -25.97 | lowrank | 0.0000, 0.0000, 0.0000, 0.0000 | 0.06948 | 0.1811 |

Only the upper half-plane member of a conjugate pair is listed. K is (post, pre), the structural mean matrix of ospec_weight_stats (realized block mean, zeros included, times the presynaptic count). Added: "blockmean" is the change of the block means applied to every existing connection of the block (the sparsity mask and the random part are the same draw as the balanced matrix); "lowrank" is the added term U G U' (dense, every pair); "none": nothing was put in (the local outlier is a draw of the balanced ensemble, chosen because it has an outlier). The shift is (post, pre): EI is I-to-E.

## The unadapted runs (traces under the spectra)

Under the spectrum of each network that the stage ran: the dendritic potential x_i of the first 4 E (red) and the first 4 I (blue) neurons of the network WITHOUT ADAPTATION (condition `no_adaptation`: no spike-frequency adaptation, no depression or facilitation), t in [0, 6] s of a 12 s run from the class's initial state with the preset's noise (the class's sra1 integrator at 500 Hz, sampled every 0.01 s), with every gain 1 unless the title gives another. One y range for the networks whose traces fit within 1.5 times the median span, a range of its own for one that does not; the time scale bar is 2 s. The weights are drawn with the weight seeds below (rng_seeds; the noise from the class's default noise seed, which follows rng_seeds), the same seeds as the tile's matrix and spectrum. The gallery is structure only, so a run is shown on the gallery tile of the same network (same name, weight seed, level of chaos and eigenvalues); the stage's other examples have tiles of their own, drawn as the rest: "Reference, gain 0.15" is the reference matrix times 0.15 and "Strong rotating mode" the reference plus a rank-two term placed at (2.5 +- 1i) R (the gallery's rotating mode is at (1.4 +- 1i) R).

| Tile | Example | Network | Level of chaos | Weight seed | Neurons shown (index) | y range | Mean rate E | Mean rate I | At the floor | At the ceiling | SD of x | lambda_1 (1/s) | over (s) |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| Reference, gain 0.15 | decay | `reference` | 0.15 | [7 8] | [1 2 3 4 251 252 253 254] | [-10, 10] | 0.289 | 0.304 | 0.11 | 0.01 | 0.065 | -3.75 | [4, 12] |
| Reference | irregular | `reference` | 1 | [7 8] | [1 2 3 4 251 252 253 254] | [-10, 10] | 0.541 | 0.533 | 0.40 | 0.47 | 0.724 | +2.01 | [4, 12] |
| E-to-E × 1.5 | runaway | `EEx1p5` | 1 | [7 8] | [1 2 3 4 251 252 253 254] | [-5, 35] | 1.000 | 0.844 | 0.06 | 0.90 | 0.068 | -5.56 | [4, 12] |
| Strong rotating mode | oscillation | `lrA2p5W1p0` | 1 | [7 8] | [1 2 3 4 251 252 253 254] | [-10, 10] | 0.505 | 0.499 | 0.45 | 0.46 | 3.683 | -0.04 | [4, 12] |

Means, floor and ceiling fractions (rate below 1e-6 or above 1 - 1e-6, over neurons and samples) and the SD of x (per neuron over time, averaged) are over the second half of the run. lambda_1: the class's Benettin estimate.
