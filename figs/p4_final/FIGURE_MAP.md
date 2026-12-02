# figs/p4_final: which file is which manuscript figure

Final redraw of Plan 4, pass 2 (FD-059), 2026-12-01, branch `p4-final`
(commit e3307440: the directional input switches as the mu7chain bundles' default).
The PNGs and .md files of the 7 main and 10 supplementary figures are force-added to git (figs/ is
gitignored), Figure 7 excepted here: it holds patient recordings and goes to the manuscript repository only (Tom, 2026-12-01).

Drawn with `make_all_paper_figures(mu7chain_AC_config('fastmedium', '3cond'))`
(run_dir and fig_root set; every grouped entry's `source_fig_root` pointed at this
folder), 91 of 91 entries, and `ied_stim_figures(ied_stim_config('production', ...))`
into `IED_stim/`, 8 of 8 entries.

Data:

- **OV** = `data/mu7chain_AC_fastmedium_p4dir`, overlay stages rerun in pass 2:
  `local_lyapunov` (directional switches: steps 3, 5, 7 push-pull, shared, worst
  case), `switch_boundary` (on that run), `representative_dynamics` and
  `single_neuron` (Figure 2's step 0.5 and sigma_u 0.0125).
- **ORIG** = the original run `data/mu7chain_AC_fastmedium`, through the overlay's
  junctions (or, for the 1-D sweeps, tau sweep and joint sample, real copies of it).
- **IED** = `data/IED_model/ied_stim_production` (blocks, summary, burst_mode,
  network_mode); clinical panels from ied_stim_config's default folder
  (`cscs_stim_stability/results/manuscript_stim/tica_awake_best_fig8_drawn_only`).

Main figures are numbered as in Plan 4's new order; supplementary figures by their
embed order in `Manuscript7.md` (labels `supFig:*`).

| Manuscript | Label | Registry entry folder | File | Drawn from |
|---|---|---|---|---|
| Figure 1 | fig:intro | `fig_main_roadmap_grouped/` | `Fig_Main_Roadmap.png` | OV `concept_examples` (panel A: rerun with the kicked run, the earlier fields unchanged to the bit; figure redrawn after the final pass from branch p4-fig1b); B to D schematic |
| Figure 2 | fig:adaptation_network | `fig_main2_grouped/` | `Fig_Main2_Grouped.png` | OV `representative_dynamics` |
| Figure 3 | fig:sensitivity_lle_medians | `fig_main4_grouped/` | `Fig_Main4_Grouped.png` | ORIG 1-D sensitivity sweeps and joint sample (copies) |
| Figure 4 | fig:mechanism | `fig_main5_grouped/` | `Fig_Main5_Grouped.png` | ORIG `outlier_spectra` |
| Figure 5 | merged transients | `fig_main_transients_grouped/` | `Fig_Main_Transients_Grouped.png` | OV `local_lyapunov`, `switch_boundary` (A to D); ORIG `eig_heatmap`, `transient_gain` (E, F) |
| Figure 6 | fig:memory_capacity | `fig_main7_grouped/` | `Fig_Main7_Grouped.png` | ORIG `memory_capacity`, `mc_example`, `mc_gain_sweep_selfcoupling`, `mc_gain_sweep_noise1d_wiener` |
| Figure 7 | fig:stim | `IED_stim/Fig_Main8_Stim/` | `Fig_Main8_Stim.png` | clinical panels (A to C); IED blocks (D to F); IED `burst_mode` (G, H) |
| S1 | supFig:connectivity_gallery | `fig_supp3_grouped/` | `Fig_Supp3_Connectivity_Gallery.png` | ORIG `concept_examples` |
| S2 | supFig:single_neuron | `fig_supp1_grouped/` | `Fig_Supp1_Grouped.png` | OV `single_neuron` (A); the preset's route models (B) |
| S3 | supFig:numerics | `fig_supp2_grouped/` | `Fig_Supp2_Grouped.png` | ORIG stages only (`numerics_verification` and others; see its provenance file) |
| S4 | supFig:joint_sample | `fig_supp5_grouped/` | `Fig_Supp5_Grouped.png` | ORIG joint sample and 1-D sweeps (copies) |
| S5 | supFig:eig_density_freq | `fig_supp6_grouped/` | `Fig_Supp6_Grouped.png` | ORIG `eigenvalue_density`, `frequency_response` |
| S6 | supFig:sensitivity_sweeps | `fig_supp4_grouped/` | `Fig_Supp4_Grouped.png` | ORIG 1-D sensitivity sweeps (copies) |
| S7 | supFig:leading_direction | `fig_supp_leading_grouped/` | `Fig_Supp_Leading_Grouped.png` | ORIG tau sweep (copy) |
| S8 | supFig:outlier_full | `fig_supp7_grouped/` | `Fig_Supp7_Grouped.png` | ORIG `outlier_spectra`, `outlier_structures` |
| S9 | supFig:mc_details | `fig_supp9_grouped/` | `Fig_Supp9_Grouped.png` | ORIG memory stages, tau sweep, `mc_gain_sweep_selfcoupling` |
| S10 | supFig:stim_details | `IED_stim/fig_supp10_grouped/` | `Fig_Supp10_Grouped.png` | IED `summary.mat`, `burst_mode` |

The data each composite actually read are listed in its own `<tag>_provenance.md`
or `<tag>_table.md` in the same folder. Only Figure 2, Figure 5 (A to D), S2 (A)
and the appendix entries `fig_main3_grouped*`, `fig_local_lyapunov`,
`fig_eig_heatmap_switch` and `fig_eig_real_histogram_switch` read the overlay's
rerun stages; every other figure reads the original run.

`Manuscript7.md` still embeds the eight-figure set (old Main 1, 3 and 6 included);
those old composites are here too, in their own folders, as appendix entries.
