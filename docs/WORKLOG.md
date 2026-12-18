# Work log: sessions toward the final draft

One entry per working session, **newest first**. Started 2026-11-10.

## How this file is used

- **Read the top entry before starting.** It says where the last session
  stopped and what it left unverified. Then read `docs/ISSUES.md` for what is
  open.
- **Add an entry when a session ends** (or at a natural stopping point in a
  long one). Insert it directly below this section.
- **Keep entries short.** An entry is a pointer to commits and a statement of
  state, not a narrative. Reasoning and wrong turns go in the commit
  messages, which remain the record; link to them.
- **Say what was verified and how**, and separately what was not. "Ran X, got
  Y" and "did not run Z" are both required. A later session should be able
  to tell from the entry alone what it can rely on.
- **Do not edit old entries**, except to add a dated correction line under
  one that turned out to be wrong.

Entry template:

```
## YYYY-MM-DD HH:MM (session <id>)

**Issues touched:** FD-00x (status before -> after), ...
**Commits:** <hash> <subject>; ... (repo if not this one)
**Done:** ...
**Verified:** ... (what was run, what it showed)
**Not verified / known gaps:** ...
**Raised, not acted on:** ... (defects or ideas for Tom to decide)
**Next:** ...
```

## 2026-12-17 22:30 (the Rust and MATLAB split decided; handoff to the Mac mini)

**Issues touched:** none.
**Commits:** this entry.
**Done:** Tom decided how the paper pipeline is split: every analysis stage runs in Rust (`../FractionalReservoirRust`), every figure is drawn by the existing figure code here, and an importer in this repository turns each Rust stage file into the `.mat` the MATLAB stage would have written. New analyses are still written in MATLAB first and then ported. A `tau_d` spread of 0.1 goes into a later run. The work moves to the Mac mini (Modal). The record, with what the crate lacks for the current 17 figures, is `docs/handoff_2026-12-17_rust_stages_matlab_figures.md` in the Rust repository.
**Verified:** nothing was built.
**Next:** the Mac mini writes the plan and shows it to Tom.

## 2026-12-17 21:30 (the `tau-d-per-neuron` merge tests on the work PC; worker matlab-opus-4)

**Issues touched:** none.
**Commits:** this entry and the status of `docs/handoff_2026-12-17_tau_d_merge_tests.md`. No code change was needed.
**Done:** the handoff note's steps 1 to 4 on `main` at `4ae7f8f` (clean tree, R2026a, `pool_set(12)`); step 5 started and stopped at Tom's request.
**Verified:** (1) `test_regression_rapid`, `_rapid_chain`, `_rapid_release`: 3 of 3 pass, byte-exact, no differences in 994, 1,791 and 1,057 leaves (81, 85, 45 s). (2) `test_regression_stages` with 12 workers: pass, 1,246 leaves, no differences, 60 leaves ignored by the reference's own ignore list (2 patterns), nothing ignored by hand (206 s). (3) `test_release_noise_model`: pass (33 s). (4) `run_all_tests('quick')`: 112 of 112 pass (1,955 s). So the merge moved nothing the byte-exact references see. Logs: `data/tau_d_merge_tests/` (local).
**Not verified / known gaps:** **the essential pipeline end to end on the merged code.** `mu7chain_run('essential')` ran 18:57 to 21:27 and was stopped by Tom's decision during `transient_gain` (stage 2 of 12 after the sweeps); sweeps (all jobs ok) and `eig_heatmap` had finished with no error, figures were not reached. Reason (Tom): it is the pipeline smoke check, not a regression tier, and essential mode has grown to several hours (it now runs `transient_gain` and the spectral stages). It was stopped by killing the worker's own MATLAB and its pool, since the MCP call could not be interrupted. Partial output: `data/mu7chain_essential_partial_2026-12-17_stopped/` (marker `data/tau_d_merge_tests/essential_stopped.txt`); the complete earlier run is back in `data/mu7chain_essential` and `figs/mu7chain_essential_4cond`. Lowest free memory sampled: 15.3 GB.
**Raised, not acted on:** in that run the joint param-space batch 1 took 19.5 min against 7.6 min on 2026-11-12 (same seed, same 100 jobs), and the 1-D sweeps about 1.6x longer; not investigated (stages were added since, and machine load is unknown), but worth a timing comparison at `pre-tau-d-merge` if speed matters.
**Next:** the lead reviews and pushes; whoever wants the essential check plans several hours for it.

## 2026-12-17 14:00 (`tau-d-per-neuron` merged into `main`; Mac mini)

**Issues touched:** none.
**Commits:** `492b6af` (main into the branch), the merge into `main`, and this entry with the handoff note. `main` before the merge is tagged `pre-tau-d-merge` (`b6b46f5`).
**Done:** the branch is in `main`, with the per-neuron `tau_d` off by default. The only conflict was this file.
**Verified** (Mac mini, R2026b, `pool_set(0)`, code of `492b6af`): `regression_local_baseline('check', ...)` 3,950 leaves identical to the outputs kept from `5d7127e`; the paper preset's `sfa3_stdc2` network has no spread and a scalar `tau_d` of 0.1; the three `tau_d` test files pass. Quick suite (finished after the merge was pushed): 112 tests, 108 pass; the four that do not are the four that did not before the merge on this machine, the byte-exact `test_regression_rapid`, `_rapid_chain` and `_rapid_release` (283, 429 and 422 differing rows, the same counts as on `main` and on the branch on 2026-12-09) and `test_release_noise_model`. Log: `/Volumes/Data/local_data/FractionalReservoir/tau_d_reference/merge_checks_2026-12-17/` on the Mac mini.
**Not verified / known gaps:** **The byte-exact and stages tiers and the paper run have not been run on the merged code**: they need the work PC. `docs/handoff_2026-12-17_tau_d_merge_tests.md` says which and how.
**Next:** Tom runs the handoff note's tests on the work PC.

## 2026-12-09 17:45 (a per-neuron dendritic time constant in `SRNNCellTypePairs`; worker for the lead of `post-train-ephys`, branch `tau-d-per-neuron`, MacBook)

**Issues touched:** none (no issue opened; the plan is `../post-train-ephys/docs/worklog/2026-12-09-matlab-tau-d-per-neuron-plan.md`, approved by Tom 2026-12-09).
**Commits:** on `tau-d-per-neuron` (worktree `../FractionalReservoir-taud`, pushed, NOT merged): `0ac9e91` `regression_local_baseline`; `8704303` the design note; `ea000aa` the feature; `e1b8917`, `ab6f872` the tests; `b136903` mutation checks and coverage; `b0a1c42` the reference dataset; and the record (this entry, the note's section 10).
**Done:** `tau_d_spread` (log-normal, per cell type), `tau_d_values` (explicit, n x 1), `tau_d_seed`, read-only `tau_d_vector`. Row i of the x block of the drift, the release kick, the Jacobian, `jacobian_times` and the noise is divided by its own `tau_i`; `get_params` emits `params.tau_d_vec` (always n x 1), which is all the physics reads, and `params.tau_d` is the scalar when the feature is off and the vector when on. `sde_fixed_step` takes one noise coefficient per state. A time constant at or below the step is refused and one below five steps warned about, on the realized vector only. `plot_W_spectrum`, `SRNN_ESN_reservoir` (at build), `compute_J_eff` and `frozen_gain_disk_at_states` refuse a per-neuron `tau_d`. Design, decisions and every number: `docs/notes/Per_neuron_tau_d_design.md`.
**Verified** (MacBook, R2026b, `pool_set(0)`, final code `b0a1c42`): feature off, `regression_local_baseline('check', ...)` 3,950 leaves identical to the outputs kept from `5d7127e`, and the five tolerance-tier tests pass. New tests: `test_SRNNCellTypePairs_tau_d` 108 checks, `test_tau_d_two_halves` 17, `test_tau_d_lyapunov` 17, all pass (the last two on the slow list). Jacobian against finite differences 4.3e-10 at worst; a block-diagonal network equals its two scalar halves with difference 0 over 10 s, with and without noise; its QR spectrum is the union of theirs to 2.3e-7. 39 existing model, integrator, route and reservoir tests, `test_lyapunov_topk` and `test_benettin_vs_qr` pass. 20 mutations, each caught by at least one test (two tests added for what they found). Coverage of the class 1,782 of 2,142 statements; every statement line that mentions `tau_d` is executed. Reference dataset for the Rust work: `/Volumes/Data/local_data/FractionalReservoir/tau_d_reference/dataset_v1/`.
**Not verified / known gaps:** **the byte-exact ultrarapid and stages tiers have NOT been run on this branch**: this machine's MATLAB has no JVM and `regression_digest` needs one. They must be run on the workstation (Java and a pool) before any merge; `regression_local_baseline` stands in for them here only relative to `5d7127e`. The rest of the quick suite was not run on the final code (below). The roughly 60 stage and figure files that read `tau_d` are not audited: one that reads `model.tau_d` on a network with a spread silently gets the nominal value. The existing `regression_tol_mutations_*.m` entries that name the old `tau_d` lines no longer match their text.
**Raised, not acted on:** (1) `test_release_noise_model` fails on this machine on `5d7127e` itself: its fixture's Benettin exponent differs by 1e-13 to 1e-15 in three conditions (made on another machine). (2) Part way through the session MATLAB's settings service failed: `settings`, `addpath`, `path`, `rmpath` and `datetime` abort the evaluation with "vector", uncatchably, on the untouched code too; tests that reach them could not run afterwards, and a test interrupted that way can leave its stub folder on the path (`test_bundle_fs_plumbing` did; removed). MATLAB needs a restart. (3) With the 'piecewise' nonlinearity the three Lyapunov estimators disagree on small networks on the scalar path (n = 40, no adaptation, [8, 16] s: top-K -0.21, QR -0.14); with 'logistic' they agree to 0.04. (4) Four more files call Java: `test_mu7chain_bundle`, `test_psa_sample_seed`, `fig_main2_dynamics`, `ei_weight_fraction`.
**Next:** the lead's review; the real tiers on the workstation; the Rust implementation against the reference dataset.

## 2026-12-03 15:30 (Plan 4, pass 3: the final run; Neuron panel letters; session 1d28d670)

**Issues touched:** FD-059 (code done -> done), FD-054 (the cap by memory)
**Commits:** `0af8e443` (`reproduce_paper_run(run_tag)`), `5d7127eb` and `eb8a24af` (FD-054: `parfor_workers_for_memory` caps dc_lle, the stimulation blocks, outlier_spectra and network_mode), the merge of `p5-neuron-letters` (`098cc04c`). Manuscript repo: `010897d` (`figures_latest_neuron/`).
**Done:** the final run, `reproduce_paper_run('final')` on a pool of 13 from `5d7127eb`, 2026-12-02 00:34 to 2026-12-03 13:20 (36.8 h), into `data/mu7chain_AC_fastmedium_final` and `data/IED_model/ied_stim_production_final`; the earlier runs and the two overlays are untouched. Main bundle: 20 of 20 stages, 91 of 91 figure entries. Stimulation bundle: blocks 96 of 96, burst_mode 9 of 9; network_mode failed on 10 of 12 networks (out of memory, the stage was not capped), then was capped and the bundle resumed in place, 12 of 12 and 8 of 8 entries. Panel letters in Neuron's style (Tom, 2026-12-03): bold capitals without parentheses, 17 pt on the canvas, one definition in `manuscript_style` with `panel_letter_text` / `panel_letter_props`; "letters only", nothing else restyled. All entries of both bundles redrawn from the final run; the manuscript set (7 main, 10 supplementary, PNG and .md) is `figs/p5_neuron/`, copied to the manuscript repo's `figures_latest_neuron/`.
**Verified:** dc_lle and the stimulation blocks equal the earlier runs to the bit under the cap; the two network_mode networks that had run equal their rerun; `test_canvas_standard` 17 of 17 on the new set; every drawn panel letter of the 17 figures is tagged, bold and without a parenthesis (read from the saved .fig files); the figure tests named in the merge pass. Against the pass-2 set, the sidecar numbers are equal except in the E-to-E x 1.5 network of the mechanism figure, S5 and S8 (outlier_spectra's window, FD-057).
**Not verified / known gaps:** the quick suite was not rerun on `main` after these merges; outlier_spectra's cap was not measured at full size (the run itself kept at least 16.6 GB free); a worker's MATLAB session hung when a long drawing call outlived the client's 900 s limit (draw in batches with `cfg.only` and `verbose 'near-none'`); many axes have inward ticks where Neuron's figures have them outward, left as they are under "letters only"; Cell Press's own figure guideline page was not reachable, the widths and type sizes used for comparison are from published figures and secondary sources.
**Next:** Tom's review of `figures_latest_neuron`; the manuscript's embeds still point at `figures_latest/`.

## 2026-12-01 23:30 (Plan 4, Track A: the figure revisions after Brian's review; session 1d28d670)

**Issues touched:** FD-059 (new -> code done; the final run is left)
**Commits:** on `p4`, merged into `main`: the merges of p4-gallery, p4-s5, p4-fig2, p4-labels, p4-fig1, p4-fig5, p4-mech, p4-registry, p4-fig2-nomedian, p4-fig5b, p4-fig1b, p4-final; `b5a40433` (a stale test assertion); `6cdfb232` (a stale header; its message also names this entry, which was written in the next commit). In `cscs_stim_stability`: `2c884b0` on the local branch `p4-ieeg` (iEEG titles), not pushed.
**Done:** passes 1 and 2 of the plan under FD-059 (specification: `Plan4.md`, section 2, in the manuscript repo). Seven main figures: the new Figure 1 (`fig_main_roadmap`, its weak row a kicked run that fades); Figure 2 at step 0.5 and sigma_u 0.0125, without median traces; the mechanism figure with a Linear column and no d_rms diamonds; the merged Figure 5 (`fig_main_transients`) on directional input switches with the worst case in panel F; labels and units; S5 and S8 revised; the gallery with traces; iEEG titles. New stage `switch_boundary`; `input_directions` of `run_local_lyapunov`, now the default of the mu7chain bundles. `reproduce_paper_run` rewritten for `mu7chain_AC` at fastmedium plus the stimulation bundle. Reruns went into two overlay run directories (`data/mu7chain_AC_fastmedium_p4`, `..._p4dir`: junctions to the original run; real folders for `representative_dynamics`, `single_neuron`, `local_lyapunov` (p4dir), `switch_boundary`, `concept_examples`); the original run was not written to. The final set is `figs/p4_final/` (see `FIGURE_MAP.md` there); its PNGs and .md files are force-added, and copied to the manuscript repo's `figures_latest_revised/`.
**Decided by Tom (2026-12-01):** S8 A follows the structural mode; old Figure 1 A to C into the gallery; old Figure 4 C, D into S5; Figure 2 without the bold medians ("the median makes the no adaptation and STS look better than it is"); Figure 5 with directional switches and the worst case in F; Figure 1's weak row a kick and then a fade. **Decided by the lead:** Figure 2 at step 0.5 / sigma_u 0.0125 (0.25 with halved noise made the single-timescale lambda_1 slightly positive); panel B of the mechanism figure uses max Re eig(W)/R_W, not `structural_ratio` (the block-mean outlier, 0.2 in the reference network).
**Verified:** quick suite 108 of 110 on `p4-registry` (the two failures fixed afterwards: `test_local_lyapunov_spectra`, and `test_ied_stim_bundle`, which passed on `p4-final`); `test_composite_spectral_figures`, `test_memory_supplement_composites`, `test_concept_examples_stage`, `test_regression_rapid` and the bundle and registry tests pass; `test_canvas_standard` 16 of 17 on the final set (Fig_Main8_Stim skipped there; it passed alone in the registry step); a bundle run of transient_gain, local_lyapunov, switch_boundary in order on the 100-neuron network; 91 of 91 and 8 of 8 entries drawn with files on disk.
**Not verified / known gaps:** the quick suite was not rerun after the last four merges (each ran its own tests); `reproduce_paper_run` has not been run; the final full run (pass 3) is Tom's to start, and `outlier_spectra`'s plan changed since the existing run (FD-057), so the mechanism figure's numbers will move in it. A wrong turn: a sqrt(2) "defect" of the push-pull gain was reported in wave 1 and then found not to exist (`transient_gain` normalizes every direction); nothing was changed for it. The saved E-to-E x 1.5 outlier is +252 s^-1, not the +212 of `Plan4.md` (for Track B). `fig_ostruct_plane` (appendix) still draws uniform-gain diamonds. A redraw into a non-default `fig_root` must also repoint the grouped entries' `source_fig_root`.
**Next:** Tom reviews the set; pass 3 through `reproduce_paper_run`.

## 2026-11-22 23:30 (Plan 3: the figure revisions after Tom's review; the registry step, worker on `p3-registry`)

**Issues touched:** FD-056 (opened, in progress). FD-054 and FD-055 unchanged (open).
**Commits:** on `p3`, the package merges: `fig2` `d81bf4b`, `fig5` `d84a386`, `fig3` `696d45c`, `fig4` `63b87ba`, `supp_a` `56cbf2d`, `fig6` `01526f6`, `supp_b` `d3728da`, `fig1` `2d6a7e3`, `round2` `da61c20`, `fig7` `a4f766a`; the foundation `3679f3e`, `4a7d931`, `ac49642`. On `p3-registry` (not merged): `6d4f537` the registry, and the record (this entry, FD-056). The plan, Tom's notes and the lead's decisions: the manuscript repository's `docs/Advancing_the_narrative/Plan3.md` and `Plan2_figure_feedback.md`.
**Done:** the 9 in canvas and one canvas test over the 18 figures; every figure package of the round except `fig8` (Figure 8, S10) merged into `p3`. The registry: `fig_supp_leading_grouped` registered in the supplement after `fig_supp5_grouped` (`grouped_figure_registry`); `fig_supp8_grouped` moved to the appendix (`with_spectral_supplement`; its two panels are S6 D and E); S6's entry names `frequency_response` too, which it now reads. From `fast` upward the paper is again 8 main and 10 supplementary figures. **Which registry name holds what** (names keep their numbers until the text fixes the order of first citation): `fig_supp1_grouped` one neuron and the depression models; `_supp2_` numerical checks; `_supp3_` the connectivity gallery; `_supp4_` the sensitivity sweeps; `_supp5_` the joint sample; `fig_supp_leading_grouped` what the leading direction is made of; `_supp6_` gains and the density of the effective connectivity, with the single-neuron gain and phase as D and E; `_supp7_` the reined-in mode; `_supp9_` memory; `_supp10_` stimulation (stimulation bundle); `_supp8_` the single-neuron frequency response, appendix. Run modes: `fast` and larger draw S6, S9 and the leading-direction figure; `essential` draws main 1 to 5 and 8, S1, S3 to S7 and S10, and S8 as appendix (no tau sweep, so no S9 and no leading-direction figure), as before apart from S8's group. `test_canvas_standard`'s 18 hold the new figure in S8's place.
**Verified:** `checkcode` on the changed files (nothing new; one old message in `test_essential_mode`). Passed: `test_paper_figure_groups` (10 s), `test_paper_figure_registry` (1 s; cross-check skipped, no `figure_sources.json`), `test_essential_mode` (10 s), `test_mu7chain_bundle` (7 s). `test_canvas_standard('fig_supp_leading_grouped')` drew the new figure through its registry entry from a copy of the main checkout's `fast` data: PASS, 9.00 x 6.62 in, looked at.
**Not verified / known gaps:** no rapid tier, quick suite or stage tests (Tom: once, at the end). The regression bundle (`regression_fast_config`) and `mu7revisedMedium_config` also call `grouped_figure_registry`, so they now draw the leading-direction figure too; not run. Figure 8 and S10 are not done (package `fig8`).
**Raised, not acted on:** the leftovers in FD-056 (`fig_grouped_main` group 4 without a caller, `fig_ostruct_plane`'s typed `fig_w = 12`).
**Next:** `fig8` merged; then phase 4 on `p3`: the rapid exact tier and the figure test suites once, serially, and the 18 redrawn and reviewed.

## 2026-11-21 19:00 (Plan 2 so far: phase 0, the six packages, integration; worker p2-a2 for the integration)

**Issues touched:** FD-047 to FD-052 (open -> done), FD-053 (opened -> done on branch `p2-a2`, not merged).
**Commits:** the package merges on `main`: B `9308f81`, D `22a2d56`, E `2c084b7`, A `bb508c5`, C `60272ab`, F `7c5ca6b`. Integration on `p2-a2`: `ab47f75` registry and stages, `953737a` tests, `c346f41` fs-plumbing stubs, `0698a26` stages reference, `776d165` Figure 4 without the dotted line, and the record. The plan and its status: the manuscript repository's `docs/Advancing_the_narrative/Plan2.md`; the figures: `figures_main_supp_appen.md` there.
**Done:** phase 0 baseline (rapid tier bit for bit; stages tier one known leaf). Six packages built the new composites and stages (FD-048 to FD-052). The integration registered them: from `fast` upward the paper's bundles give exactly 8 main figures (`fig_main1_grouped` to `fig_main7_grouped` in `mu7chain_AC_config`, `Fig_Main8_Stim` in `ied_stim_config`) and 10 supplementary (`fig_supp1_grouped` to `fig_supp9_grouped`, `fig_supp10_grouped`), the rest appendix; `concept_examples` and `uncoupled_reference` run in every `mu7chain` mode; the stimulation bundle runs `burst_mode` and the network-mode stage into its own run directory. Tom's two decisions of the evening: Figure 4C without the dotted uncoupled line (an option, off; the numbers stay in the table), Figure 1 column 4 as built.
**Verified:** with a pool of 4 on the workstation: the whole quick suite in pieces (107 of 107), the Plan 2 slow tests, the rapid tier; the stages tier differed from its 2026-11-13 reference by exactly the `P.ode_solver` leaf and 12 sentence-case titles, was re-captured, and passes. Smoke at tiny size through both entry points: AC bundle 88 of 88 entries (two stages rerun after the smoke's own substitute presets broke them), stimulation bundle 8 of 8 in 3.7 min.
**Not verified / known gaps:** nothing at 500 neurons through the new registry; the `fast` cost is an estimate (FD-053's report: about 7 to 8 h for the AC bundle on 12 workers, about 10 min for the stimulation bundle). The figures were not looked at for style in the smoke (tiny networks), apart from Figure 4 (no dotted line). `call_figure`'s retry without `run_dir` hides the real error of a missing stage output; the stages tier compares 0 figure files.
**Next:** the lead merges `p2-a2`; then phase 3, the `fast` run, after the estimate is accepted.

## 2026-11-21 (session e2fb4a9b, MacBook Air, 2026-11-19 to 21)

**Issues touched:** FD-032 (opened -> built), FD-033 (opened -> built), FD-034 (opened -> built, now the bundle's Figure 3), FD-035 (opened -> function built), FD-036 to FD-039 (opened -> figure functions built, FD-045), FD-040 to FD-046 (opened -> built and merged).
**Commits:** on `main`, 82 ahead of `origin/main` at `2c651de`, none pushed. The merges are the record: FD-044 `7ef7019`, FD-040 to FD-042 `ba770b7`, `b13ede3`, `ba2657b`, FD-045 `f007d3a`, FD-043 `4491b15`, FD-046 first part `e4f35c5`, second part and the merge of `origin/main` `5a56182`, `2c651de`. Explorations before them: `scripts/explorations/small_network/`, `outliers/`, `frequency_response/`, `eigenvalue_density/`. The pool module moved to `MatlabAgenticOrg` (`e11aa4e`).
**Done:** the explorations of 2026-11-19 and 20 (outlier eigenvalues, frequency response, eigenvalue density, other kinds of outlier) are opt-in stages of the `mu7chain` bundles, on by default there through `with_spectral_supplement`: `outlier_spectra`, `frequency_response`, `eigenvalue_density`, `outlier_structures`, with 23 figure entries (none `in_paper`). `fig_main3_grouped` is the four-row switching composite (K = 100, alignment -10 to 0 s, accumulation 0 to 40 s), file `Fig_Main3_Grouped.png`. No adaptation is dark red in `manuscript_style`. `complex_plane_axes` is the helper for complex-plane eigenvalue plots. The PC's 15 commits (`origin/main` `2dd8f0a`: FD-031, solver500) are merged in; every stage takes `cfg.fs` (500 Hz) and `cfg.ode_solver` (sra1) from the bundle. Plans: `docs/Plan_spectral_supplement.md`, `docs/Plan_Figure3_update.md`.
**Verified:** at tiny size only (40 to 80 neurons), serial, pool 0: sixteen bundle, stage and figure tests pass on the merged code (listed under "FD-046" in `ISSUES.md` and in `2c651de`); a smoke through `run_all_paper_analyses` and `make_all_paper_figures` wrote 26 of 26 entries before and after the merge; `outlier_spectra` reproduces the exploration's spectra for E-to-E x 1.5, `sfa3_stdc2`, seed [7 8] at 500 neurons to 1.7e-14.
**Not verified / known gaps:** nothing at 500 neurons through the stages, on a pool, or through `mu7chain_run` / `mu7chain_AC_run`; all costs of the new stages are estimates (about 2.5 to 3 h added at `fastmedium` on 13 workers, `outlier_spectra` 35 to 50 GB at the start); the exact regression tiers have not been run since FD-032 (Tom: hold off; they are for the PC); figure layouts at real size (windows, breaks, the 7-row rotation plane figure, the canvas height of the four-row Figure 3, which once came back 950 points high on this screen); `test_paper_figure_registry`'s cross-check looks for `figure_sources.json` at the manuscript root and skips. A bare `parfor` in `jacobian_spectra_at_states.m` opens the default pool where automatic pool creation is on (it is on, on this MacBook). `src/model/SRNNCellTypePairs.m` and `scripts/tests/test_std_chain_model.m` carry another session's uncommitted edits in this checkout. Worktrees `../FractionalReservoir_wt_*` and their branches are still on disk.
**Next:** Tom pushes; on the PC: pull, move the old run directory aside, the full run (manuscript FR-003), the regression tiers, then the figure sizes and the open choices in `docs/Plan_spectral_supplement.md` section 8.

---

## 2026-11-15 19:45 (session cc2136bc-6794-4ea6-962d-9eb831682265, continued: the fastmedium mode and its run)

**Issues touched:** FD-028 (opened -> done).
**Commits:** `386a242` issue; `60e08d8` and its merge, the mode
`fastmedium`; `06ef945` docs; then the result and date corrections.
Manuscript repo: `750c0fc`, `b463e98` and the next (figure plan, not
pushed).
**Done:** a run mode between `fast` and `medium` sized for about 19 h
(block C 9 x 9 levels x 2 networks, 846 jobs; block A between fast and
medium stage by stage); `mu7chain_AC_run('fastmedium')` made by an Opus
worker on 12 workers. Tom decided the three noise maps of memory
capacity go in the paper, at least the supplement.
**Verified:** quick suite 90 of 90 and the stages tier exact on the
mode's branch; no existing mode's sizes moved; the run: 19 h 28, 12 of 12
stages ok, 846 of 846 block C jobs, 60 of 60 figures in each set; the
lead looked at the three noise maps.
**Not verified / known gaps:** the numerics stage's verdict is FAIL on
two claims at these windows (FD-028, result), not investigated; the mode
has two networks per cell, so spreads are from two seeds; the full
regression tier is still deferred; the date comments were corrected
after the gate (comment lines only, no test rerun).
**Raised, not acted on:** the numerics verdict; the zigzag lambda_1 = 0
edge where chained MTS sits at zero; the gain-curves rows at bias 0.15
against 0.2; block C's estimate should count the Wiener grid's jobs as
heavier (about 12.4 worker-minutes a job over the five grids).
**Next:** Tom: which run the paper's figures are drawn from, the open
block C and block B decisions, the numerics verdict.

## 2026-11-14 23:15 (session cc2136bc-6794-4ea6-962d-9eb831682265, continued: noise-switch rollouts; release noise)

**Issues touched:** FD-026 (noise-switch rollouts: -> done), FD-027
(release noise: opened -> done).
**Commits:** FD-026 `efc3692`. FD-027: plan and issue `1b264e1`; P2
`5ffbef3`, `6fcf962`; P1 `cd3b891`; N1 `76201a0`; N2 `bd2de69`; P3
`3e0c43f`; N3 `cdf3afd`; docs `3bb2674`, `70bec07`. Manuscript repo:
`bd551ee` (figure plan, not pushed).
**Done:** spontaneous release as a gamma process in `SRNNCellTypePairs`
(off by default; a leak in the drift and an exact kick after the step),
on the reservoir's lean path with the tau_d-filtered release readout; the
sweep's first axis general; three noise grids (gain x sigma_gamma,
self-coupling x sigma_gamma, gain x sigma_u), their maps, robustness and
statistics, and two time-series figures in the A + C bundle; the exact
tier `rapid_release` and the tolerance suite `release`; the equations
(`Equations_stability_paper.md`; section 13 of the chained-MTS file);
`CLAUDE.md`. The lead's decisions are numbered under FD-027.
**Verified:** quick suite 90 of 90 and the stages tier exact at
`cdf3afd`; 20 of 20 release mutations caught; top-K against Benettin
under release noise (largest difference 0.031 1/s, no trend); the one
essential run at `70bec07` (1 h 40, every stage ok, 51 of 51 block C
jobs, 32 of 32 figures); lambda_1 identical between the Wiener grid's
zero row and the self-coupling grid's zero row; the lead looked at the
three new maps and both time-series figures.
**Not verified / known gaps:** the noise maps exist at essential size
only (3 x 3, one seed); no fast run with the noise grids; the full
regression tier is still deferred; the stage plan does not pass
`lya_method` to the sweep; the stage's time estimate is about a quarter
low for release-noise jobs (the bundle headers give the corrected times).
**Raised, not acted on:** `run_reservoir_esn` clears the noise increments
before `run_memory_capacity`'s Lyapunov run (Benettin on a noisy
reservoir runs without the noise); `ParamSpaceAnalysis2`'s pre-flight
sees `sigma_u_noise` only; no break mark on the maps' zero-then-log axis;
a tick label touching the neighboring panel in the time-series figures;
the quick suite is now about 17 minutes.
**Housekeeping:** the essential run of 2026-11-13 was renamed
(`data/mu7chain_AC_essential_2026-11-13`,
`figs/mu7chain_AC_essential_4cond_2026-11-13`), not deleted.
**Next:** Tom: whether the noise figures go in the paper and whether to
start a fast run; the open block C and block B decisions. The timeline
in `docs/gantt/` is being updated for these merges.

## 2026-11-14 05:30 (session cc2136bc-6794-4ea6-962d-9eb831682265, continued: block C explorations; A + C essential and fast runs)

**Issues touched:** FD-024 (self-negative feedback; first grid recorded),
FD-025 (block C in the essential, fast and medium runs: in progress ->
done).
**Tom's instructions this stretch (in CLAUDE.md and memory):** runs
minimal, preferably 10 min, effort into code quality; US English; full
links to figures in every report; figure decisions in the manuscript
repo's `docs/final_draft/Figure_plan.md`; the lead pushes main after a
reviewed merge.
**Done:** linear-scale maps and the memory capacity against lambda_1
scatter (both chosen for the paper); the Jacobian in block form
(`Equations_chained_MTS.md` section 10); one general sweep scatter with
signed marker size; self-feedback and its signed alias self-coupling on
W's diagonal, with the sweep's second axis generalized; the lab-meeting
figure report (73 figures); block C wired into `mu7chain_AC_run` with two
grids per run; the essential run (59 min, all passed) and the fast run
(7.6 h; one stage failed and was fixed and rerun).
**Verified:** targeted tests on each merge; the essential and fast runs'
manifests (20 of 20; 48 of 48 per set after the rerun); figures looked at
by workers and the lead.
**Not verified / known gaps:** the quick suite was not rerun as a whole
this stretch (each merge ran its targeted tests and the ultrarapid
tiers); the lead's `203d4f6` broke a test that was not run before it was
committed (fixed in `a6a1095`).
**Raised, not acted on (Tom's):** block A figure layout (memory-capacity
legend over the R2 curves; main 4's y range and green-on-green lines);
the essential run's cosmetic points (stats box over points, tiny zero
markers, slope-share ticks); `call_tolerating_run_dir` retries on any
error mentioning run_dir; the quick suite is about 14 min.
**Next:** Tom reviews the fast run; a `medium` run (13 x 13 x 10, about
48 h for block C) is his to start.

## 2026-11-13 09:30 (session cc2136bc-6794-4ea6-962d-9eb831682265, continued: block C done as a quick test)

**Issues touched:** FD-010 (in progress -> done as a quick test; what
remains is Tom's).
**Tom's instructions this morning (now in CLAUDE.md, "Current work", and
in memory):** pick up where it left off, no deadlines; all tests minimal
and fast, preferably 10 minutes or less, 40 at most, longer ones for a
later date; the effort goes into high-quality, general, readable,
maintainable code, not into long runs. Decisions 20 and 21 under FD-010.
**What happened overnight:** at 03:48 the session lost its API login;
the C3a worker and its MATLAB ended at 173 of 252 jobs and nothing ran
until 08:11. The stage's job files lost nothing. On Tom's word the rest
of the 252 was not run: the result is built from the two complete seeds.
**Commits (this repo):** `5f98249`..`91d9f25` decisions 14 to 21;
`c9b9377` figures revised on the pilot; `d5e7614` figures for four
conditions; `94926ad` code-quality pass with the bundle (opt-in stages
behind `paper_opt_in_stages`, `mu7chain_gainbias_config`, one
job-to-rows mapping, one delay axis, the size table); `f5ab69b`,
`ae3a980` figure fixes; `c18d6a8`, `e8fda25` the report; `2740fb1`
FD-010 result; `006d0a0` timeline; CLAUDE.md `3181602`, `bfa91c6`,
`3c943db`, `b07197e`, `e23ec7d`. Manuscript repo: `3551e65`, `3ffc3c1`
the proposed Results text; `f012833` the to-do list.
**Verified:** the stage's resume on the real run (126 of 154 skipped, 28
run); the code-quality pass changes no number (a copy of the 126 job files
resumed with none rerun; `test_mc_gain_sweep_job_files`; lean path still
bit-equal); gates on main at `f5ab69b`: quick suite 80 of 80 (13.8 min,
pool 6), stages tier exact (1245 of 1245 leaves). `ae3a980` (a label's
placement) was tested by its worker only (`test_mc_gain_bias_figures`).
The report's numbers were checked by hand against the table by the
figures workers, one condition each.
**Not verified / known gaps:** two seeds on the main map and one on each
E:I network; seeds 3003 (39 jobs) and 3004 (8) are partial on disk and
unused; the full regression tier still deferred.
**Raised, not acted on:**
- **The quick suite now takes 13.8 min** (5 min at 55 tests on
  2026-11-10; block C added about 3 min of it: `test_mc_gain_bias_bundle`
  63 s, `test_mc_gain_sweep` 45 s, `test_mc_lean_path` 39 s). Above Tom's
  10-minute preference. Suggestion: move the slowest to `slow`, or shrink
  their cases; Tom to say which tests must stay in `quick`.
- A worker's MATLAB reported a leftover pool label (`matlab-opus-3`,
  allocation 0) from an earlier agent; `pool_set` corrected it. Worth a
  look at how the label survives between agents.
- From the code-quality worker: `SRNN_ESN_reservoir`'s memory-capacity
  methods print with bare `fprintf` (bypassing `vlog`); two stale `%#ok`
  in `run_memory_capacity.m` (lines 73, 233); the bundle's stage could run
  the main and variant sweeps as one job list (essential 30 -> 20 min).
- Nine crashed `Processes` jobs (IDs 1 to 9) are kept by MATLAB for their
  crash dumps.
**Next:** Tom's decisions on block C (the proposal's first section: the
claim, Figure 6's single-network panel, main text or supplement, a
`medium` run), and on block B's nine pilots. Timeline update after this
merge (an Opus worker, no MATLAB).

## 2026-11-12 19:30 (session cc2136bc-6794-4ea6-962d-9eb831682265, continued: block B pilots compiled; block C started, running overnight without Tom)

**THE LEAD'S CONTEXT WILL BE COMPACTED DURING THIS STRETCH. To pick up:
read `docs/Plan_C_memory_capacity_gain_bias.md` (the approved plan, its
section 6 is the order), FD-010 in `docs/ISSUES.md`, and the STATE lines
below, which the lead rewrites after every merge.**

**Tom's instructions (2026-11-12 evening):** do block C next; he is
asleep; the lead makes decisions, logs them and proceeds until C is done;
no questions; six worker agents; the lead runs nothing in MATLAB over
about 30 s. Fix first: the random generator, the reps axis, and the 1TS
SFA constant (to be the neuron's fastest MTS rung). His addition to C: a
second axis, the bias `S_c`, shown as 2-D maps (gain by bias, memory
capacity as colour); question: is chained MTS the most robust.

**Since the 18:00 entry:** all nine block B pilots merged (`988aa84`
pilot 3, `35ceeb6` 1a, `7a3ae4c` 4, `284cedf` 6, `7cd3bb6` 1b, `fadcb01`
5); compiled report `docs/notes/Block_B_pilots_2026-11-12.md` (`8cc7ae6`;
nine decisions for Tom, none taken yet: block B waits); the chained-MTS
equations file (`907136f`, simplified section `691ae9d`); the plan for C
(`cd0a778`).

**STATE (rewritten after each merge):**
- NOW (08:50): main table done (154 jobs, `data/mc_gain_sweep_main/mc_gain_sweep/mc_gain_sweep_results.mat`; the resume skipped 126 and ran 28, 28 min); the two E:I runs going. **CODE-QUALITY BRANCH READY, reviewed, NOT YET MERGED: `worktree-agent-abc6b25fd89664301` (`ad2080b`; it contains the bundle branch `782ef11`, so that one is not merged separately)**: one job-to-rows mapping, one delay axis, one preset point, opt-in stages behind a registry (`paper_opt_in_stages`), variant networks named by the bundle, the size table of decision 21 sized to Tom's 10-minute preference (`essential` 12 jobs, about 10 min). Merge after the E:I runs end (it edits `run_mc_gain_sweep.m`), then gate: quick suite and stages tier. Figures and statistics from the main table: `matlab-opus-3` (pool 0), into `figs/block_C/main/`. Tom's standing rules from this morning are in CLAUDE.md ("Current work"): runs minimal, preferably 10 min or less, 40 at most; effort into the code.
- EARLIER (08:25): **block C is a quick test (decision 21, Tom).** The 08:15 relaunch was stopped before it computed anything. RUNNING since about 08:20: `matlab-opus-2`, pool 12, main checkout: (1) gains 2.8 and 4.0 on seeds 3001 and 3002 into `data/mc_gain_sweep_main` (154 jobs, 126 already done, 28 to run; checks the resume); (2) `data/mc_gain_sweep_EI3to2` and (3) `data/mc_gain_sweep_EI2to3`, eleven gains, bias 0.2, seed 3001. About an hour in all. It messages the lead when (1) ends. NEXT: figures and statistics from the 154-job table (pool-0 worker), report, then the bundle merge with the size table moved to this test, gates, close-out.
- EARLIER (08:20): **the night's run was interrupted at 03:48 by a lost API login** (the C3a worker and its MATLAB ended; 173 of 252 jobs on disk; nothing ran until Tom logged in at 08:11). Tom, 08:15: pick up where it left off, no deadlines, good quality work. RELAUNCHED 08:15, `matlab-opus-2`, pool 12, main checkout, four runs in order: (1) C3a resumed into `data/mc_gain_sweep_main` (79 jobs left), then a copy of the table to `mc_gain_sweep_results_252.mat`; (2) the gain extension, gains 2.8 and 4.0, same folder (56 jobs, 308 in all); (3) C3b `data/mc_gain_sweep_EI3to2`; (4) C3c `data/mc_gain_sweep_EI2to3`, both with eleven gains, bias 0.2, seeds 3001 to 3003. It messages the lead when (1) and (2) end. Every call resumes from its job files if it has to be relaunched again. NEXT when (1) ends: a pool-0 worker builds figures and statistics from the 252-job table; the lead drafts the report (method section drafted). When all four end: merge the held bundle branch (`worktree-agent-a97eccd49aef71607`, `782ef11`; expect a small conflict in `fig_mc_gain_curves.m` with `d5e7614`), a worker runs the quick suite and stages tier on main, final figures with the E:I rows, report with PDF, proposed Results paragraph and caption, close-out. Earlier state follows.
- EARLIER (02:55): main at `d5e7614` (figure fixes for four conditions merged). C3a at 108 of 252 jobs at 02:49 (the seeds run interleaved, about one job a minute; end about 05:10). **The C3a worker has been told (decision 18) to run next, in this order: the gain extension (gains 2.8 and 4.0 into the same `data/mc_gain_sweep_main`, 56 jobs, the nine-gain table copied to `mc_gain_sweep_results_252.mat` first), then C3b, then C3c, each E:I run with the eleven gains; nothing launched after 08:15.** Interim figures from the first 99 jobs: `figs/block_C/main_partial/` (seed 3001) and `main_partial_all_seeds/`. First-seed finding, decision 19: 1TS about level with chained MTS, product MTS behind, no adaptation confined to a narrow band. The bundle branch is still held (see the next line). Earlier state follows.
- EARLIER (01:40): main at `006d0a0` (timeline merged). C3a at 24 of 252 jobs at 01:35, about 12 jobs every 12 minutes, seed by seed (all of seed 3001 first), so it should end about 05:20 and the E:I runs about 06:30. **BUNDLE BRANCH READY, NOT MERGED: `worktree-agent-a97eccd49aef71607`, commit `782ef11`** (opt-in stage `mc_gain_sweep` in `paper_stage_names` / `paper_stage_plan` / `run_all_paper_analyses`, bundle `mu7chain_gainbias_config` / `_run`, the stage's size table, `test_mc_gain_bias_bundle`; reviewed by the lead, its tests pass serially). Merge it when C3a, C3b and C3c have ended, then have a worker run the quick suite and the stages tier on main. Note its layout: the bundle puts the E:I runs at `<run_dir>/mc_gain_sweep_EI3to2/mc_gain_sweep/`; tonight's direct runs are three separate folders under `data/`, so tonight's figures come from `make_block_C_figures(..., 'ei_files', {...})`. RUNNING: `matlab-opus-3` (pool 0) draws the first full four-condition map from seed 3001's job files into `figs/block_C/main_partial/` and fixes the figures for four conditions. Earlier state follows.
- EARLIER (01:25): main at `c9b9377` (figures branch merged: block C figures and statistics revised on the pilot's data, `make_block_C_figures`, `read_mc_gain_sweep_jobs`; pilot figures in `figs/block_C/pilot/`). C3a RUNNING, 12 of 252 jobs at 01:19. ALSO RUNNING, both without a pool, in worktrees: `matlab-opus-1` registers the stage as an opt-in stage with a bundle `mu7chain_gainbias_config` and corrects the stage's size table (decisions 16, 17; **merge its branch only after C3a, C3b and C3c have ended**, it edits `run_mc_gain_sweep.m`); `matlab-opus-3` updates `docs/gantt/` (no MATLAB). AFTER THE RUNS: merge the bundle branch, one worker runs the quick suite and the stages tier on main, another builds figures and statistics with `make_block_C_figures(<run dir>, 'figs/block_C/main', 'ei_files', {...})`; the lead writes the report from the tables. Earlier state follows.
- EARLIER: main at `5c7e382`, gates passed. PILOT DONE (45 jobs, 34 min, no failure; `data/mc_gain_sweep_pilot`): no adaptation peaks at 10.2 (gain 0.36, bias -0.2, on the pilot's low-bias edge) in a narrow band of gain that ends where lambda_1 crosses zero; chained MTS peaks at 13.7 (gain 1.28) and holds 6 to 14 over gain 0.1 to about 1. MAIN RUN C3a LAUNCHED 01:05 (`matlab-opus-2`, pool 12, main checkout, no edits): grid of decision 14 under FD-010, 252 jobs, output `data/mc_gain_sweep_main`, resumes from its job files with the same call; then C3b and C3c on the same pool (`data/mc_gain_sweep_EI3to2`, `..._EI2to3`). BESIDE IT: `matlab-opus-3` (pool 0, worktree) revises the block C figures and statistics on the pilot's data and adds a one-call figure builder and a reader for a run in progress; its branch is to be reviewed and merged. NEXT: merge the figures branch; when C3a ends, figures (3 and 4 conditions), statistics, the report `docs/notes/Block_C_results_*.md` with PDF, the proposed Results paragraph and caption in the manuscript repo's `docs/`; close-out (FD-010 result, to-do list, timeline, CLAUDE.md lines). The lines below are earlier states.
- GATES PASSED on main: quick suite 78 of 78 (77 in the gate run at `a9652aa`, plus `test_essential_mode` fixed and re-run by the lead), stages tier exact. The anchor is kept, its 176 sfa1_std1 leaves marked superseded. PILOT still running (`matlab-opus-2`, pool 6, `data/mc_gain_sweep_pilot`). Next: main grid from the pilot, C3a on 12 workers. Before that at `373155b`: six references re-captured after F3 (three tolerance suites, both ultrarapid tiers, stages); quick suite 74 of 75, the one failure is the anchor (decision 12 under FD-010: kept, 176 sfa1_std1 leaves to be marked superseded; `matlab-opus-1` is building that, branch to merge). Before that: `6bf277a` (the stage, `run_mc_gain_sweep`, with the lean memory path, merged 00:26). PILOT RUNNING: `matlab-opus-2`, pool 6, in the main checkout, output `data/mc_gain_sweep_pilot`, 45 jobs (9 gains 0.1 to 3, 5 biases -0.2 to 0.8, 1 seed, no adaptation and chained MTS); it resumes from its job files if relaunched. Then: lead fixes the main grid from the pilot report and launches C3a (plan section 4) with all 12 workers once the gate worker has released its 6. Earlier merges: the E:I presets and the block C figures and statistics (`c2dfb1a`); F2 the reps axis (`bc7cf0a`); F1 + F3 (`b115c4c`). SIX REGRESSION TESTS FAIL ON MAIN until the re-captures land (F3 moved the one-timescale leaves, as intended).
- Running: `matlab-opus-1` re-captures the six references and the stages reference on the lead's instruction, then runs the quick suite and stages tier (its branch is to be merged); `matlab-fable-2` the stage. Earlier text of this line: F1 + F3 (generator,
  SFA constant); `matlab-opus-1` F2 (reps axis); `matlab-fable-2` the
  stage `run_mc_gain_sweep` with a lean memory path in
  `SRNN_ESN_reservoir`; `matlab-opus-3` the 3 : 2 and 2 : 3 presets and
  the block C figures on synthetic data.
- Next: merge F2, then F1 + F3 (re-capture the references F3 moves, one
  at a time, reason in each commit), then the stage (rebased), then the
  presets and figures; gate on merged main by a worker (quick, stages,
  tolerance, ultrarapid); pilot (plan section 3); main runs (section 4);
  figures, statistics, report (section 5); close-out.

**Not run since `d9cd4cf`:** the quick suite and the stages tier.
**Deferred by Tom:** the full regression tier; its reference is stale.

## 2026-11-12 18:00 (session cc2136bc-6794-4ea6-962d-9eb831682265, continued: Plan A closed out; block B pilots under way)

**Tom's instructions during this stretch:** the lead runs nothing in
MATLAB longer than about 30 s; workers run, gate and watch (CLAUDE.md,
`eddd8ee`). Block B starts from pilots, each with its own report
(Markdown and PDF), compiled into one report at the end; for the pilots'
constants, a network's own values are kept and parameters only the MTS
forms have take the mu7chain defaults, without asking him.

**Issues touched:** FD-007 -> done; FD-023 (memory capacity at
`essential` is 3 trials). Plan A section 10 closed out.

**Commits:** `4df667e` the fairness check no longer compares
`std_clipped`; `53e68b8` three trials at `essential`; `b051af1` the
memory-capacity example script; pilots merged: `c6a6315` (0b, bursting
network), `a33fa6f` (0a, run13), `7bf494c` (2, frozen state); this
entry's commit: the close-out of the plan, the issue list, the equations
file (per-neuron synapse parameters) and CLAUDE.md. Manuscript repo:
`4ef65b2` block A's checkboxes.

**Done:**
- Memory capacity on the final preset, 3 paired trials, synaptic
  readout: total MC 0.11, 2.9, 9.6, 14.0 (none, 1TS, chained MTS,
  product MTS); horizons 0, 2.0, 5.7, 8.7 s. Run in Tom's desktop MATLAB
  by the lead (the last such run), watched by a worker; 24 min.
- **A defect found by that run:** since the spread went into the preset
  the bundle's memory-capacity stage failed in `verify_shared_build`
  (`std_clipped` differs between conditions). No gate could have caught
  it: the exact chain tier's memory-capacity case does not go through
  that check. Fixed, with `test_shared_build_spread`.
- Plan A closed out: section 10 item by item, FD-007, the to-do
  checkboxes, CLAUDE.md's account of block A and of the run modes.
- Block B pilots 0a, 0b and 2 finished and merged; 1a, 1b, 3, 4, 5 and 6
  running, each with a worker in its own worktree and MATLAB.

**Pilot results so far** (one seed each, nothing tuned; reports in
`figs/explore_B/<pilot>/report.md` and `.pdf`, local):
- 0a, run13: original 30 events per 100 s, chained MTS 12, product MTS 1.
- 0b, bursting network: original 33 bursts, chained MTS 34, product
  MTS 0. On both networks chain and product MTS are NOT alike on a first
  try, against Tom's expectation: the product depresses more.
- 2, frozen adaptation: a script is enough, exact, no model change;
  freezing needs its own no-stimulus control; the meaning of
  "pre-stimulation value" in an oscillating network is Tom's to decide.

**Verified:** `test_shared_build_spread`, `test_sample_hold_mc`,
`test_essential_mode`, `test_run_modes`, `test_mu7chain_bundle` after
the two code commits (the lead, short calls). **Not run since
`d9cd4cf`:** the quick suite and the stages tier (changes since:
`verify_shared_build`, the memory-capacity cost table, pilot scripts).

**Not verified / known gaps:** as the 16:30 entry (full tier deferred,
its reference stale); a subagent's Write tool refuses report files, so
each pilot's report text comes back in its hand-back and the lead saves
it verbatim and builds the PDF.

**Raised, not acted on:** `fig_stim_engages_adaptation`'s header says
the bursting network is quiet below the DC step and bursts above it; in
fact it bursts with no input and goes to a steady rate under the step.
`ied_build_network`'s default input no longer builds. The SRA1 noise
path depends on the run's length. `build_from_preset` leaves the class's
default stimulus on a preset without an `input_config`. In
`fig_memory_capacity` with four conditions the legend of panel (a) lies
over panel (b).

**Next:** the six running pilots; an agent compiles the pilots' reports
into one (Markdown and PDF); then block B is planned with Tom from it.
The quick suite and stages tier on main, by a worker.

## 2026-11-12 16:30 (session cc2136bc-6794-4ea6-962d-9eb831682265, continued: Tom has seen the essential run; the full tier deferred; block B planning next)

**Decision by Tom, 2026-11-12: the full regression tier is skipped for
now, and the work proceeds without it.** The lead had it owed from Plan A
step 10 and proposed running it (with the re-capture of its reference,
about 65 min in the desktop MATLAB) before block B is planned. Tom: "I'd
like you to skip the full tier. We can have that run overnight
potentially by doing a checkout of the current commit. I want to proceed
without it for now." The quick suite and the stages tier are run instead
(about 13 min).

What that leaves, so a later session knows:
- **The full reference is stale and gates nothing until it is
  re-captured.** `scripts/tests/fixtures/` holds the one captured after
  the refactor (`cc51085`). Since then the product condition was
  retitled, `resolved_defaults` gained the spread fields, and the entry
  point gained the stage selection. A full-tier run against it is
  expected to report those differences; they are to be looked at once,
  then the reference replaced deliberately.
- **Not confirmed by any run:** that a bundle which selects no stages
  makes the same calls and the same `run_manifest` as before FD-023. It
  holds by construction (the builder's and the lead's reading).
- **To run it later, as Tom suggested:** check out the commit this entry
  is made at (`d9cd4cf` plus this entry's own commit; see the commit
  message) in a separate worktree, `pool_set(N)` in a MATLAB that is
  free for an hour, `regression_check('tag', '<name>')` launched through
  a timer with a plain function handle (CLAUDE.md, "Launching a long run
  through a timer"), and read `data/regression_fast/<name>.result.txt`.
  No date is set for it.

**Also in this stretch** (after the 14:00 entry): three example scripts
with their own folders under `scripts/examples/` (`62d4ea4`, `1423a1f`,
`dbca1ce`, note `d9cd4cf`); `fig_example_timeseries` gained `lambda_K`
and `lambda_link` (`4cfcc9c`, its test extended); the timeline updated
(`fb838eb`).

**Verified (lead's MATLAB, code at `d9cd4cf`, 6 pool workers):** quick
suite 71 of 71 (673 s), which includes both ultrarapid tiers and the
four tolerance suites; stages tier exact (123 s). These cover everything
merged since `b466a98`: the spread in the preset, the changes to
`fig_example_timeseries`, and FD-023.

**Next:** plan block B with Tom. Before that or beside it: the Plan A
section 10 checklist, the to-do checkboxes, FD-007's closing line, a
timeline update.

## 2026-11-12 14:00 (session cc2136bc-6794-4ea6-962d-9eb831682265, continued: block A built; the essential run made; waiting to look at it with Tom)

**Tom's instructions during this stretch** (all in CLAUDE.md, the to-do
list or under the issue): mutation checks only for new arithmetic, short
and targeted; the plan's timeline in `docs/gantt`, for visibility only,
updated by an Opus worker after each merge; no `medium` run before block
C is done; an `essential` run speed in place of the `fast` run that was
to end Plan A, built with unit tests and the ultrarapid tiers only, an
overrun reported and not corrected; then block B is planned with him.
Main was pushed once at his request (`0bc35ca`); the manuscript repo was
not pushed.

**Issues touched:** FD-006 -> done; FD-015 -> done; FD-014 -> done;
FD-018 -> done; FD-007 -> open until Tom has seen the run (spread in the
preset `fd1fb99`); FD-023 opened -> done.

**Commits (this repo):** merges `2b455ff` FD-018, `7c3d6dd` FD-014,
`20bccd2`, `d2aefa7`, `b487051`, `1debb64`, `3e1bd04`, `a46e05c` FD-006,
`3c9a447` step 5, `b466a98` FD-015, `e155db9` and `889e25a`, `8665e35`
the timeline, `9c9c1f1` stimulus and W-spectrum figures, `cb55daa`
FD-023; `fd1fb99` the spread in the preset; `89ce3d4`, `71a965d`,
`3810bf0`, `ddb4da4` CLAUDE.md. Manuscript repo: `e691d84`, `a3524dc`.

**Done:** every build step of Plan A (steps 0 to 9), the display code
and both figure sets, the spread in the `mu7chain` preset, the essential
run speed, and one essential run of the bundle.

**Verified (lead's MATLAB, main):**
- After FD-015: anchor pass; `chain`, `stf_chain`, `spread` at rtol 0;
  quick 69 of 69; stages tier exact (at `b466a98` + `1a51e91`).
- After the preset gained the spread (`fd1fb99`): six preset and spread
  tests.
- After FD-023 (`cb55daa`): nine tests, both ultrarapid tiers exact.
- The essential run: 42 min 57 s on 12 workers (budget 35), all stages
  and nine of nine figure entries OK; `data/mu7chain_essential`,
  `figs/mu7chain_essential_4cond`.

**Not verified / known gaps:**
- **The quick suite, the stages tier and the full tier have not been run
  since `b466a98`.** Merged since then without them: the spread in the
  preset, `model_args` and the two extra figures in
  `fig_example_timeseries` (the worker ran the stages tier on its
  branch), and all of FD-023 (unit tests and ultrarapid only, by Tom's
  instruction).
- **The full regression tier of Plan A step 10 is still owed**, with the
  deliberate re-capture of its reference (retitled product panels, new
  `resolved_defaults` fields). The lead's decision: run it when the
  desktop MATLAB and the pool are free, before any block B building.
- The bundle has never run at `fast` with the spread in the preset; the
  preliminary `fast` run (`data/mu7chain_fast_prelim`) predates it.
- The essential run has 2 reps per level and 32 joint points: it shows
  the regime, not trends.

**Raised, not acted on:** the items listed under FD-015 and FD-023
"reported, not fixed"; the manuscript's existing large PNGs carry the
tile-seam export defect (FD-006, decision 7); `ISSUES.md` FD-022.

**Next:** look at the essential run's figures with Tom; then plan block
B with him. Before block B's building: the full tier and its reference.
Then the Plan A section 10 checklist and the to-do checkboxes.

## 2026-11-12 01:40 (session cc2136bc-6794-4ea6-962d-9eb831682265, continued: refactor and chain merged; steps 3 and 5 running)

**Standing instructions from Tom during this stretch** (in CLAUDE.md,
"Current work"): the lead carries Plan A through to completion without
stopping to ask, deciding and recording decisions in ISSUES.md or here;
rules written in advance are guides for judgement, so a tolerance may be
adjusted after an investigation that explains it, with the reason
documented.

**Issues touched:** FD-021 -> done; FD-004 -> done; FD-005 -> done;
FD-006 -> in progress (reservoir part); FD-007 -> in progress.

**Commits (this repo):** FD-021 `d3d1e82`..`964e8b2` merged `7d49430`;
references re-captured: ultrarapid `8d7d2c9`, stages `dfc93f0`, full
`cc51085`; FD-004 / FD-005 `2b5f6c2`..`97aad1c` merged in the commit
before `f5759cd`; `f5759cd` the equations file and the issue results;
`6727ee5`, `b05a94e` Tom's two standing instructions; `da9cd86`,
`08fa37a` Plan A 4.0 as built and the lead's decisions on the refactor.

**Done:**
- Step 0d: product depression and facilitation behind the route interface
  (`src/model/routes/route_model.m`, `route_product.m`).
- The three exact references re-captured once, each after the tolerance
  evidence and a loose comparison with the old one.
- Step 1: the chain as `route_pool`, its tests, `std_route_factor`.
- `Equations_stability_paper.md` states the chain.

**Verified (lead's MATLAB, merged main):**
- Refactor: tolerance tier pass against the anchor (worst pointwise
  4.8e-16 against 1e-12) and the pre-edit capture; quick 55 pass with the
  ultrarapid tier the one expected failure; band checks of the old rapid
  and stages references structurally clean.
- Full bundle on the refactored code (40.5 min analyses, 36 of 36
  figures): against the old full reference no structural difference; 605
  of 4583 leaves moved, median 5.7e-16; the 13 rows above 1e-9 were
  looked into and are eigenvalue ordering (the sets agree to 5.5e-11) and
  a 1e-12 quantity moving in its fourth digit.
- Chain: tolerance tier pass against the anchor; quick 57 of 57 with the
  ultrarapid tier byte-exact.

**Decisions by the lead** (details under the issues): the refactor's
three departures from the designed interface, its timing (0.97 to 1.05,
noise) and the `active_routes` workaround are accepted; the chain's STD
panel and its check 9 as built; the bundle is `mu7chain`, its presets
carry `stdSpread0p25` in their names before the spread exists; the full
reference was digested from a copy of the run without one locked folder.

**Not verified / known gaps:**
- **A file is locked by a process the lead could not identify:**
  `data/regression_fast/reference_fd021/replot_sensitivity_nov_12_26_00_39/figures/sensitivity_mu_EI_relative_f_3.fig`.
  It made `fig_sensitivity_analysis_allStd` fail its cleanup once (the
  figure pass was re-run and passed). Not the lead's MATLAB (no open file
  identifiers) and not its pool (released, still locked). The folder is
  left in place; delete `data/regression_fast/reference_fd021` when the
  lock is gone. If it recurs, look at what else reads `data/` (indexer,
  antivirus, another MATLAB).
- The full reference's reproducibility on the refactored code rests on
  one run; the next full run (step 10) is the second.
- The chain has no regression reference yet (step 5, running).

**Added 03:55, same session.** Merged since this entry was written: the
reservoir class (`4ebf27c`), the `mu7chain` presets and name maps
(`257e4f1`, stages reference `67de9b5`), `cfg.conditions` and
`select_conditions` (`3e1bd04`), the sweep figures and the two-condition
tau sweep (`1debb64`). Quick suite 59 of 59 after `3e1bd04`. Running:
the chain references (`matlab-fable-1`), the stage-data figures
(`matlab-opus-2`), and the preliminary `fast` run of the `mu7chain`
analyses (`matlab-opus-3`, second attempt, into
`data/mu7chain_fast_prelim`; the first died 25 minutes in because the
worker waited on a background task and its MATLAB exited; the worker
prompts now forbid that, `15813bb`).

**FOR TOM, a first look at the science, from the preliminary run.
Preliminary: `fast` mode (5 levels, 5 reps per level), the depression
spread not yet set, one run.** The 1-D sweep medians of the leading
exponent (`figs/prelim_wp1b/full_4cond/fig_sensitivity_medians/`) show
the chained MTS and the product MTS behaving differently:
- the product MTS (green) sits near -0.1 across almost every sweep, as in
  the current manuscript;
- **the chained MTS (blue) sits near 0 at the baseline network and goes
  positive in two sweeps**: toward +0.7 at low E:I neuron ratio, and to
  about +1.2 when the E-to-I weights are raised by 50 %. Elsewhere it
  stays within about 0.1 of zero and is flatter than 1TS.
- 1TS is at about +0.3 at the baseline in this run and -0.5 away from it.
So on this first evidence the chain holds the network near the transition
over much of the range but is less uniformly contracting than the
product, which is the direction the to-do list anticipated ("MTS results
may therefore differ from the current ones when rerun"; the chain's
depression is shallower than the product's at every rate). Whether the
paper's claim survives is for the `medium` runs and for Tom; nothing was
changed on account of this.

**Added 07:10, same session.** Merged since 03:55: the chain's
regression references (`3c9a447`), display packages 2, 3a and 3b
(`b487051`, `20bccd2`, `d2aefa7`) and the comparison figure FD-014
(`7c3d6dd`). Quick suite 64 of 64 and the stages tier exact after
`7c3d6dd`; the gate on `20bccd2` is running. Step 8 (chained
facilitation) is running on `matlab-fable-1`.

**The preliminary `fast` run of the `mu7chain` analyses finished**
(`data/mu7chain_fast_prelim`, 4.06 h on six workers, code of `763f53b`):
**all ten stages OK, and every stage holds all four conditions.** Sweeps
58 min, memory capacity 37, transient gain 92 (the long one: two
conditions with 4000 states), the rest under 12 each. Its tau sweep holds
the chain only and its `parameters.md` and illustration data predate two
fixes merged since; the final run of step 6 regenerates them.

**FOR TOM, the preliminary numbers. One `fast` run, no depression
spread yet; read as orientation, not as results.**

| Condition | Leading exponent at the baseline (median of 5) | Mean rate | Memory capacity (5 trials, mean and s.e.m.) | Leading exponent, noise on / off |
|---|---|---|---|---|
| No adaptation | +3.56 | 0.415 | 0.11 ± 0.01 | +3.69 / +3.86 |
| 1TS | +0.32 | 0.243 | 2.30 ± 0.33 | +0.28 / +0.54 |
| Chained MTS | +0.01 | 0.247 | 8.33 ± 1.03 | -0.13 / +0.08 |
| Product MTS | -0.13 | 0.238 | 14.21 ± 0.35 | -0.10 / -0.10 |

(Sources: the `mu_EE` 1-D sweep at the preset's value; the
memory-capacity summary; the Lyapunov-spectrum stage.) The chained MTS
sits between 1TS and the product on every measure: it holds the network
at the transition rather than clearly below it, and its memory capacity
is about 3.6 times 1TS's and about 0.6 of the product's. With the
1-D sweeps (earlier in this entry) this says the ordering no adaptation,
1TS, MTS survives the change of model, and that the chain's advantage
over 1TS is smaller than the product's was. The numerics gate fails
checks L and C for the chain at `fast`, as it does for the other
conditions and as CLAUDE.md says `fast` windows do; its Jacobian check
passes at 5e-11.

**Raised, not acted on:** the cleaner fix for `active_routes` (three
tests set `std_zero_floor` on the params struct); `route_pool` and
`route_product` each carry a copy of two small helpers; seven stages save
display titles with their data, so a retitled condition changes exact
references.

**Next:** review and merge, as they report: the reservoir class
(`matlab-fable-2`), the presets and bundle (`matlab-opus-2`; then
re-capture the stages reference for the retitled product condition), the
chain references (`matlab-fable-1`; re-capture on main, require
bit-identity). Then step 8 (chained facilitation, design in Plan A 4.6)
on the model lane, with the display work (FD-006, three Opus workers,
packages in the inventory note) beside it. Then FD-015, step 10, the
`fast` four-condition run, FD-014.

---

## 2026-11-11 19:45 (session cc2136bc-6794-4ea6-962d-9eb831682265, continued: steps 0a to 0c closed, 0d running)

**Issues touched:** FD-017 -> done; FD-016 -> done; FD-020 -> done;
FD-021 open -> in progress (step 0d briefed); FD-022 created (remove the
remnants of resuming a PSA run; open, not scheduled).

**Commits (this repo):** `68da56f` FD-016 (worker `matlab-fable-2`),
merged `fafd990`; `85bda9b`, `222a43c`, `6eeb904`, `dfc5da2` the tolerance
tier and its anchor (worker `matlab-fable-1`), merged `4dc3d84`; `988feae`
the mutation checks, merged `24e515b`; `ac4ab98`, `d1f1a0f` CLAUDE.md for
the sample seed, the timer lesson and the tolerance tier; `2054f0e`
FD-022; `5864ac2`, `d87ea6e`, `aa95aca`, `429101d` issue statuses, the
last one correcting `aa95aca`.
**Commits (manuscript repo):** `f409f1b` tolerances fixed.

**Done:**
- FD-016: `ParamSpaceAnalysis2.sample_seed`, set by `cfg.param_space_seed`.
- FD-020: the tolerance tier (`regression_tol_*`, 2370 leaves, 24 s, in
  the quick suite), two stable presets, the anchor; 55 mutations all
  caught by compared values; **tolerances fixed by Tom as proposed**.
- Tom's further decisions: short labels "SFA+STD" / "SFA+prodSTD"; figure
  layout is not a question for him; resume of a PSA run is not needed.

**Verified (lead's MATLAB, merged main):**
- After FD-017 and FD-016: quick 54 of 54; stages tier pass
  (`settings.n_workers` ignored); **analysis half of the full tier, tag
  `fd017`, 38 min on 9 workers: no value difference.** Its one row is the
  file `memory_capacity/working_changes.patch`, in the reference only
  because that stage of the reference run had a dirty tree.
- After the tolerance tier: quick 55 of 55 (314 s); the lead's capture is
  `isequaln` to the worker's anchor; zero-tolerance check passes on all
  leaves. Anchor blob `8f071b7a`; model class still blob `2b0118d4`.

**Not verified / known gaps:**
- The figure half of the full tier has not been run since FD-017.
- Two thin spots of the tolerance tier, left open by Tom's decision: the
  reservoir class is guarded only by memory capacity (1e-6), and the
  assembled Jacobian's facilitation and geomean blocks have one witness
  (the stored pointwise Jacobian). After step 0d merges, an anchor case
  can no longer be added from the untouched model class.
- The harness `regression_tol_mutate` was run 70 times by the worker and
  read by the lead, not run by the lead.

**Mistakes by the lead this session, so they are not repeated:**
- The first launch of the full tier did nothing for 30 minutes (a
  TimerFcn that used `evalc` with a `catch ME` inside an anonymous
  function). The right way is in CLAUDE.md.
- Tom answered one of two questions and said "proceed"; the lead took
  that as approval of its own recommendation to add anchor cases and
  briefed a worker. Tom corrected it; the worker was stopped, its
  worktree discarded, nothing committed. "Proceed" means the next step of
  the agreed plan.

**Raised, not acted on:** the rapid digest stores a copy of `params`
inside `lya_results`, so after the refactor the rapid reference will show
`missing` / `extra` keys as well as last-bit differences; handle at the
re-capture. `assert_route_redundancy`'s error message rounds the values
it prints, so two routes that differ by 1e-6 look identical. The earlier
entry's list still stands.

**Next:** when `matlab-fable-1` reports on step 0d (FD-021): read the
whole diff against Plan A 4.0; merge; `clear classes`; tolerance tier
against the anchor; quick suite (the ultrarapid tier is expected to fail
there, and only there); the timing table, to Tom if any path is more than
10 % slower; the loose-band check of the old exact references; then
re-capture the three exact references once from a clean tree, with
`settings\.n_workers$` stored as an ignore pattern, and say why in the
commit. Then step 1 (the chain, FD-004 and FD-005).

---

## 2026-11-11 17:10 (session cc2136bc-6794-4ea6-962d-9eb831682265, Plan A execution begins; entry written mid-session)

**Issues touched:** FD-017 open -> in progress -> merged (set to done when
the full-tier gate below reports); FD-020 and FD-021 written as full
issues; FD-020 open -> in progress (step 0b); FD-016 open -> in progress;
FD-007 and FD-018 reworded.

**Commits (this repo):** `53000f5` Plan A 4.0, FD-020 / FD-021, 4.6
outline; `5cf8cd8`, `6ed8476`, `f0b0941` Plan A 4.6 in full, Tom's
answers, the facilitation parameter values; `e737f68` the step 2 inventory
(worker `matlab-opus-1`); `7f52b12`, `96f1806` Tom's figure decisions;
`ce771b7` FD-017 (worker `matlab-fable-1`), merged as `ff0bd02`; `a5c5911`
CLAUDE.md, Plan A and the six worker prompts for the pool module;
`33480de`, `f6ae523` issue statuses with gate results.
**Commits (manuscript repo):** `6426c5f`, `6f2ec58`, `a1a4913`, `f76f198`
decisions into the to-do list; `cff93d0` the worker-agents note.

**Done:**
- Tom approved the execution plan (the route interface, FD-020 and FD-021
  as issues, the sequence). His decisions, all in the to-do list: state
  order kept; route models as function files in `src/model/routes/`;
  chained facilitation extends `route_pool`; the tau sweep runs both MTS
  conditions; facilitation ceiling jittered on `G - 1`; coupled
  facilitation allowed without depression; facilitation values (G 5,
  `tau_fac` tied to `tau_rel`, `tau_dec` 1.5 s, `tau_h` 0.5 s, spread
  0.25); product MTS green `[0 0.7 0]`; both figure versions for every
  three-condition figure, the single-neuron one included; four-condition
  layouts need not be polished; short labels "SFA+STD" and "SFA+prodSTD";
  layout is not a question for Tom.
- Step 0: pre-flight and the docs above.
- Step 0a: the pool module (`src/util/pool_*.m`), every pool call site
  routed through it, `restart_parpool` deleted, both entry points refuse
  without an allocation.
- Step 2: the display and conditions inventory,
  `docs/notes/Inventory_chain_display_and_conditions_2026-11-11.md`.

**Verified:**
- Pre-flight on `53000f5`: quick 53 of 53, 297 s.
- FD-017 on merged `ff0bd02`, lead's MATLAB: quick 53 of 53 (247 s, pool
  10); `test_pool_module` pass (53 s, session left as found); stages tier
  pass on pool 12 with `settings.n_workers` ignored; a second session
  (`matlab-opus-1`, pool 2) ran `pool_status` and listed both, 12 of 12,
  no warning. The lead read the whole diff.
- `SRNNCellTypePairs.m` is still blob `2b0118d4`, the one the FD-003
  references were made from.

**Not verified / known gaps:**
- **The analysis half of the full tier is running** (tag `fd017`, pool 6,
  started 17:02; result in `data/regression_fast/fd017.result.txt`). The
  figure half is skipped for FD-017 by agreement with Tom: the module
  changes no figure code.
- The pool module's non-Windows paths are untested.
- The facilitation section 4.6 is hand-derived, unsimulated.
- FD-020 (`matlab-fable-1`, pool 3) and FD-016 (`matlab-fable-2`, pool 3)
  are running and unreviewed.

**Raised, not acted on:**
- **`settings.n_workers` is a compared leaf** in the stages and full
  references, captured on 14 workers; the lead passes an ignore pattern
  until the re-capture after step 0d stores it.
- **Serial differs from a pool run at round-off** (466 leaves of the
  stages tier, 1e-13 to 1e-15), so the stages and full tiers need a pool
  up. Predates FD-017.
- **Worktrees start from `origin/main`**, so briefs begin with
  `git merge --ff-only main`. Nothing is pushed (Tom's call).
- The full tier takes 50 min; Tom asked whether 20 is possible. Measured
  breakdown and two options (cheaper figure export in the regression
  bundle; a run mode below `fast`) were discussed, nothing decided. It
  would be its own issue.
- From the workers: `write_run_parameters_md` prints only the first
  condition's synapse config and calls it common to all; seven stages
  freeze display titles at compute time; `run_overnight_queue`'s
  pre-flight does not check the pool allocation; `fig_to_do_in_future.md`
  and two archived scripts ask for 13 workers; nine crashed jobs sit in
  the `Processes` profile's job storage and are announced on every pool
  start; `wait_for_parpool` and `replot_sensitivity` print with bare
  `fprintf`.
- Citation check owed: release probability 0.2 and 1.5 s (Mongillo et al.
  2008, from memory); `tau_h` has no source.

**Next:** read `fd017.result.txt`, set FD-017 to done. Review and merge
FD-016 and FD-020 as they report; the lead re-captures the tolerance
anchor on merged main and requires bit-identity with the worker's. Then
step 0c (mutation checks), the tolerances to Tom, step 0d.

---

## 2026-11-11 15:10 (session 1766c926-8e9d-42f1-ba3a-5851de78596b, scripts/paper archive)

**Issues touched:** none. Tom asked which `scripts/paper` files produced the
manuscript's figures and to archive the rest; this is an exception to the
deferred reorganisation, recorded in the to-do list and in `CLAUDE.md`. He
then asked for the STD-matching bundles back and for `reproduce_paper_run`
to run the manuscript's run.

**Commits:** this repo, `d477013` scripts/paper: archive the 22 config/run
pairs the manuscript's figures do not use; then "reproduce_paper_run runs
the manuscript's bundle; STD-matching bundles back out of the archive".
Manuscript repo, `9a55969` and "To-do: STD-matching bundles stay in
scripts/paper; reproduce_paper_run runs the manuscript's bundle".

**Done:** 36 files (18 `*_config.m` / `*_run.m` pairs) are in
`scripts/paper/archive/`, moved with `git mv`, contents unchanged (44 were
moved at first; the 8 files of `stdScaled_fast`, `stdUsage_fast`,
`stdUsage_med`, `stdSingleMatched_fast` went back, being live for block A).
Seventeen `.m` files stay: the manuscript bundle (`mu7revisedMedium_config`
/ `_run`, `run_all_paper_analyses`, `make_all_paper_figures`,
`grouped_figure_registry`), the regression bundle, the STD-matching
bundles, and `paper_config` with `reproduce_paper_run`. The three `.md`
notes were left where they are. `reproduce_paper_run.m` now passes
`mu7revisedMedium_config()` to both entry points (it ran `paper_config()`,
the mu8p25 network); README and `CLAUDE.md` say so.

**Verified:** in MATLAB, all 25 `*_config` functions return the same preset
names before the move, after it, and after the move back; all 53 `.m` files
resolve by name to where they now sit. `test_mu7revised_bundle` and
`test_run_modes` pass in the final state; `test_verbose_levels`,
`test_preset_golden` and `test_preset_conditions` passed after the first
move. `reproduce_paper_run` was run on this machine: it built the
mu7revisedMedium cfg (medium, `data/mu7revisedMedium`,
`figs/mu7revisedMedium`) and stopped at
`run_all_paper_analyses:TargetNotEmpty`, as intended where the manuscript's
run already exists; `git status` shows nothing written under `data/` or
`figs/`. Code Analyzer: no issues.

**Not verified / known gaps:** `reproduce_paper_run` has not been run
through (7 h at medium; Tom's to start, and it needs
`data/mu7revisedMedium` moved aside first). No regression tier was run (no
file a tier reads was moved or edited). No archived `*_run.m` was executed.
A MATLAB session started before the move needs `setup_paths` again.

**Raised, not acted on:** `paper_config` still names the mu8p25 network, so
a bare `run_all_paper_analyses()` / `make_all_paper_figures()` is not the
manuscript's run; the README and `CLAUDE.md` sections that call it "the one
file to edit" describe that default. `README_mu7revised.md` mostly
describes archived bundles.

**Next:** unchanged from the entry below.

---

## 2026-11-11 (session 7ec5eb22-1e10-4e89-8903-1803563a876a, planning, second half)

**Issues touched:** FD-020 (tolerance tier) and FD-021 (refactor) named
under "To be planned"; FD-004, FD-005, FD-015, FD-018 reworded (no
bit-identity on the model's arithmetic); FD-017 gained a note on the agent
prompts. No code changed, so no regression tier was run.

**Commits (this repo):** `81f32e5` Plan A: generalise behind a tolerance
gate; pool module, then tolerance tier, first; `cb764a1` CLAUDE.md, README:
align with the revised Plan A; `6a463b9` CLAUDE.md, README, Plan A: how
ISSUES, WORKLOG and the worker agents are used; `e891de1` Worker agents:
stop opening the default pool profile; describe the pool module; `74abae4`
Docs: no dates govern the work; 1TS has no clamped variable; four
conditions, three in the paper; `849e591` ISSUES: bit-identity on the
model's arithmetic is decided against; FD-020, FD-021 named.
**Commits (manuscript repo):** `96cf126` To-do: general code behind a
tolerance regression; build order for block A; `6190c2f` To-do: how the
issues file, the worklog and the worker agents are used; `71ec7d9` Worker
agents note: pools after AutoCreate off and Just1 as default profile;
`4ea83c8` To-do: remove the dates; 1TS without a clamped variable; four
conditions analysed, three shown; stale lines; `57fff5a` To-do: the
tolerance tier and the refactor are FD-020 and FD-021.

**Done:** Tom's decisions, written into Plan A, CLAUDE.md, README, ISSUES,
the to-do list, the six agent prompts and `MATLAB_worker_agents.md`:
- the code is general, behind one route interface; this replaces "branch,
  do not generalise";
- a tolerance regression tier in three layers, with an anchor from the
  untouched model class, mutation checks on it, and the exact references
  re-captured once after the refactor;
- build order: pool module, tolerance tier, mutation checks, refactor,
  chain, the chain's references, chained facilitation, spread;
- 1TS carries no reserve variable (removed, not clamped); the same for
  facilitation;
- four conditions in every analysis, three in the paper; chained MTS takes
  product MTS's colour and position, product MTS is green in a fourth
  column;
- no dates in the repos' documents; quality first;
- worker prompts never open the default profile (`pool_set(N)` if present,
  else `parpool('Processes', N)`).

**Verified:** after the compaction the lead re-read the plan, the issues,
the to-do list, the facilitation note, the synapse sites of
`SRNNCellTypePairs.m` (`compile_synapse_config`, `get_params`, the layout,
`dynamics_fast`, `compute_Jacobian_fast`, `jacobian_times`, `route_fields`,
`unpack_and_compute_states`), `regression_compare` and
`regression_rapid_run`. Both trees clean; the model class is untouched.
Tried to start `matlab-opus-1`: "Agent type not found".

**Not verified / known gaps:** the worker agents do not load in this
session (it was started in the manuscript repo; an exit and resume did not
load them), so a fresh session started in FractionalReservoir is needed
before step 0a. The rewritten agent prompts are untested on a worker. Not
yet written: the route-interface design, the facilitation design section,
FD-020 and FD-021 as full issues. The tolerances (1e-12 pointwise, 1e-9
stable end to end) and the 10 % slowdown limit are the lead's proposals.
Nothing pushed (this repo 6 ahead of origin before this commit, the
manuscript repo 5).

**Raised, not acted on:** (1) The route interface must be one local system
per route: chained facilitation puts g in the b1 release term and a calcium
trace drives g, so an "std block" and an "stf block" cannot stay separate.
Whether the state vector keeps today's ordering (all b, then all g) or
becomes contiguous per route is Tom's to decide. (2) `regression_compare`
already takes `rtol` / `atol`, but compares digest statistics (sum,
weighted sum, min, max), not elements; the pointwise layer should compare
element by element and report the largest difference per leaf. (3) Carried
from earlier: `build()` reseeds the global RNG; `close all` in two tests
and apparently in `run_sensitivity_analysis`; stale pointers in
`srnn_param_preset.m:119` and three example headers; `run_all_tests('slow')`
not rerun since the regression tests joined.

**Next:** plan mode with Tom: the route-interface design into plan
section 4, FD-020 and FD-021 as full issues, the facilitation design
section; Tom's go; then a fresh session in FractionalReservoir (check
`/agents`) and step 0a (FD-017).

---

## 2026-11-11 (session 7ec5eb22-1e10-4e89-8903-1803563a876a, planning; written before compaction)

**Issues touched:** FD-016, FD-017, FD-018 created; FD-019 added to "to be
planned"; FD-007, FD-009, FD-015 revised. No code changed, so no regression
tier was run.

**Commits (this repo):** `6b3d874` Plan A written; `ab02708`, `caf6744`,
`172f38b`, `ebb0b68` Plan A revised with Tom's answers; `77ae6b0`, `e806fb2`
issues; `65b7832` the facilitation options note.
**Commits (manuscript repo):** `05c4aef`, `5f8c499`, `7221748`, `d0c4e2e`,
`4563473` (to-do list, CLAUDE.md pointer, equations file, worker-agent note).

**Done:** `docs/Plan_A_chained_vessicles.md`, the implementation plan for
block A, and Tom's decisions on it, all written into the plan and the to-do
list:
- reserve refill 5 s; chained MTS named `sfa3_stdc2`;
- spread allowed on chain, one-component and product routes; set in the
  preset (`std_spread`), condition names unchanged;
- four conditions analysed, two figure sets per run (three- and
  four-condition), chained MTS takes product MTS's colour, product MTS green;
- agents never run `medium` or larger;
- the joint sample gets an optional seed (FD-016);
- all pool handling goes through a `pool_*` module with the session's
  allocation in an environment variable (FD-017), **built first**;
- chained facilitation (option C of the note) is built after chained
  depression, for a later paper (FD-018);
- working arrangement: the lead orchestrates and merges, at most two Fable
  5.2 and three Opus 5.5 medium workers build.

**Verified:** by a subagent in the lead's MATLAB: an environment variable is
private to the MATLAB process and survives `clear functions`; pool workers
copy it once at pool start and never see a later change; a pool worker is
identifiable from the OS by `-parallelserver` and its parent process id.
Checked directly: `parallel.Settings.Pool.AutoCreate` is off and
`parallel.defaultProfile` is `Just1` (one worker).

**Not verified / known gaps:** the facilitation note's derivations were not
all checked by the lead and none of its options was simulated. `clear all` /
`clear classes` on the client were not tested against the environment
variable. The worker agents are not loaded in this session (it predates
`.claude/agents/`); Tom is restarting the session.

**Raised, not acted on:** until FD-017 exists, code that opens the default
profile misbehaves (`restart_parpool` opens one worker; three stage
functions and `wait_for_parpool` error), so `test_regression_stages` and the
full bundle need a `Processes` pool opened by name first. Tom's
licence-holding one-worker pool was not running when checked.

**Next:** after the restart, the lead re-reads the plan and the code, asks
Tom any remaining questions, and waits for go. Then Plan A step 0a (FD-017).

---

## 2026-11-10 22:18 CST (session ceb409cc-a8b9-485a-83e9-993fc3383d2f)

**Issues touched:** none. Tooling for the working arrangement, at Tom's
request: can several subagents run MATLAB at once?

**Commits:** `1be5011` six MATLAB worker agents (this repo, force-added
under the gitignored `.claude/`); `5cb7e53` usage note and CLAUDE.md pointer
(manuscript repo). The reasoning and the wrong turn are in `1be5011`.

**Done:** `.claude/agents/matlab-fable-1..3` (Fable 5.2) and
`matlab-opus-1..3` (Opus 5.5), medium effort, each with a private MATLAB
through its own inline MCP server. Usage note:
`../StochasticPlasticDynamicalSystemPaper/docs/MATLAB_worker_agents.md`.
No source, test or fixture was touched.

**Verified:** from scratch space. Ordinary subagents share the lead's one
MATLAB (same pid, workspace and working folder; calls queue). Two instances
of one worker type share a MATLAB and overwrite each other. Two differently
named workers ran concurrently in separate MATLABs. The installed
`matlab-fable-1` and `matlab-opus-1`, spawned together with `pool: 2`, ran
on the right models, each opened and closed a 2-worker pool, and left no
process behind.

**Not verified / known gaps:** all six at once; desktop display mode; a
worker resumed after finishing; a job longer than the 30-minute call limit.
A session that was running before `.claude/agents/` existed must be
restarted to see the agents. With `AutoCreate` on, a worker briefed
`pool: 0` can still acquire the default pool by reaching a `parfor`.

**Raised, not acted on:** (1) turning `parallel.Settings.Pool.AutoCreate`
off machine-wide would close that gap but changes the desktop MATLAB too;
Tom to decide. (2) This repo's CLAUDE.md does not mention the worker agents
or the pool budget; the pointer went into the manuscript repo's CLAUDE.md as
asked. (3) The local cluster keeps jobs 1 to 9 "because they contain crash
dump files" (printed on every pool start). (4) The agent files hold this
workstation's paths.

**Next:** nothing owed. Regression tiers were not run: no code they cover
changed.

---

## 2026-11-10 21:40 CST (session 7ec5eb22-1e10-4e89-8903-1803563a876a, continued)

**Issues touched:** FD-001 in progress -> done; FD-002 open -> done; FD-003
open -> done; FD-008 dropped; FD-015 created.

**Commits (this repo):** FD-001 `ba0508c`, `a356bd4`, `32bbf5e`, `155b5ef`
(by a subagent), closed in `7793b6f`. FD-002 `a24334b`. FD-003 tooling
`7fcf533`, `10879e1`, `cae664d`; references `bef29cb` (ultrarapid),
`c6b71ec` (full), `58ed2ce` (stages). Issues list `5057e16`, `1cb82de`.

**Commits (manuscript repo):** chain parameters and implementation
decisions `7897083`; strength matching settled `7d083ac`; depression spread
`4756b8c`, `e7ce1df`.

**Done:**
- Test audit: 58 tests, all passing, behind `run_all_tests`. Four tests were
  broken on the test side and fixed; five scripts that asserted nothing were
  removed; three tests added.
- Regression bundle: the manuscript network at n = 100 with every stage and
  figure (`regression_fast_config`, `regression_fast_run`).
- Regression in three tiers, each with a saved reference made before any
  change to the model class: `test_regression_rapid` (36 s),
  `test_regression_stages` (2 min), `test_regression_bundle` (about 50 min).
- Decisions recorded in the to-do list: both depression models supported;
  1TS has no reserve variable; reserve size 2 and reserve refill 10 s;
  1TS and MTS not strength-matched at steady state; a per-neuron log-normal
  spread of 0.25 on the chain's time constants and reserve size, default off.

**Verified:**
- `run_all_tests('quick')`: 53 of 53 passed in 262 s, run at the end of the
  session with the regression presets and tests in place.
  `run_all_tests('slow')`: 6 of 6 passed earlier (subagent, before the
  regression tests were added).
- Each regression tier run twice on the same code: ultrarapid bit-identical;
  stages bit-identical apart from wall-clock fields; full (two complete
  analysis runs, 31.7 and 40.5 min) bit-identical apart from wall-clock
  fields, the commit in the manifest, and the joint sample.
- The full reference against the second run: no differences.
  `test_regression_rapid` and `test_regression_stages` pass against their
  references.
- The comparison catches a 1e-12 change to one element of a million-element
  array (after a hash was added; the first version did not).
- The regression preset differs from the manuscript preset in four size
  fields only; conditions are identical.

**Not verified / known gaps:**
- `run_all_tests('slow')` has not been rerun as a whole since the
  regression tests were added to it (it now includes the 50-minute full
  tier). `test_regression_stages` was run on its own and passed;
  `test_regression_bundle` has not been run through the runner.
- The full tier's figures half has run once, not twice. Figures are compared
  by file name only, in every tier.
- No tier covers the joint parameter-space sample (see below).
- The full tier takes about 50 minutes; a smaller run mode would shorten it
  but means editing every stage function.

**Raised, not acted on:**
- **The joint parameter-space sample is not reproducible.**
  `ParamSpaceAnalysis2` calls `rng('shuffle')` before `randperm`
  (`ParamSpaceAnalysis2.m`, near line 2611), so the 128 sampled grid points
  are drawn from the clock and differ on every run, including the
  manuscript's. A seed option would make them repeatable.
- `SRNNCellTypePairs.build()` leaves the caller's global random stream
  reseeded (`generate_external_input` calls `rng(seed)` without restoring).
- `run_sensitivity_analysis` appears to call `close all` (read, not run),
  and two tests call it mid-run, so running the suite closes open figures.
- A comment at `srnn_param_preset.m:119` and three `scripts/examples`
  headers point at test files the audit removed.
- Git's background repack failed twice with "Permission denied" on a pack
  file during commits. The commits themselves succeeded.

**Next:** planning with Tom. The model class has not been touched. FD-004
(chained-pool depression) is the next piece of work, then FD-005, FD-015.

## 2026-11-10 18:31 CST (session 7ec5eb22-1e10-4e89-8903-1803563a876a)

**Issues touched:** created FD-001 to FD-007 and the "to be planned" list;
FD-001 open -> in progress.

**Commits (this repo):** `db48b4c` codebase map; `abe39aa` CLAUDE.md current
work; `8275a76`, `a0485d0`, `020bce3`, `810c31f` the four demonstration
scripts in `scripts/explorations/adaptation_normalization/`; this commit
(ISSUES.md, WORKLOG.md, CLAUDE.md).

**Commits (manuscript repo):** the to-do list, the title change, the
equation build-up in Methods, `adaptation_normalization.md`, and the
chained-pool decision (`7f5dae7`).

**Done:**
- Brian's feedback turned into `final_draft_to_do.md` (blocks A to G).
- Decision on block A: chained vesicle pools for depression, 1TS as the
  chain with no reserve. Both the product and the chain will be supported in
  the model class, product as the default.
- Read the depression code paths in `SRNNCellTypePairs` to confirm the chain
  fits the existing per-route state layout.
- Set up this tracking (ISSUES.md, WORKLOG.md).

**Verified:** the four demonstration scripts run through the MATLAB MCP and
pass `check_matlab_code`; the chain's closed-form steady state matches a
long integration to about 1e-12.

**Not verified / known gaps:**
- No model code has been changed. The chain exists only in the
  demonstration scripts.
- The state of `scripts/tests/` is unknown (FD-001).
- The reserve-size and time-constant values for the chain are choices made
  for the model, not taken from checked sources.

**Raised, not acted on:**
- The chain's two conditions are nested but not matched in strength; a
  frozen-reserve control would answer "is it simply more depression". Open
  decision in the to-do list.

**Next:** FD-001 (test audit, by a subagent), then FD-002 and FD-003 (fast
regression bundle and its reference), then stop for planning with Tom.
