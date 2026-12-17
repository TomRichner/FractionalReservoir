# Issues: code work toward the final draft

The list of discrete pieces of work in **this repo** needed for the final
draft of the manuscript. Started 2026-11-10.

## How this file is used

Three documents, three jobs:

| Document | Answers | Lives in |
|---|---|---|
| `../StochasticPlasticDynamicalSystemPaper/docs/final_draft_to_do.md` | **What and why.** The feedback, the decisions, the manuscript-level tasks (blocks A to G). | manuscript repo |
| `docs/ISSUES.md` (this file) | **What exactly, in the code.** One entry per piece of work that can be finished and checked. | this repo |
| `docs/WORKLOG.md` | **What happened, session by session.** What was done, what was verified, what is next. | this repo |

Rules:

- **One issue is one checkable piece of work.** It names the to-do block it
  serves, what "done" means, and what it depends on. If an issue cannot be
  given an acceptance test, it is not ready and stays in "To be planned".
- **Issues are created by planning with Tom**, not on an agent's own
  initiative. A defect noticed during other work is raised (in the reply and
  in the worklog) and becomes an issue only when Tom agrees. This is the
  repo's scope rule.
- **Status is one of:** `open`, `in progress`, `blocked` (say on what),
  `done` (give the commits), `dropped` (say why). Update the status in the
  same commit as the work, or in the commit that closes the session.
- **IDs are permanent.** `FD-001`, `FD-002`, ... Never renumber or reuse; a
  dropped issue keeps its number.
- **Manuscript text is not tracked here.** Edits to `Manuscript5.md` are
  tracked in `final_draft_to_do.md`. An issue here ends at "the run exists
  and the figure is on disk".
- **Decisions are not recorded here.** They go in `final_draft_to_do.md`; an
  issue links to the block that holds the decision.
- **Reasoning stays in commit messages**, as before. An issue's "Result"
  line points at commits; it does not restate them.

A lead agent orchestrates and worker agents build (TR, 2026-11-10; the
earlier arrangement, one agent doing all the building, was dropped the same
day). The lead reviews, runs the regression gates and merges. Who builds
which issue, in what order, is in `docs/Plan_A_chained_vessicles.md` for
block A.

## Order

Dependencies, not priority:

```
FD-001 test audit ─┐
FD-002 fast regression bundle ─┴─> FD-003 regression reference
        FD-017 pool module ──> FD-020 tolerance tier ──> FD-021 refactor
        FD-021 ──> FD-004 chained-pool STD ──> FD-005 chain unit tests
        FD-004 ──> FD-018 chained facilitation ──> FD-015 per-neuron spread
        FD-004 ──> FD-006 display and reservoir code
        FD-004 ──> FD-007 chain presets ──> FD-009 reruns
```

FD-003 and FD-020 come before any change to the model class: their
references have to be captured from the code as it stands.

**Decided against, 2026-11-11 (Tom): "bit-identical" as the requirement
on existing behaviour.** Issues FD-004, FD-005, FD-015 and FD-018 were
first written to require that the product model and existing presets
stay bit for bit as they were, and the plan turned that into leaving the
product code textually untouched and branching per model. Tom rejected
it: it put the convenience of a byte-exact test ahead of clean, general
code. The requirement is now that existing behaviour gives the **same
numbers to round-off, shown by the tolerance regression tier** (FD-020;
Plan A, sections 2 and 6). Byte-exact comparison remains the gate only
for changes that should move no number at all (the pool module, configs,
figures), and the exact references are re-captured once after the
refactor (FD-021). Do not reintroduce a bit-identity requirement on the
model's arithmetic.

## Issues

### FD-001 Audit the existing tests

- **Status:** done (2026-11-10)
- **Serves:** all blocks (the safety net for everything below)
- **What:** `scripts/tests/` holds about 60 files of uncertain state. Run
  every test, classify each as passing, failing because the test is stale,
  or failing because the code is wrong. Remove stale tests. Write missing
  ones for the current pipeline (`SRNNCellTypePairs`, `SRNN_ESN_reservoir`,
  `ParamSpaceAnalysis2`, presets).
- **Done when:** every remaining test passes or has a recorded reason; a
  single entry point runs them all and prints a summary; the audit's
  findings (including any real defects found, not fixed) are in the worklog.
- **Depends on:** nothing.
- **Result:** commits `ba0508c` (entry point), `a356bd4` (removals),
  `32bbf5e` (test fixes), `155b5ef` (new tests). All 58 remaining tests pass.
  `run_all_tests('quick')` is 52 tests in about 3.5 minutes;
  `run_all_tests('slow')` is 6 tests in about 18. No defect was found in
  `src/`: the four failing tests were all wrong on the test side. Five
  run-and-plot scripts that asserted nothing were removed. Three tests were
  added (`test_std_product_model`, `test_pairs_reproducibility`,
  `test_psa_pairs_end_to_end`) and `test_sample_hold_mc` was ported to the
  current reservoir class. Done by a subagent; its findings and the gaps it
  listed are in the worklog entry of 2026-11-10.

### FD-002 Fast regression bundle

- **Status:** done (2026-11-10), but slower than intended; see Result
- **Serves:** all blocks
- **What:** a preset and a config that exercise the same stages as the
  manuscript's bundle (`mu7revisedMedium`) on a network small and short
  enough to run in minutes. The existing `fast` mode takes about 67 minutes
  for the full pipeline, which is too slow to run before and after every
  change.
- **Done when:** the bundle runs end to end without error; its wall time is
  recorded; it follows the existing bundle conventions.
- **Depends on:** FD-001 (so the preset fixture and tests are in a known
  state before a preset is added).
- **Result:** commit `a24334b`. Four presets (`regression_pairs_*`,
  `single_neuron_regression`: the manuscript network at n = 100, indegree =
  20), `regression_fast_config(tag)` and `regression_fast_run(tag)`. First
  run, tag `reference`: all ten analysis stages OK in 31.7 min and 36 of 36
  figures OK in 18.3 min, so about 50 min, not minutes. The 1-D sweeps
  shrank with the network; the joint sample (9 min), memory capacity (6 min)
  and numerics (4 min) are sized by run mode, which a config cannot change.
  A smaller run mode would cut it but means editing every stage; not done.

### FD-003 Regression references and comparison tests, in three tiers

- **Status:** done (2026-11-10)
- **Serves:** all blocks
- **What:** TR, 2026-11-10: the regression has to be faster, so tiers.
  **Ultrarapid** (`regression_rapid_run`, about 35 s): the three classes
  called directly, no stage functions. **Stages** (`regression_stages_run`,
  2 min): three stage functions and four figures. **Full**
  (`regression_fast_run`, about 50 min): every stage and figure of the
  FD-002 bundle. All are reduced by the generic `regression_digest` and
  compared by `regression_compare`.
- **Done when:** each tier has a tracked reference made from a clean tree;
  its check passes on unchanged code; and two runs on the same machine show
  how reproducible it is, with any ignore patterns set from that.
- **Depends on:** FD-002.
- **Result:** tooling `7fcf533`, `10879e1`, `cae664d`. References, all made
  from a clean tree before any change to the model class:
  - ultrarapid `bef29cb`: 994 leaves, exact, no ignore patterns; two runs
    bit-identical; `test_regression_rapid` passes in 36 s (quick suite).
  - stages `58ed2ce`: 1245 leaves and 18 files; wall-clock fields ignored;
    two runs otherwise bit-identical; `test_regression_stages`, 2 min
    (slow list).
  - full `c6b71ec`: 4583 leaves, 176 run files, 183 figure files; a second
    complete analysis run was bit-identical apart from wall-clock fields,
    the commit recorded in the manifest, and the joint parameter-space
    sample; `test_regression_bundle`, about 50 min (slow list).
  The joint sample is NOT covered: `ParamSpaceAnalysis2` seeds it with
  `rng('shuffle')`, so its 128 points differ on every run. Raised, not
  changed.

### FD-004 Chained-pool depression in `SRNNCellTypePairs`

- **Status:** done (2026-11-12)
- **Serves:** block A
- **What:** add the chained vesicle-pool model as an opt-in per route beside
  the current product, which stays the default and gives the same numbers
  to round-off. Built as a second implementation of the route interface
  that FD-021 puts in place, not as a branch at each site. A route with
  one component is the 1TS condition: equivalent to the reserve held full,
  implemented with no reserve variable. Equations (C1) to (C3) in the manuscript repo's
  `adaptation_normalization.md`. Touches the route configuration, the
  dynamics, the analytic Jacobian, the matrix-free Jacobian product, the
  state unpacking, and the route signature. `std_zero_floor` is refused for
  chain routes.
- **Done when:** FD-005's tests pass; the tolerance tier (FD-020) passes
  against its anchor; and the exact references re-captured after FD-021
  pass unchanged (adding a model must not move a number on routes that do
  not use it).
- **Depends on:** FD-003, FD-020, FD-021.
- **Result:** worker `matlab-fable-1`, commits `2b5f6c2`..`97aad1c`, merged
  as the commit after `cc51085`. `src/model/routes/route_pool.m` (registry
  name `pool`); a route asks for it with `std.model = 'chain'`. The four
  class functions that call the interface were not edited. New:
  `params.std_chain`, `params.std_n2`, `SRNNCellTypePairs.std_route_factor`,
  a `signature` in `route_fields`. On merged main, lead's MATLAB:
  tolerance tier pass against the anchor (720 new leaves reported, the
  route signatures; none failed); quick 57 of 57 with the ultrarapid tier
  byte-exact, so no number moved on a route that does not use the chain.
  The chain is stated in `docs/EquationsParametersDocs/Equations_stability_paper.md`.
  At the manuscript size the chain costs what the product costs in
  `dynamics_fast` and `jacobian_times`, and a third of it in the assembled
  Jacobian. **Decisions by the lead** (reasons in the merge commit):
  1. The class's STD panel now draws the factor in force for a product
     route with the geometric mean or the zero floor (it drew the raw
     product). Accepted; a plain product route is unchanged.
  2. `tau_rec(2) > tau_rec(1)` is not required of a chain route.
  3. `std = struct('model', 'product')` with no other field is treated as
     no depression, as a fieldless struct always was. Left.
  **Passed on:** `tau_b_rel` holds ONE value on a chain route, so outside
  code that indexes it by component errors there (FD-006); the reservoir's
  `route_signature` cannot yet tell a chain from a product (the reservoir
  job); `std_route_factor` needs one row per presynaptic neuron once
  parameters differ per neuron (FD-015 and FD-006 must respect that);
  `route_product` should get a `depression` handle so `std_route_factor`
  is one call (given to the next model-lane job).

### FD-005 Unit tests for the chain

- **Status:** done (2026-11-12)
- **Serves:** block A
- **What:** analytic Jacobian against finite differences; Jacobian product
  against the assembled Jacobian; a very large reserve reproducing the single
  pool; steady state against (C4); default routes unchanged (the regression
  gates of FD-004, not a bit-identity test here); a
  one-component route identical under either model.
- **Done when:** all pass and are in the FD-001 entry point.
- **Depends on:** FD-004 (written alongside it).
- **Result:** `scripts/tests/test_std_chain_model.m` (quick suite, about
  20 s) and the pool model's entries in `test_route_models`; merged with
  FD-004. Plan A section 5's nine checks, plus: the full branch of
  `jacobian_times` on a network; `routes_identical` false between a chain
  and a two-component product route with the same time constants; the
  legacy delegations error on a chain route; a chain model reproduces bit
  for bit. A transposed 2 x 2 in the assembled Jacobian fails this test
  and passes the three older Jacobian tests (shown by hand by the worker,
  reverted). "A one-component route identical under either model" is met
  by the `n2 = 1e12` check, since a chain needs two pools. **Decision by
  the lead on check 9:** the three estimators are asserted to agree within
  0.2 on a small chain network, with a Liouville check added, not "as
  well as on a product network of the same size": every small chain
  network is stable with its leading exponent at the edge of a slow band,
  where finite-time exponents depend on the initial basis. A chaotic chain
  network large enough for that comparison is part of the chain's
  reference job (Plan A step 5).

### FD-006 Display and reservoir code for the chain

- **Status:** in progress. Merged: the reservoir class (`48d9ddd`, merge
  `4ebf27c`); `cfg.conditions`, `select_conditions` and the pass-through
  in `make_all_paper_figures` (`85d601d`, merge `3e1bd04`); the sweep
  figures and the two-condition tau sweep (`9c3f0de`, merge `1debb64`);
  the stage-data figures and the depression-factor sites (`f8584c7`,
  `e089e9d`, merge `b487051`); the analytic depression figures and the
  generated tables (merge `d2aefa7`); the grouped main figures (merge
  `20bccd2`); the integration pass (`41ac6b1`, `0c706f5`, merge
  `a46e05c`). **Done 2026-11-12**, except the two placeholders named
  under "Result".
  **Decisions by the lead:**
  1. *The reservoir's time-series depression panel still multiplies the
     factors of a type's routes together* (so two identical routes draw
     the factor squared). Left: every product network draws it so today,
     the model class's plots collapse routes the same way, and product
     presets' figures are to stay unchanged. A trace per route would be
     truer: a suggestion, not done.
  2. *A figure never silently draws other conditions than it was asked
     for.* A requested condition the run lacks is an error. The one
     stated exception is `fig_sfa_EOC_allStd`, which draws the
     intersection of the selection with what the tau sweep holds, since
     that sweep holds only the multiple-timescale conditions by design.
  3. *Titles come from the condition name, not from the title a stage
     saved with its data*, so figures regenerated from older product runs
     now read "Multiple-Timescale Adaptation (product)" for `sfa3_std2`.
  4. *The single-neuron figure: three columns in the paper's set, four
     in the review set.* The worker's rule maps a selection of network
     conditions onto the single-neuron conditions by mechanism, which
     draws all four columns in both sets; it is kept as the fallback. The
     bundle's config names that entry's own conditions per figure set
     (no adaptation, SFA alone, single-pool depression alone; the review
     set adds chain depression alone), as the lead told Tom on
     2026-11-11.
  5. *Two tests that need the regression run directory are on the slow
     list and print SKIP without it* (`test_select_conditions_figure`,
     `test_sweep_figures_conditions`). The data they need is not in git.
  6. *The display work was split into five briefs, not three:* the option
     first (the others depend on it), then the sweep and stage packages
     in parallel, then the grouped composites and the analytic figures in
     parallel (the composites copy panels from the first two).
  7. *The PNG resolution of large figures is lowered, in shared plotting
     code* (`save_some_figs_to_folder_2`, integration pass). Above
     4096 px MATLAB's export draws the canvas in tiles that do not line
     up, which cut text on the seam and shifted lines against their axes;
     the worker reproduced it from a reopened `.fig`. The resolution is
     now 600 dpi lowered until the canvas is within 4000 px. Accepted
     although it changes the pixel size of every bundle's large PNGs: it
     removes a real defect, the `.svg` and `.fig` are untouched, and the
     regression tiers compare figure file names. **For Tom: the large
     PNGs already in the manuscript were exported with the defect.**
- **Serves:** block A
- **What:** code outside the dynamics that recomputes the product itself:
  the reservoir class's route signature and time-series plot, the STD
  steady-state figure, the generated equation and parameter tables, the
  depression panel of the example time series. Each should ask the model for
  the route's depression factor.
- **Done when:** the paper figures build on a chain preset and show the right
  quantity; the product presets' figures are unchanged.
- **Depends on:** FD-004.
- **Result:** both figure sets of `mu7chain` build through
  `make_all_paper_figures` from one four-condition `fast` run: 37 of 37
  entries in the three-condition set and 37 of 37 in the four-condition
  set, each with the selection applied, about ten minutes a pass
  (`figs/prelim_integ_3cond`, `figs/prelim_integ_4cond`, from
  `data/mu7chain_fast_integ`; all local, not in git). The older product
  run builds 36 of 36 with the regression reference's file names. Lead's
  gates on the merge: quick 67 of 67, the stages tier exact.
  **Not ready, and outside this issue:** groups 7 and 8 of the grouped
  figures are placeholders (a PyTorch replacement experiment and a human
  PSD file the config does not name); in the four-condition set group 6's
  panel titles overlap (that set is not polished, by Tom's decision).
  **Raised, not fixed:** `SRNNCellTypePairs.plot` opens its figure with
  no `Position`, so its size depends on the session; `fig_main1_concepts`
  does not take the selection for group 1.

### FD-007 Chain presets and conditions

- **Status:** **done 2026-11-12**, as Tom changed its closing condition
  that day. Presets, name maps and config merged (`0df8b63`, `82d2e7a`,
  merge `257e4f1`; stages reference re-captured `67de9b5`; quick 58 of 58
  on merged main). `std_spread = [0.25 0.25]` set in the preset and the
  preset fixture regenerated (`fd1fb99`, 2026-11-12). The bundle ran end
  to end at `essential` (FD-023, 43 min) and its memory-capacity stage
  ran separately at the essential speed (`b051af1`, 3 trials, 24 min).
  **Not run on the preset with the spread:** the three-condition figure
  set, and the stages behind figures 5 to 8 other than memory capacity.
  **A defect the memory-capacity run found:** `verify_shared_build`
  compared `std_clipped` across conditions, so since `fd1fb99` the
  bundle's memory-capacity stage failed in its fairness check at any
  speed; fixed in `4df667e` with `test_shared_build_spread`.
  **The closing run was the `essential` run of FD-023,
  in the four-condition figure set, in place of the `fast` run with both
  figure sets** (Tom, 2026-11-12). The bundle has not been run at `fast`
  with the spread in the preset; the preliminary `fast` run predates it.
  **Hold (Tom, 2026-11-12), closed the same day:** no long run until Tom
  had looked at example time series run interactively. He looked at four
  seeds, one with a step stimulus, with separate plots of the stimulus
  and of the eigenvalues of W (`0bc35ca`, merge `9c9c1f1`), did not
  change the connectivity, and asked for the essential run.
  **Decisions by the lead:**
  5. **A preliminary `fast` run of the bundle's analyses is made now**,
     ahead of the final one of Plan A step 6, by a worker
     (`matlab-opus-3`) in its own checkout. Two reasons: the display
     workers of step 4 need a real four-condition run to build figures
     against, and several stages were written for product depression and
     may fail or silently skip the chain condition, which is better found
     now than at the end. It runs in a worker's checkout, not the main
     one, because a run from the main checkout blocks every merge for its
     duration. It does not replace step 6: the presets change again when
     the spread is set, and the final run is the lead's, on the whole
     machine. Cost: one extra `fast` run.
  1. The bundle is named `mu7chain`: `scripts/paper/mu7chain_config.m`
     and `mu7chain_run.m`, run directory `data/mu7chain_<run_mode>`,
     figure roots `figs/mu7chain_<run_mode>_3cond` and `_4cond`. The
     config takes the run mode as an argument, default `fast`, so Tom
     starts a `medium` run from the same file.
  2. The preset names carry `stdSpread0p25` from the start, although the
     property `std_spread` does not exist until FD-015 and the lead adds
     the line then. The alternative, renaming the presets later, means a
     second fixture regeneration and a config that changes name. A comment
     at the top of the case block says the spread is not yet set. **Until
     FD-015 lands the name states a spread the preset does not have.**
  3. The single-neuron preset's fourth condition is chain depression
     alone, `sfa0_stdc2`, beside `no_adaptation`, `sfa1_std0`,
     `sfa0_std1` (the lead's reading of Tom's "four conditions too",
     put to him on 2026-11-11 and not contradicted).
  4. Retitling and recolouring `sfa3_std2` changes text that several
     stages save with their data, so the stages and full exact references
     will differ in title leaves; the lead re-captures them (stages after
     this merge, full at the planned full run of step 10).
- **Serves:** block A
- **What:** a preset bundle on the current baseline network with the MTS
  condition using the chain (reserve size 2, reserve refill 5 s), named
  `sfa3_stdc2`, in a **four-condition** preset that also keeps the product
  MTS (`sfa3_std2`) for the side-by-side; title and colour entries (the
  chain takes the product's current colour, the product becomes green);
  two figure sets per run, three-condition and four-condition, selected by
  `cfg.conditions`; `full_adaptation_condition` learns the chain's name
  (today it would silently return `sfa1_std1` for the paper's three
  conditions); the SFA-timescale sweep runs both MTS conditions (Tom);
  regenerate the preset fixture. Plan A section 4.4.
- **Done when:** the bundle runs at `fast`; preset tests pass. (Changed
  by Tom, 2026-11-12: the bundle runs at `essential`, FD-023.)
- **Depends on:** FD-004.
- **Result:** _(pending)_

### FD-015 Per-neuron spread on the chain's parameters

- **Status:** open (requested and design confirmed by Tom 2026-11-10; see
  block A of the to-do list, "Per-neuron spread in the depression
  parameters"). Allowed on all three kinds of route: chain, one-component
  and multi-component product (Tom, 2026-11-11). Set in the
  preset, not in a condition (Tom, 2026-11-11). Built after chained
  facilitation, so it also covers `stf_spread`. **Done 2026-11-12**
  (`matlab-fable-1`, `6a0129f`..`6d95077`, merge `b466a98`; spacing fix
  `1a51e91`).
  **Decisions by the lead in the brief:**
  1. *The ordering rule on a chain route moves the reserve refill only.*
     Plan A 4.3 copies the SFA rule: where a neuron's two refill times
     come closer than a quarter of the nominal log-span, push them apart
     symmetrically about their log-midpoint. Applied to the chain, that
     would move the releasable-pool refill `tau_rec1` on the chained
     condition and not on 1TS, breaking a decision Tom confirmed: 1TS is
     jittered with the same `tau_rec1` and `tau_rel` draws as MTS, so the
     releasable-pool equation is identical between the two neuron by
     neuron. So the floor keeps `tau_rec1` as drawn and raises `tau_rec2`
     alone until the gap equals the floor; the count still goes in
     `std_clipped`.
  2. *Column order of the facilitation draws*: decay, build-up, calcium
     trace, ceiling excess `G - 1`, then decay, build-up and excess of any
     further product components. As for depression, every column is
     drawn for every neuron whatever its routes use.
  3. *The draws are independent per quantity for facilitation too.* Tom
     tied `tau_fac` to `tau_rel` in the PRESET (their nominal values are
     equal); the per-neuron values are jittered independently, as he
     confirmed for the four depression quantities. A per-neuron tie would
     be a different model (one release probability per neuron setting
     three numbers) and was not asked for.
  4. *The spread gets a tolerance suite and mutation checks of its own,
     and spread cases are added to the exact chain tier* (Plan A step 5
     asked for the chain's exact reference "with and without the
     spread"). Adding cases to `rapid_chain` means replacing its
     reference deliberately; the condition is that every existing leaf
     is unchanged. **The mutation checks went beyond what step 9 asked**
     (57 mutations, run twice, about two hours); Tom narrowed the rule
     the same day (`CLAUDE.md`, "When to run mutation checks", `89ce3d4`).
  **Decisions by the lead on the worker's report:**
  5. *The ordering rule acts only where the nominal reserve is the slower
     pool* (`tau_rec2 > tau_rec1`); with no nominal span nothing is
     moved. The brief did not cover that case. Accepted.
  6. *A spread switched on after `build()` compiles to the nominal values
     without a message* until `build()` is called again, as the SFA
     ladder's spread does; changing `n` or `f` after build raises
     `StaleSpreadDraws`. Accepted as the class's convention.
  7. *The exact chain tier takes about 45 s* (30 before). Accepted.
  8. *A superseded 11.6 MB fixture stays in history* (`0daf9d0`); the
     worker's hashes are cited in its note and commits, so the branch was
     merged as it stood.
- **Serves:** block A
- **What:** a per-neuron log-normal spread on the chain's time constants
  (releasable-pool refill and release, reserve refill) and on the reserve
  size, sigma = 0.25 as for SFA. Values stay positive and a longer time
  constant gets a proportionally larger variance. Depression has no spread
  today: each route shares one row of time constants. Follow the SFA
  pattern (`tau_a_spread`, `tau_a_matrix`, its own seeded stream with the
  RNG state restored). Confirmed design: the four quantities drawn
  independently; one draw per presynaptic neuron, shared by its routes;
  the single-timescale condition jittered with the same releasable-pool
  draws; the reserve kept slower than the releasable pool with a minimum
  separation; **the default is no spread, so every existing preset runs
  as today** (to round-off, by the tolerance tier; one code path that
  always carries per-neuron values is preferred to a branch on whether a
  spread is set).
- **Done when:** a zero spread reproduces the non-jittered model within
  the tolerance tier; the draws are reproducible from the seed and leave the connectivity,
  setpoints and SFA ladders unchanged; the analytic Jacobian and the
  Jacobian product pass their tests with a nonzero spread; the regression
  gates pass for existing presets.
- **Depends on:** FD-004, FD-005, FD-018.
- **Result:** `std_spread`, `stf_spread` (1 x C by presynaptic type,
  default zeros), `std_seed`, `stf_seed`; read-only `std_draws`,
  `stf_draws`, `std_clipped`. The drawn values enter through each route
  model's `compile` and nowhere else; `dynamics_fast`,
  `compute_Jacobian_fast` and `jacobian_times` are untouched. Tolerance
  suite `spread` (`regression_tol_spread.mat`, 11.6 MB,
  `test_regression_tolerance_spread`); spread cases in the exact chain
  tier, whose reference was replaced with its 834 existing leaves
  unchanged and 957 added (the lead compared the old and new fixtures:
  `extra` rows only); `test_std_spread` (34 checks).
  **Lead's gates on merged main:** the anchor passes; `chain`,
  `stf_chain` and `spread` pass at rtol 0 (the lead's MATLAB reproduces
  the worker's references bit for bit); quick 69 of 69, which includes
  both exact rapid tiers; the stages tier exact.
  **The worker's record at n = 500, seed [1 2], 10 s:** with the spread
  λ1 moved from +0.160 to +0.111 (1TS), from -0.142 to +0.071 (chain) and
  from -0.142 to -0.141 (product); one short window on one seed, not a
  result. The chain's ordering rule moved 6 E and 8 I neurons of 250.
  Timing ratios against the pre-edit code 0.92 to 1.06.
  **Reported by the worker, not fixed** (for Tom): the RNG restore after
  the setpoint draw and after the SFA-ladder draw is unobservable to
  their tests (the stock input generator reseeds the stream), as the
  spread's was before one network of its suite got an unseeded
  generator; `assert_route_redundancy` compares configuration only, so a
  route reading another neuron's draws would pass it; the `'twister'` pin
  cannot be tested in the client; `pick_pool_states` builds its made
  states from the nominal ceiling.

### FD-016 A seed for the joint parameter-space sample

- **Status:** done (2026-11-11)
- **Serves:** blocks A to D (comparable reruns), and the regression
- **What:** `ParamSpaceAnalysis2` draws the joint sample with
  `rng('shuffle')` and `randperm`, so its 128 grid points differ on every
  run. Add a seed for that draw as an option. **Unset, the behaviour is
  today's**, so existing bundles and the regression references do not
  move. `run_param_space_analysis` passes it from the config; new bundles
  set it.
- **Done when:** two runs with the same seed sample the same points and
  give identical results for that stage; with the seed unset two runs
  differ as now; the seed is recorded with the run; the ultrarapid, stages
  and quick gates pass unchanged.
- **Depends on:** nothing; must land before the four-condition `fast` run
  of Plan A step 6.
- **Result:** commit `68da56f` (worker `matlab-fable-2`), merged as
  `fafd990`. `ParamSpaceAnalysis2.sample_seed`, set from a bundle's
  `cfg.param_space_seed`. On merged main: quick 54 of 54 (ultrarapid
  exact), stages tier pass, `test_psa_sample_seed` in the quick suite. The
  seed is in `psa_object.mat` always and in the summary only when set (so
  the full reference does not move). No existing config sets it; the
  chain bundle's will.

### FD-017 One place for the parallel pool: `pool_*` functions and a session allocation

- **Status:** done (2026-11-11; Plan A step 0a).
- **Serves:** every block; the multi-agent working arrangement
- **What:** a small module in `src/util/` through which all pool handling
  goes, so that no code opens the default profile or a hard-coded size.
  - The session's allocation lives in an **environment variable of the
    MATLAB process** (`setenv`), set in one step by `pool_set(N)`. It
    survives `clear all` and `clear classes`, and a launcher can set it
    before MATLAB starts.
  - `pool_set(N)` records N and opens exactly N workers on a named profile
    (`Processes`); `pool_set(0)` means no pool. `pool_ensure()` returns the
    session's pool, opening it if down. `pool_restart()` replaces
    `restart_parpool`: it reads the size of the pool that is up and reopens
    the same number. `pool_release()` closes it. `pool_status()` shows who
    holds what across the machine.
  - A machine-level registry (one small file per session: process id, a
    label such as the agent's name, worker count, start time), so agents can
    see each other. **Visibility only: the 12-worker budget is not enforced
    in code** (Tom: exceeding it bogs the CPU down but does not crash; the
    aim is to leave a couple of cores free for the CLI and remote desktop).
  - **With no allocation set, library code runs serially with a loud
    warning; `run_all_paper_analyses` and `make_all_paper_figures` refuse to
    start.**
  - The default profile stays `Just1` (Tom): it also stops legacy code from
    auto-starting a large pool. The profile name and the budget figure each
    appear once, in the module.
  - `restart_parpool`, `wait_for_parpool`, and the pool-opening lines in
    `run_lyapunov_spectrum`, `run_transient_gain` and
    `run_numerics_verification` go through the module. The six worker-agent
    prompts and `MATLAB_worker_agents.md` already describe `pool_set(N)`
    with a `parpool('Processes', N)` fallback for the time before the
    module exists (rewritten 2026-11-11); when it lands, the fallback and
    the usage note's "before the module" column are removed.
  - An option to run a session's workers at lowered priority, so the
    desktop, the CLI and remote desktop stay responsive (Tom, 2026-11-11).
    **Pinning workers to cores is out of scope for now**
    (`docs/notes/set_parpool_cpu_affinity.m` is Tom's earlier, Windows-only
    script, kept for reference).
- **Checked 2026-11-11** (a subagent, in the lead's MATLAB, R2026a): the
  variable round-trips, is private to the MATLAB process (a child process
  inherits it, an unrelated shell does not see it), and survives
  `clear functions`; `clear all` and `clear classes` were tested on pool
  workers, not on the client, and it survived there. A `persistent` is
  reset by `clear functions` unless the function is `mlock`ed. What the
  wrappers must allow for:
  - **Workers copy the client's environment once, when the pool starts.**
    A later `setenv` on the client is not seen by them. So the variable is
    client-side only, and `pool_set` must restart the pool when N changes
    while one is up.
  - It does not outlive the MATLAB process, so every new session sets it.
  - Reading a pool's size and profile and reopening the same works
    (`gcp('nocreate').NumWorkers`, `.Cluster.Profile`); delete took about
    2.5 s and reopening two workers about 5.5 s (15 s the first time).
  - From the operating system, a pool worker is a `MATLAB.exe` with
    `-parallelserver` on its command line whose parent process id is the
    client's `feature('getpid')`. So `pool_status` can count real workers
    per client without relying on the registry alone.
- **Done when:** no `parpool(` call remains outside the module; a session
  set to N opens N and restarts at N; an unset session runs a `parfor`
  serially with the warning and the two entry points refuse; `pool_status`
  lists two concurrent sessions correctly; the stages and full regression
  tiers pass unchanged (pool handling must not move a number).
- **Depends on:** nothing.
- **Result:** commit `ce771b7` (worker `matlab-fable-1`), merged as
  `ff0bd02`. `src/util/pool_{set,ensure,restart,release,status}.m` with
  `pool_config` and `pool_registry` behind them; `restart_parpool`
  deleted; the only `parpool(` call left is in `pool_ensure`. On merged
  main: quick 53 of 53; `test_pool_module` pass (slow list, about 50 s);
  two sessions listed correctly by `pool_status` (lead 10, worker 2);
  stages tier pass with `settings.n_workers` ignored; **the analysis half
  of the full tier (tag `fd017`, 38 min on 9 workers, run after FD-016
  was merged too) shows no value difference**: one row, the file
  `memory_capacity/working_changes.patch`, which is in the reference only
  because that stage of the reference run was made with uncommitted
  changes in the tree (its `git_provenance.txt` says `dirty: true`; the
  patch is empty). The figure half was not run, by agreement with Tom: the
  module changes no figure code beyond the refusal `test_pool_module`
  covers. Found on the way, and now in `CLAUDE.md`: serial runs differ
  from pool runs at round-off; `settings.n_workers` is a compared leaf
  captured at 14. Not tested: the non-Windows paths.

### FD-018 Chained facilitation, after chained depression

- **Status:** done (2026-11-12; commits `43d6a91`..`87f51c0`, merge `2b455ff`; on merged main the anchor passes, the chain reference at zero tolerance has no leaf moved, the lead's capture is bit-identical to the committed `stf_chain` reference, quick 67 of 67; the lead's decisions on it are in the merge commit). Was: in progress (step 8 briefed to `matlab-fable-1`; decided by
  Tom 2026-11-11; design written and reviewed, Plan A section 4.6;
  parameter values chosen).
  **Its gate, the chain's own references (Plan A step 5), is in place:**
  worker `matlab-fable-1`, commits `020dfa7`..`c9a5d80`, merged `3c9a447`.
  A `chain` suite of the tolerance tier with its own reference
  (`regression_tol_chain.mat`, 2441 leaves) and an exact tier
  `rapid_chain` (`regression_rapid_chain_digest.mat`), both in the quick
  suite. On merged main the lead's capture is bit-identical to the
  committed chain reference, the exact tier matches, the anchor passes
  and quick is 61 of 61. 52 chain mutations, all caught by values.
  **Decisions by the lead:**
  1. *One thin margin is left as it is.* Under harmless reorderings of
     the chain code a sweep job's `lambda_gap` (the difference of two
     nearly equal exponents) sits 36 times inside the stable tolerance of
     1e-9, where every other leaf is 2600 times inside or more. No
     tolerance is changed now. If that leaf fails after a change the
     pointwise layer shows to be harmless, that is the case for an
     override, to be documented then.
  2. *Coupled facilitation gets a tolerance reference and mutation checks
     of its own in step 8* (a third suite). Plan A asks for the chain's
     references, not explicitly for facilitation's; but the per-neuron
     spread (FD-015) is built next on the same code and needs a gate
     there, so the lead counts it as part of building step 8 properly. No
     new exact tier is added for it.
  3. *A display factor for facilitation,* `stf_route_factor`, is added
     beside `std_route_factor`, because a coupled route's g-block holds
     the calcium trace as well and a plot that multiplies the block's
     columns would be wrong.
- **Serves:** a later paper. **Facilitation does not appear in this one.**
  Built now so the model does not have to be refactored twice.
- **What:** the release-coupled, serial form: option C (section 5) of
  `docs/notes/Depression_facilitation_model_options_2026-11-11.md`, built
  as an extension of the chain's route model (`route_pool`), not as a
  third model (Tom; Plan A section 4.0). The full design is Plan A
  section 4.6, to be written by the lead and reviewed by Tom first. Release
  probability multiplies both the output and the rate at which the
  releasable pool is used; in the multiple-timescale form a calcium trace
  drives release probability. Per route, like depression, so different
  cell-type pairs can carry different short-term plasticity (several E and
  several I types are expected later). A per-neuron spread on its time
  constants (`stf_spread`), set in the preset like `std_spread`.
- **Done when:** its own unit tests pass (equations by hand, steady state,
  finite-difference Jacobian, Jacobian product); **with facilitation off,
  the chain agrees with the references saved for it before this work
  began** (Plan A step 5: within tolerance on the tolerance tier, and
  exactly on the chain's exact reference unless the lead re-captures it
  with the tolerance evidence in hand); the existing gates pass; today's
  facilitation on product routes (`single_neuron_stf`) gives the same
  numbers to round-off.
- **Depends on:** FD-004, FD-005 and the chain's own reference. **Built
  straight after the chain** (Tom, 2026-11-11), before the spread (FD-015),
  which then covers `stf_spread` too. The calcium trace is per route.
- **Result:** _(pending)_

### FD-020 Tolerance regression tier

- **Status:** done (2026-11-11). Steps 0b and 0c are merged and **Tom
  fixed the tolerances as proposed**. Acceptance test agreed with Tom in
  the execution plan; Plan A sections 2.2 and 7.3, steps 0b and 0c.
- **Serves:** block A; every later edit to the model's arithmetic
- **What:** in `scripts/tests/regression/`: `regression_tol_run` (builds
  the cases, returns raw arrays), `regression_tol_compare` (element-wise;
  per leaf the largest absolute and relative difference, reported on a
  pass too; integers, logicals and text exact),
  `make_regression_tol_reference(name)`, `regression_tol_check(name)`,
  `test_regression_tolerance`. `regression_compare` is not reused for the
  first two layers: it compares digest statistics, not elements. Three
  layers:
  - **Pointwise.** At states stored in the fixture (from the stable runs,
    from chaotic runs of `regression_pairs_*` in all three conditions with
    noise off and on, and from the "options" network of
    `regression_rapid_run`: three cell types, geomean, zero floor, STF,
    dual STF, route scale): `dynamics_fast`, `compute_Jacobian_fast`,
    `jacobian_times`, and a **canonical parameter view** (scaled `W`,
    `tau_d`, `c_eff`, `tau_a_matrix`, setpoints, `route_fields` per route).
    Proposed rtol 1e-12. The view is canonical because `params` changes
    shape in the refactor: the fixture stores physics, not the struct.
    Leaves present in the anchor must match; new leaves are reported, not
    failed.
  - **Stable, end to end.** New presets `regression_stable_*`, chained
    within the regression bundle: the regression network with the gain
    lowered until every condition is stable with a clear margin (all three
    estimators), driven by the step staircase, noise off and on; plus a
    stable variant of the options network. Trajectories, `plot_data`, all
    three Lyapunov estimators, transient gain, a 12-job sweep, memory
    capacity. Proposed rtol 1e-9; discrete outputs exact.
  - **Chaotic and bundle.** The existing rapid, stages and full digests
    through `regression_compare` with a loose `rtol`: missing, extra,
    shape, file and figure rows fail; value rows are reported as a band.
  - **Mutation checks** (step 0c, in a worktree, never merged). Each must
    fail the tier: a `tau_rec` off by 1e-6 relative; a `tau_a` rung off by
    1e-6; the `(b, a)` block dropped; the `(x, b)` block dropped; the
    `(g, x)` block dropped; one block of `jacobian_times` scaled by
    `1 + 1e-9`; the recovery term's sign flipped; `c / K` replaced by `c`;
    a change confined to one route (`I->E`); the geomean gain omitted from
    the Jacobian only; the route scale dropped from `params.W`. The list,
    adapted, is re-run on the refactored code after FD-021 and on the
    chain when its reference is captured.
- **Done when:** (1) two captures from one tree are bit-identical; (2) the
  tier passes against its own anchor at tolerance zero; (3) the anchor is
  captured from a clean tree whose `SRNNCellTypePairs.m` blob equals the
  one at the FD-003 references, with the commit and blob hash stored in
  it; (4) every mutation fails the tier at the tolerances then fixed, and
  the list, results and margins are in `docs/notes/`; (5) the rapid, quick
  and stages gates are unaffected, the preset fixture regenerated
  deliberately; (6) run time recorded, in the quick suite if under a
  minute; fixture size reported (target under about 20 MB, sparse
  Jacobians).
- **Depends on:** FD-017. Comes before any edit to the model class.
- **Result:** step 0b `85bda9b`, `222a43c`, `6eeb904`, `dfc5da2`
  (merged `4dc3d84`): the tier, two stable presets, the anchor (8.7 MB,
  2370 leaves, from model-class blob `2b0118d4`); the lead's capture on
  merged main is bit-identical to it. Step 0c `988feae` (merged
  `24e515b`): 55 mutations, all caught by compared values; note
  `docs/notes/Tolerance_tier_mutation_checks_2026-11-11.md`. Tolerances
  fixed by Tom as proposed: pointwise 1e-12, stable 1e-9, QR 1e-5, memory
  capacity 1e-6, finite-difference Jacobian 1e-7. **Left as they are, by
  Tom's decision:** the two thin spots the mutation checks found. The
  reservoir class is guarded only by memory capacity (at 1e-6), and the
  assembled Jacobian's facilitation and geomean blocks have one witness,
  the stored pointwise Jacobian. The lead proposed adding anchor cases
  for both before the refactor; Tom did not take that up and said to
  proceed to step 0d. (The lead misread "proceed" as approval and started
  a worker on it; the worker was stopped with nothing committed.) Both
  are recorded in the note's "thin spots". An anchor case can no longer
  be added from the untouched model class once step 0d merges.

### FD-021 Refactor behind one route interface

- **Status:** done (2026-11-12; the third exact reference landed in `cc51085`). Was: merged and gated; set to done when the third
  exact reference, the full one, is re-captured (its run is under way).
  Interface design approved by Tom; Plan A sections 2.1 and 4.0.
- **Serves:** block A
- **What:** product depression and today's facilitation move behind the
  route interface of Plan A section 4.0, as `src/model/routes/route_product`
  resolved through `route_model`. No new model, property or behaviour.
  The public signatures of `dynamics_fast`, `compute_Jacobian_fast`,
  `jacobian_times`, `unpack_and_compute_states`, `get_params`,
  `route_fields` and `routes_identical` do not change; the state layout
  does not change; `params` keeps the fields read outside the class.
- **Done when:** the tolerance tier passes against the anchor and a fresh
  pre-edit capture; `test_route_models` (new: each model's `rhs` against a
  hand loop, `linearize` against central differences of its own `rhs`,
  `steady_state` against a long integration) passes; the quick suite
  passes unedited; the four functions contain no depression- or
  facilitation-specific arithmetic; `rhs`, the assembled Jacobian and
  `jacobian_times` (K = 15) are timed before and after at n = 100 and
  n = 500, and **the lead decides** whether a slowdown above 10 % is
  acceptable or worth fixing, recording the decision here (Tom,
  2026-11-11: this was to go to him; he wants the lead to decide); the
  adapted mutation list fails the tier on the refactored code; then the
  lead re-captures the three exact references once, with the reason in the
  commit.
- **Depends on:** FD-020.
- **Result:** worker `matlab-fable-1`, commits `d3d1e82`..`964e8b2`, merged
  `7d49430`. `src/model/routes/route_model.m` and `route_product.m`;
  `test_route_models`; `regression_time_model`;
  `regression_tol_mutations_post_refactor`. On merged main, lead's
  MATLAB: tolerance tier pass against the anchor (240 of 1749 float
  leaves moved; worst pointwise 4.8e-16 against 1e-12; QR 7.6e-8 against
  1e-5) and against the pre-edit capture; quick 55 pass with
  `test_regression_rapid` the one expected failure; band checks of the
  old rapid and stages references, no structural difference; 71 of 71
  post-refactor mutations caught by values (worker). Ultrarapid reference
  re-captured `8d7d2c9`, stages `dfc93f0` (which now ignores
  `settings.n_workers`, so it passes on a pool of any size).
  **Decisions by the lead** (reasons in the merge commit and Plan A 4.0):
  1. *Three departures from the interface as designed are accepted*
     (`params.route` a cell; `linearize` with four outputs; a model
     declares `P.coupling`). Each was made for measured speed; without
     the third `jacobian_times` was 30 % slower at n = 100.
  2. *Timing is accepted, nothing to fix.* After over before, measured by
     alternating the class with a copy of the pre-edit class: between
     0.97 and 1.05 for `dynamics_fast`, the assembled Jacobian,
     `jacobian_times` (K = 15) and build plus `get_params`, at n = 100 and
     n = 500. The same code against itself reads 0.98 to 1.05, so this is
     noise.
  3. *`active_routes` is accepted as a workaround.* Three existing tests
     switch `std_zero_floor` on the `params` struct after `get_params`,
     and the floor is now compiled into each route, so the routes are
     recompiled when the two disagree. The cleaner fix is for those tests
     to set the property before `build`; **suggested as a later tidy-up,
     not done** (the refactor had to pass the suite unedited).
  4. *The full reference is re-captured from a run compared loosely
     against the old one first* (tag `reference_fd021`), as the other two
     were.
  **Carried into step 1** (Plan A 4.0, "What step 1 inherits"): the
  full-`A` branch of `jacobian_times` is under no tier case until the
  chain's reference exists; `route_fields` cannot yet tell a chain from a
  product route; the legacy delegations are product-only.

### FD-022 Remove the remnants of resuming a `ParamSpaceAnalysis2` run

- **Status:** open (Tom, 2026-11-11: resume is not needed; remove what is
  left of it, in the future). Not scheduled; it does not block block A.
- **Serves:** housekeeping; keeps the documentation true
- **What:** `CLAUDE.md` and the class header say a sweep "can be resumed by
  loading the PSA and calling `run()` again". The FD-016 worker reported
  that this no longer works: `run()` appends a new dated folder to
  `output_dir` and calls `generate_grid` again, so it starts a new run in a
  nested directory and never finds the old `temp_batches`. Tom's reading
  is that resume existed and was not carried through an earlier refactor.
  **The lead has not verified the report**; the first step is to confirm
  it. Then remove the claim from `CLAUDE.md` and the class header, and
  remove code that exists only for resuming (for example the skip of a
  batch whose file already exists in `run_batched_simulation`), keeping
  whatever the batch files are still needed for (consolidation, memory).
- **Done when:** the report is confirmed or corrected in the commit
  message; no document or comment says a run can be resumed; no code path
  exists only to resume one; the ultrarapid, quick and stages gates pass
  unchanged (removing dead code must not move a number).
- **Depends on:** nothing. `ParamSpaceAnalysis2.m` is one file, so not
  beside other work on it.
- **Result:** _(pending)_

### FD-023 An `essential` run speed, below `fast`

- **Status:** **done 2026-11-12**: built (`matlab-fable-1`, `9561e05`,
  `d79bd40`, merge `cb55daa`) and run once (`matlab-opus-2`). Asked for by
  Tom, 2026-11-12.
  **Tom's instructions for it:**
  - A Fable 5.2 worker builds it; once merged, an Opus 5.5 worker makes
    the run. **The essential run takes the place of the `fast` run that
    was to end Plan A** (step 11). After Tom and the lead have looked at
    its figures together, block B is planned.
  - **Testing is unit tests and the ultrarapid regression tiers, nothing
    more**: no end-to-end smoke run, no stages or full tier, no mutation
    checks for this build. The Opus worker's run is the first end-to-end
    run.
  - **The lead does not stop to ask Tom anything about the build or the
    run**; it decides, for a reasonably efficient result, and records the
    decisions here.
  - **If the run comes in over the 35-minute budget it is not corrected
    and not run a second time.** The lead reports the time it took.
  **Decisions by the lead:**
  1. *Two knobs, not one.* A run mode `essential` for the sizes, which
     every stage accepts (a mode only the sweeps knew is what killed three
     stages on 2026-09-03), and a stage selection in the bundle config
     (`cfg.stages`, `cfg.sweeps`), since skipping stages is where the time
     is: of the preliminary `fast` run's 243 min on 6 workers, 160 went to
     stages figures 2 to 4 do not read.
  2. *Figure 5 is out*, as Tom's second message has it ("figures 2-4"):
     it needs the transient-gain stage (92 min at `fast`).
  3. *"E:I pseudocoloring" is taken to be `fig_EI_weights_param_space`*,
     the registered figure (the joint sample coloured by realised E:I
     weight balance). Put to Tom and not answered before he said not to
     ask; if he meant colouring by the fraction excitatory, that is a
     figure option, not a rerun.
  4. *Simulation windows stay `fast`'s.* Shortening them biases λ1; the
     saving comes from fewer jobs and fewer stages.
  5. *The 32-point joint sample is a stated exception* to the 128-point
     floor of 2026-09-14, which holds from `fast` up.
  6. *The eigenvalue stage runs the reference example only* in this
     bundle; figure 3 reads no other.
  **Decisions by the lead on the builder's report:**
  7. *`fig_example_timeseries` is not in the essential registry.* It is
     in no `mu7chain` registry; figure 2 reads the illustrations stage's
     data, not that figure; it would add a minute and a half of
     simulation.
  8. *`mu7chain_run` is a function*, `mu7chain_run(run_mode)`, default
     `'fast'`, so a mode is an argument and not an edit to the file. It
     no longer leaves `cfg`, `run_dir` and `fig_results` in the base
     workspace.
  9. *The manifest's selection fields are written only when something is
     skipped*, so the full reference cannot move for a bundle that
     selects nothing. Held by construction; not confirmed by a full-tier
     run.
  10. *The run was made in the main checkout*, not a worktree, so its
     outputs are where Tom looks; nothing was merged while it ran.
- **Serves:** Tom's look at a network before long runs; block A's close
- **What:** `essential` in `run_mode_names` and every stage's cost table
  (4 levels x 2 reps in the 1-D sweeps, a 32-point joint sample, other
  stages at their `fast` sizes); `cfg.stages` and `cfg.sweeps` in
  `run_all_paper_analyses`, validated before any compute, skipped stages
  recorded in the manifest; `mu7chain_config('essential')` with the
  stages figures 2 to 4 need, a trimmed figure registry and the
  four-condition figure set only.
- **Done when:** the unit tests and both ultrarapid tiers pass; the
  existing modes' sizes and configs are unchanged.
- **Depends on:** FD-007.
- **Result:**
  **Build.** `essential` in `run_mode_names`; `paper_stage_names` and
  `paper_stage_plan` (`cfg.stages`, `cfg.sweeps`, validated before any
  compute); `cfg.eig_heatmap_examples`; `mu7chain_config('essential')`
  with nine figure entries and the four-condition set alone. No existing
  mode's number changed (24 of 24 `analysis_run_config` structs equal a
  capture from the unedited function). Lead's gates on merged main:
  `test_essential_mode`, `test_run_modes`, `test_mu7chain_bundle`,
  `test_mu7revised_bundle`, `test_preset_conditions`,
  `test_preset_golden`, and both ultrarapid tiers byte-exact. **Not run,
  by Tom's instruction: the quick suite, the stages tier, the full tier.**
  **The run** (main at `cb55daa`, 12 pool workers, 13:10:52 to 13:53:49):
  **42 min 57 s, 7 min 57 s over the 35-minute budget. Not corrected and
  not rerun, as Tom instructed.** Analyses 37.3 min: sweeps 17.3 (seven
  1-D sweeps about 9; the 32-point joint sample, 128 jobs, 8.4),
  eigenvalue stage 7.8, local Lyapunov 9.3 (serial), illustrations 2.9.
  Figure pass 5.5 min, of which `fig_sensitivity_analysis_allStd` 3.4.
  Every stage OK; six stages and the tau sweep skipped as selected; nine
  of nine figure entries OK; no warning or error line in either log.
  Outputs: `data/mu7chain_essential`, `figs/mu7chain_essential_4cond`
  (with `report.pdf`); local, not in git.
  **Where the estimate was off** (for the next use, not acted on): the
  joint sample took 8.4 min against about 5 estimated, the 1-D sweeps 9
  against 3 to 5 (a per-sweep overhead that does not shrink with the job
  count), and the figure pass 5.5 against 4 to 6 with one figure taking
  most of it.
  **Seen in the figures, not fixed:** in `fig_EI_weights_param_space`
  the titles of the two multiple-timescale panels run together (the
  four-condition set is not polished, by Tom's decision); in figure 4
  the no-adaptation line leaves the display range in five of six panels;
  with 2 reps the bands mean little.
  **Reported by the builder, not fixed:** a comment in
  `resolve_run_context` lists four modes; the stage list in
  `run_all_paper_analyses`' header was already stale and now points at
  `paper_stage_names`.

## To be planned

Named so they are not lost. Each needs a planning session with Tom before it
becomes an issue with an acceptance test.

- **FD-008 Frozen-reserve control** (block A). **Dropped 2026-11-10:** Tom
  settled that 1TS and MTS are not strength-matched at steady state, so the
  control it was proposed for is not needed. Was: blocked on the decision
  whether to run it.
- **FD-009 MTS reruns at `medium` or better** (block A): sweeps, memory
  capacity, stability and transient stages on the chain preset. **Agents do
  not run these**: only Tom starts them and says when they are done (Tom,
  2026-11-11). Plan A was to end with one `fast` run on four conditions;
  since 2026-11-12 it ends with one `essential` run (FD-023), and **no
  `medium` run is made before block C is done** (Tom, 2026-11-12).
- **FD-010 Gain sweep of growth rate and memory capacity** (block C),
  including the no-adaptation pilot and the 3:2 and 2:3 networks.
- **FD-011 Stimulation: adaptation is necessary** (block B): the 2 × 2 plus
  frozen-state experiment, more than one kind of aberrant activity, the
  parameter-space version, and which network carries it.
- **FD-012 Combined stimulation figure** (block B; merges manuscript
  Figures 7 and 8).
- **FD-013 Closing figure** (block D).
- **FD-014 Paper figure of 1TS versus MTS depression** (block A), from the
  demonstration scripts. **Done (2026-11-12; `matlab-opus-2`, commit `9b76912`, merge `7c3d6dd`; quick 64 of 64 and the stages tier exact on merged main; result in the merge commit and in the to-do list).** Was: in progress,
  Plan A step 7.** It was listed here as needing planning with Tom; the
  lead wrote its acceptance itself under Tom's instruction to carry
  Plan A through: a pipeline figure function `fig_std_1TS_vs_MTS` that
  takes every number from the route models, shows the two conditions
  (and the product in the four-condition set) under a sinusoidal rate,
  under rate steps, and at steady state against rate, marks the
  first-cycle and last-cycle peak outputs, writes a table of them, is
  registered in the `mu7chain` bundle and has a test against an
  independent integration. **Decisions by the lead:** it is built now,
  beside the other work, not after the `fast` run, because it is
  analytic and depends on no run; and the worker reports the first-cycle
  match as it comes out with the final parameters (reserve refill 5 s,
  where the exploration script Tom showed Brian used 4 s) and how it
  varies with the sinusoid's frequency and amplitude, without tuning the
  input to make the peaks agree.
- **FD-019 A best-practices repo for multi-agent MATLAB** (Tom's idea,
  2026-11-11; after the final-draft work). If the worker agents, the `pool_*`
  functions and the session environment variable work well here, lift
  them into a separate repo with examples and documentation so other
  projects can use the same arrangement (MATLAB MCP server, one private
  session per agent, Parallel Computing Toolbox), and test it on a Mac.

### FD-010 Memory capacity and growth rate across gain and bias (block C)

- **Status:** **done as a quick test (2026-11-13)**: gates on main at
  `f5ab69b` passed (quick suite 80 of 80 in 13.8 min, stages tier exact,
  1245 of 1245 leaves); `ae3a980` after it changes only the placement of
  a figure label, tested by its worker. What remains is Tom's (see
  Result). Was: in progress (Tom, 2026-11-12: do block C next; the lead
  decides, logs and proceeds until it is done). The plan is
  `docs/Plan_C_memory_capacity_gain_bias.md`; its section 7 lists the
  lead's eight decisions taken with the plan (generator pinned to twister;
  lambda_1 measured with the memory-task input on; E:I variants at 8.4 /
  5.6 and 5.6 / 8.4; the bias axis is `S_c`, the centre of the per-neuron
  draw; Gaussian fit against log gain; the 2-D map on the standard network
  only; `Manuscript5.md` not edited, a proposal written beside the to-do
  list; noise off).
- **Tom's additions to the agreed design (2026-11-12):** a second axis,
  the nonlinearity's bias `S_c` (the manuscript's a_0), shown as 2-D maps,
  gain by bias, memory capacity as colour, per condition. The question: is
  chained MTS the most robust (consistently higher memory capacity than
  1TS or none)? Expected: no adaptation needs precise tuning.
- **Three fixes first (Tom: yes to all):** the model names its random
  generator; the reps axis of the `essential` 1-D sweeps; the 1TS SFA
  constant is the neuron's fastest MTS rung.
- **Serves:** block C
- **Depends on:** FD-007, FD-015.
- **Result (quick test, 2026-11-13):** report
  `docs/notes/Block_C_results_2026-11-13.md` (PDF beside it, not
  tracked); proposed manuscript text
  `../StochasticPlasticDynamicalSystemPaper/docs/Block_C_proposed_results.md`.
  Runs: the pilot (45 jobs), the main map (11 gains 0.1 to 4 by 7 biases
  -0.6 to 0.6 by seeds 3001 and 3002, four conditions, 154 jobs,
  `data/mc_gain_sweep_main`), and the 3 : 2 and 2 : 3 networks (11 gains
  at bias 0.2, seed 3001, `data/mc_gain_sweep_EI3to2`, `..._EI2to3`); no
  failed job. Findings: adaptation of any kind widens the gain range with
  good memory about fourfold (0.55 against 2.0 to 2.4 octaves at the
  preset bias); memory is best just on the stable side of lambda_1 = 0 in
  every condition, and adaptation moves that edge to higher gain, more so
  at low bias; chained MTS and 1TS are not separated on the standard
  network (paired median difference +0.03); the preset network sits on
  the edge for 1TS and chained MTS; with excitation dominant no
  adaptation saturates and chained MTS leads 1TS (one seed). Code:
  `run_mc_gain_sweep` and its lean memory path, the opt-in stage and the
  bundle `mu7chain_gainbias_config`, the figure set, after a code-quality
  pass (merges `94926ad`, `f5ab69b`, `ae3a980`). Decision 19's first-seed
  reading, written before the full result, held. Open, Tom's: the claim,
  the single-network panel of Figure 6, main text or supplement, a
  `medium` run.
  **FD-010, decisions by the lead during the work (2026-11-12 night):**
  9. *The references F3 moves are re-captured by a worker, on the lead's
     instruction, one per commit.* The lead may not run MATLAB over about
     30 s (Tom), and a worker may not replace a reference on its own; the
     worker first confirms that every failing leaf belongs to a
     one-SFA-timescale condition and stops at any that does not.
  10. *The lean memory path is also offered to the existing
     memory-capacity stage, off by default* (Tom, 2026-11-12: do the
     memory-capacity figures without holding the whole state trajectory,
     offloading to disk if that is what it takes). Nothing needs to go to
     disk for the scoring; whether the bundle's stage switches over is
     decided after the builder's equality check.
  11. *The 1TS condition's lambda_1 changed sign on the regression network
     with F3* (-0.060 to +0.087). Not a defect: the condition sits near
     zero. To be watched in block C's 1TS column and stated in the report.
  12. *The tolerance anchor is kept, not replaced; the leaves F3 moved are
     recorded as superseded.* The plan said to re-capture the anchor. Its
     maker refuses by design (the anchor is the model class before Plan A,
     written once), and the re-capture worker rightly stopped. The lead's
     decision: the anchor stays a historical reference; the 176 leaves of
     `sfa1_std1` are listed in `regression_tol_settings` as superseded by
     F3 (`cce78c9`) and not compared against it; no tolerance changes;
     those cases are guarded bit for bit by the re-captured ultrarapid
     tier. Six other references re-captured (`373155b`), each after a
     check that only one-SFA-timescale leaves had moved.
  13. *The pilot ran on 6 pool workers with 1 seed and 5 bias levels*
     (the gates held the other 6); its job is the grid's range, not a
     result.
  14. *The main grid, from the pilot:* gains 0.1, 0.15, 0.22, 0.33, 0.5,
     0.7, 1.0, 1.4, 2.0; biases -0.6 to 0.6 in steps of 0.2; four seeds
     (3001 to 3004); all four conditions; 252 jobs, `fast` size of the
     stage, output `data/mc_gain_sweep_main`. Reasons: the pilot's
     no-adaptation peak (memory capacity 10.2 at gain 0.36) sat on the
     pilot's low-bias edge (-0.2), so the bias axis is extended down to
     -0.6 to bracket it; bias 0.8 silenced the network and gain 3 gave
     nothing in either condition, so both are dropped; the levels are
     chosen so that the preset's own point (gain 1, bias 0.2) is a grid
     point, which the pilot worker's proposed grid (nine log-spaced gains
     0.1 to 2, seven biases -0.5 to 0.7) did not give; the gain levels are
     near-log-spaced with four between 0.15 and 0.5, where the
     no-adaptation band lies. Four seeds, not three: the pilot measured
     about 9 worker-minutes per job of four conditions, so 252 jobs take
     about 3 h 15 min on 12 workers, which the night allows, and seeds
     are what give the distribution Tom asked for. The two E:I runs
     (C3b, C3c) keep three seeds, gain only at bias 0.2.
  15. *The figure functions are revised on the pilot's real data while the
     main run is in progress* (`matlab-opus-3`, no pool), with a reader
     for a run still in progress, so the report does not wait on figure
     fixes after the run. Merged `c9b9377` after the lead looked at the
     pilot's maps and gain curves. Choices in it, the worker's, accepted:
     memory capacity on a square-root colour scale shared by all
     conditions; lambda_1 on a diverging symmetric-log scale clipped at
     +-10 per second; lambda_1 = 0 drawn as the edges between cells of
     opposite sign; a cell is marked silent or saturated at 90 % of
     neurons (was 50 %: at bias 0.55 more than half the chained-MTS
     neurons are silent and memory capacity is still 5 to 9).
  16. *The stage's size table is moved to the grid the pilot led to.* Its
     `fast` becomes the grid of decision 14 (so the mode reproduces the
     run the report is built from), `essential` the same gains by four
     biases with one seed, and `medium` and `production` finer grids on
     the same ranges with the preset's gain among the levels (Tom's to
     run). The table as first written (gain to 3, bias -0.2 to 0.8) was a
     guess made before any data.
  17. *The stage enters the entry points as an OPT-IN stage with a bundle
     of its own* (`mu7chain_gainbias_config` / `_run`), not as one more
     stage of every bundle: a bundle that names no stages must run what it
     runs today, and the full sweep is hours. Built by `matlab-opus-1`
     without a pool while the main run holds all 12. **Its branch is
     merged only after the block C runs end**, because it edits
     `run_mc_gain_sweep.m` (the size table), which the running MATLAB has
     loaded from the main checkout; the quick suite and the stages tier
     are run on merged main then.
  18. *The gain axis is extended by two levels, 2.8 and 4.0, after the
     main grid has run* (same output directory, same biases and seeds; the
     stage skips the 252 finished jobs and runs 56 more; the nine-gain
     table is kept as `mc_gain_sweep_results_252.mat`). Found on the first
     seed's four-condition map (48 of 63 cells, 02:47): at bias -0.4 and
     -0.6 the adapting conditions are still stable at gain 2.0, the top of
     the grid, with their highest memory capacity there (chained MTS 14.3
     at gain 2, bias -0.6; product MTS has no lambda_1 crossing below
     gain 2 at bias 0 or less). A map whose best cell is on its edge does
     not show where the collapse is, and the width along gain, the number
     that answers "who needs tuning", would be cut off, and so understated, for
     the adapting conditions. The pilot's
     gain 3 was dead only at bias -0.2 and above, for the two conditions
     it ran. The bias axis is not extended further down: lower bias moves
     every edge to higher gain without end (saturated neurons have less
     effective gain), so it is the gain collapse at each bias that has to
     be bracketed. The two E:I runs take the same eleven gains. Cost about
     one hour of the 12 workers; the order is the extension, then C3b,
     then C3c; no new run is launched after 08:15.
  19. *What the first seed shows, recorded before the full result so it is
     not shaped afterwards:* single-timescale adaptation is about level
     with chained MTS (peak 17.6 against 14.3, width along gain at bias
     0.2 of 1.29 against 1.39 octaves at half the best of any condition),
     product MTS behind both in the middle of the map but stable to
     higher gain, and no adaptation confined to a narrow band (no gain
     width at bias 0.2 at that level). If the four seeds bear that out,
     the report says so plainly: the experiment then supports "adaptation
     widens the range", not "chained MTS is the most robust".
  20. *The main run was interrupted and is resumed; the time limits of the
     plan are dropped.* At 03:48 the session lost its API login (Claude
     Code required a new login); the worker running C3a ended and its
     MATLAB with it, at 173 of 252 jobs (seeds 3001 and 3002 complete, 39
     of 3003, 8 of 3004). Nothing ran until Tom logged in again at 08:11.
     No result was lost: the stage writes one file per job and the same
     call resumes. Tom, 2026-11-13 08:15: "pick up everything from where
     it left off. don't worry about deadlines, just do good quality work".
     So the order of decision 18 stands in full (the rest of the main
     grid, the two extra gain levels, then both E:I runs with eleven
     gains), and its "nothing launched after 08:15" no longer applies.
     Relaunched 08:15 with `matlab-opus-2`, pool 12. A worker's MATLAB
     does not outlive the worker; a run that must survive a lost login
     would have to be started outside an agent, which is Tom's to decide.
  21. *Block C is a quick test now; the big grid is for production* (Tom,
     2026-11-13 08:16: "do we really need all 252 for a test? ... a quick
     test, and then when we do the production run, we would do a bigger
     grid"). The relaunch of decision 20 was stopped before it computed
     anything. The test's result is the two complete seeds already on
     disk (3001 and 3002, the whole 9 x 7 grid, 126 jobs), plus two more
     gain levels, 2.8 and 4.0, on the same two seeds (28 jobs; decision
     18's reason stands: at low bias the adapting conditions' best cells
     sit on gain 2.0), and the two E:I networks with one seed and the
     eleven gains (11 jobs each). The partial seeds 3003 (39 jobs) and
     3004 (8 jobs) stay on disk unused and are not finished; the report
     is built from the consolidated table of the 154-job call, which
     holds seeds 3001 and 3002 only, so every cell has the same seeds.
     The first call also checks the stage's resume: it must report 126
     jobs already done. To follow when the bundle branch is merged: the
     stage's size table moves to this test (`fast` = eleven gains, 0.1 to
     4.0, by seven biases, two seeds; `medium` and `production` take the
     gain range to 4.0 as well), so `fast` reproduces the report's run.
     *Tom's clarification the same morning, a standing rule:* every test
     and run is minimal and fast, under about 40 minutes; longer ones wait
     for a later date; what is cut is compute, never code (now in
     CLAUDE.md under "Current work"). The quick test above fits it: three
     separate calls of about 30, 15 and 15 minutes. The `essential` and
     `fast` entries of the stage's size table are to be sized the same way
     when the bundle branch is merged.

### FD-024 Memory capacity across gain and self-negative feedback (block C, follow-on)

- **Status:** in progress (planned with Tom, 2026-11-13). Build:
  `matlab-fable-1`; the first run follows the merge.
- **What and why:** the Jacobian derivation (`Equations_chained_MTS.md`,
  section 10) shows the bias enters the no-adaptation Jacobian only through
  the slopes Phi', and block C found the no-adaptation edge nearly
  independent of bias. Tom: run the memory-capacity sweep with
  self-negative feedback in W varied as well as gain.
- **Tom's decisions (2026-11-13):** the feedback is the diagonal of W
  (W_ii gets -k, through the neuron's synaptic output, depressed by its own
  pools; breaks Dale's law for E cells, accepted and stated); independent
  of the gain, W = g W_drawn - k R_W I with k in units of the bulk radius
  at gain 1; first grid gain by k at the preset bias (0.2), one seed, four
  conditions, about 30 jobs and 30 minutes.
- **Done means:** a `1 x C` model property applied in `get_params` (no
  branch in the dynamics or Jacobian functions; k = 0 bit-identical, the
  ultrarapid and tolerance tiers unchanged); unit tests (diagonal,
  finite-difference Jacobian, `jacobian_times`, eigenvalue shift); both
  equation files; the sweep stage's second axis generalized from the bias
  to any scalar model property, with existing results and job files still
  read and resumed; the first grid run, and the maps and scatters drawn.
- **Related exploration (2026-11-13, merged `1bb77c7`):** on the main
  sweep, without adaptation bias sets the mean rate (r = -0.67) but does
  not track lambda_1 (r = 0.00).
- **Result (first grid, 2026-11-13):** built and merged (`b0d29a4`); gate
  on main (5 tests, ultrarapid 0 differences in 994 leaves); run
  `data/mc_gain_sweep_selffb`: 7 gains (0.22 to 2) by k = 0, 0.5, 1, 2,
  bias 0.2, seed 3001, four conditions, 28 jobs in 30 min, none failed;
  figures `figs/block_C/selffb/`. The k = 0 row reproduces the main run's
  seed-3001 values at bias 0.2. Self-feedback moves the no-adaptation edge
  to higher gain (0.33-0.5 at k = 0, 1-1.4 at k = 0.5, 1.4-2 at k = 1,
  none up to gain 2 at k = 2), which the bias could not do; but memory
  without adaptation does not follow: its best at k >= 0.5 is 6.3, below
  its k = 0 peak of 8.1 and far below the adapting conditions (13 to 15.5).
  At k = 2 no condition turns chaotic and memory stays 3 to 7; at large k
  the no-adaptation network sits at the leak floor (lambda_1 about -10).
  Reading (lead's): a fixed, instantaneous self-inhibition buys stability
  but not memory; adaptation's slow, rate-dependent feedback buys both.
  One seed: a first look. Small open item: the scatter's size legend lacks
  "(R_W)".

### FD-025 Block C in the essential, fast and medium runs

- **Status:** **done** (fast run complete, 2026-11-14). Was: in progress (Tom, 2026-11-13 evening). Build: `matlab-fable-1`;
  then the lead merges, an Opus worker makes an `essential` run of A + C,
  the lead reviews it, and an Opus worker makes a `fast` run.
- **Tom's decisions:** both grids in every mode, gain by bias (gains
  log-spaced) and gain by self-coupling (gains linear, s from -4 to 4);
  sizes essential 3 x 3 x 1 network, fast 7 x 7 x 3, medium 13 x 13 x 10;
  the E:I networks along gain for the gain curves; figures: linear-scale
  maps for both grids, gain curves without the third column, robustness,
  memory capacity against lambda_1 from the self-coupling grid, the free
  exploration scatters, statistics. Block B stays out. The figure choices
  are in the manuscript repo's `docs/final_draft/Figure_plan.md`.
- **Confirmed by Tom (2026-11-13):** "I don't care for the third
  column. We should keep that in" is read as keep the gain curves, drop
  their third column.
- **Result:** essential run of A + C passed (2026-11-13, 59 min, every stage and all 20 figures, `data/mu7chain_AC_essential`, `figs/mu7chain_AC_essential_4cond`); cosmetic points noted (stats box hides points in the rate scatter; zero-self-coupling markers tiny; slope-share x ticks; product line vs zero line in main 4). Before fast the lead set `cfg.mc_lean = true` in the A + C bundle (`203d4f6`): fast runs block A's memory capacity, and the full-trajectory path needs about 17 GB per trial. Fast run launched after it (`matlab-opus-2`, pool 12).
  **Fast run (2026-11-13 20:42 to 2026-11-14 04:37, 7.6 h of analyses):** every block A stage and block C's two 7 x 7 x 3 grids with the E:I networks; 336 C jobs, none failed. One stage failed, `mc_example` (the reservoir's own copy of the shared-build check lacked the std_clipped rule of `4df667e`); fixed by making the check one function, rerun alone, figures redrawn; both manifests 48 of 48. The statistics' Gaussian fits are now bounded and rejected fits quoted as measured widths. The lead's `mc_lean` commit `203d4f6` had broken `test_mc_gain_bias_bundle` (not run before the commit); fixed in the same merge. Open, Tom's: block A figure layout (legend over R2 curves in the memory-capacity figure; no-adaptation curves leave main 4's y range; product's green line against the green zero line).

### FD-026 Noise-switch rollouts in the runs

- **Status:** **done** (2026-11-14). Was: in progress (Tom, 2026-11-14). Registration: `matlab-opus-3`.
- **What:** copies of one network share the noise for 10 s and then each
  runs on its own noise seed; how fast the copies drift apart, per state
  variable and condition. Built and merged at `afd4531`
  (`noise_seed_schedule` on the model, `run_noise_switch_rollouts`,
  `fig_noise_switch_rollouts`); gates on main passed there (quick suite 84
  of 84, stages tier exact). Tom: "it should be added to our set of
  analyses and figures which get generated when a fast, medium or other
  run is done."
- **Lead's decisions:** an opt-in stage `noise_switch` named by
  `mu7chain_AC_config` in every mode (not a stage of every bundle); sizes
  essential 4 copies and 5 s rollout, fast 8 and 10 s, medium 16 and 20 s,
  production 32 and 20 s (the first run's 5 s left several variables short
  of their plateau); the existing fast run is completed by running this
  stage alone into its run directory and drawing only its figures.
- **Not changed, waiting on Tom:** the summary figure's "early growth
  rate" panel fits an exponential to a rise that is a power law, so it is
  not comparable with lambda_1; the lead proposed replacing it with the
  power-law exponent.
- **Result (2026-11-14):** merged `efc3692`: the opt-in stage `noise_switch` in `mu7chain_AC_config` for every mode, its figure entry, tests (the end-to-end one on the slow list). The fast run was completed with it (0.5 min on 4 workers) and both fast figure sets drawn. With the 10 s rollout the chained MTS copies do not reach independence in x, r or theta (plateau about 1.1 against sqrt(2), still rising), where the other conditions do. lambda_1 in the figure's legend comes from a 5 s window and is rough (1TS -0.14 in the first run, +0.17 in this one). Open: the growth-rate panel (Tom's).

### FD-027 Release noise: a gamma process in the synaptic output

- **Status:** done (2026-11-14 night; planned with Tom and approved the
  same day). The plan is `docs/Plan_release_noise.md`; it has the design,
  the tests, the order of work and the risks.
- **What:** a second noise source beside the Wiener term: spontaneous
  release as a non-negative gamma process in the synaptic output, reaching
  the network through the weights, depleting the pools and seen by the
  memory readout. Off by default; existing analyses keep it off and must
  not move by a bit. New: three memory-capacity maps (gain by
  sigma_gamma, self-coupling by sigma_gamma, gain by sigma_u) and two
  time-series figures (four conditions at three noise levels, Wiener and
  gamma), in the A + C bundle.
- **Tom's decisions (2026-11-14):** the amplitude of the release noise
  scales with the pool (release = F (r dt + dR), dR a gamma increment
  that does not depend on the state; the equation he first wrote); the
  noise axis is sigma_gamma at a fixed small leak; the new maps read the
  release through a tau_d filter; a matching Wiener map is made too; top-K
  on the mean-dynamics Jacobian with Benettin as the pathwise check; no
  agent run over about 10 minutes except ONE essential run at the end (no
  second one); the Fable worker writes the difficult numerical code, Opus
  workers the figures, configurations and sweep plumbing; `SRNNModel2` is
  defunct and gets no support.
- **Lead's decisions:** names `release_rate` (r_s) and `release_sigma`
  (sigma_gamma), `1 x C` by presynaptic type; r_s = 0.01 and sigma_gamma
  up to about twice the Wiener-equivalent level for the new figures, the
  constant to be measured; the three new maps share the filtered readout;
  release noise on the lean memory path only; the realized release is
  recovered from the stored state and the increment rather than kept as a
  passive state variable (the design review proposed the state; Tom's rule
  against state that means nothing to the dynamics decides it).
- **Found while planning, reported, not fixed:**
  `SRNN_ESN_reservoir.run_reservoir_esn` clears the noise increments before
  `run_memory_capacity` computes Lyapunov exponents, so Benettin on a noisy
  reservoir re-integrates without the noise. The sweeps do not use that
  path.
- **Progress (2026-11-14):** merged: P2 the noise-levels time-series
  figure (`5ffbef3`), P1 the sweep's general first axis (`cd3b891`), N1
  release noise in the model class (`76201a0`; quick suite on its branch
  86 of 86, no reference touched). Running: N2 the reservoir's lean path
  and filtered readout (`matlab-fable-1`); the gate on merged main and the
  gamma time-series figure (`matlab-opus-3`).
- **Lead's decision after N1, the noise axis stays as planned:** r_s = 0.01
  and sigma_gamma from 0 to 0.014. N1 measured that no single
  Wiener-equivalent level exists: equating the variance injected into x
  with sigma_u = 0.025 gives sigma_gamma of 0.0047 (no adaptation), 0.0089
  (1TS), 0.0115 (chain) and 0.0259 (product), because the release is
  scaled by each condition's pools. So the axis is read in its own units
  and the maps' captions give these values; the plan's sentence "equal
  positions on the two axes mean about equal noise" is withdrawn. The axis
  is not widened: at a fixed leak a larger sigma_gamma means rarer, larger
  events (at 0.014 the equivalent pool is about 13 vesicles; at 0.05 it
  would be one), and a larger leak moves the mean network (r_s = 0.01
  alone moves the 1TS lambda_1 from +0.37 to +0.11). Reaching the product
  form's equivalent would need a larger leak: a choice for Tom after he
  sees the first maps.
- **Also from N1:** the net release of a step is not exactly non-negative
  (with a zero draw the leak and the kick cancel to second order in the
  step, about -1e-4 of r_s dt); pools never go negative. Entry points that
  choose their solver from `sigma_u_noise` alone (`run_memory_capacity`,
  `run_dc_lle_analysis`, the sweep driver's pre-flight) are being checked
  in N2 to fail loudly rather than run without kicks.
- **Progress (2026-11-14, later):** gate on main at `76201a0`: quick suite
  87 of 87 (864 s), stages tier exact. Merged: N2 (`bd2de69`), release
  noise in the reservoir on the lean path, the increments held per segment
  (`wiener_segments`, bit-identical to one pass), the readout
  `'release_filtered'` (the release through a tau_d filter, computed from
  the stored states and the increments, no model state), the sweep's
  `readout_signal` option; the non-lean path refuses release noise.
  Running: N3 (`matlab-fable-1`: top-K against Benettin, step size, the
  exact tier `rapid_release`, the tolerance suite `release`, mutations,
  equations) and P3 (`matlab-opus-1`: the three grids and their figures in
  the bundle).
- **Lead's decision after N2, which replaces "the noise axis stays as
  planned" above: the noise axes are a zero level followed by log-spaced
  levels, and the leak is r_s = 0.002.** N2 measured memory capacity on
  the chained MTS network at the preset point with the filtered readout:
  11.2 with no noise, 16.1 with the leak alone at r_s = 0.01, 7.1 at
  sigma_gamma = 0.0014, 0.9 at 0.014, and 0.8 at sigma_u = 0.025. So a
  linear axis from 0 to 0.014 would be floor at every level but the first,
  and the planned leak by itself moves memory capacity by almost half,
  which would make the zero-noise column of the new maps a different
  network from the existing maps. Starting values: sigma_gamma in {0,
  5e-5 to 5e-3 log-spaced}, sigma_u in {0, 2.5e-4 to 0.025 log-spaced};
  P3 calibrates both ends with at most eight single runs (where memory
  capacity is still within about 10 % of the leak-only value, and where it
  has fallen to about 1) and writes the measurements beside the levels in
  the config. What turned out wrong: the plan sized the axes from the
  variance injected into x, and memory capacity is far more sensitive to
  noise than that scale suggests (the paper's sigma_u = 0.025 leaves less
  than one unit of memory capacity on this readout).
- **Merged (2026-11-14 evening): P3 (`3e0c43f`) and N3 (`cdf3afd`).** P3:
  the grid table's spacing `'zero_log'` on either axis, a grid's own
  `model_args` and `readout_signal`, the three noise grids, their maps,
  robustness and statistics, the two time-series entries; block C is 51
  jobs at essential. N3: the sweep's `lya_method` option, the exact tier
  `rapid_release`, the tolerance suite `release` (20 of 20 mutations
  caught), the equations as implemented (a section in
  `Equations_stability_paper.md`; section 13 of the chained-MTS file).
  N3's worker was cut off once by a server error and resumed from its
  transcript; nothing was lost.
- **Lead's decisions at these merges:**
  1. **The leak is r_s = 0.002.** P3's calibration (chained MTS, gain 1,
     filtered readout): memory capacity 11.2 with no noise, 12.5 with the
     leak alone (16.1 at r_s = 0.01). It still moves the network by about
     12 %, so the zero-noise row of a release map is not the network of
     the other maps; the report says so. A smaller leak would shrink that
     but makes events larger at a given sigma_gamma.
  2. **sigma_gamma runs 0, then 1e-4 to 1e-2 (log).** The worker chose a
     top of 2e-2 to reach the floor; the lead set 1e-2. At the leak the
     mean event size is sigma_gamma^2 / r_s: at 2e-2 that is 0.2 against
     tau_rel = 0.25, one event per pool about once per 100 s per neuron,
     which is not spontaneous release; at 1e-2 it is 0.05 (a pool of about
     five vesicles) and memory capacity is already 1.56. Calibration: 12.24
     at 1e-4, 10.34 at 5e-4, 5.95 at 2e-3, 1.56 at 1e-2.
  3. **sigma_u runs 0, then 2.5e-4 to 0.025 (log)**: memory capacity
     10.32 at 5e-4, 7.44 at 2.5e-3, 2.76 at 1e-2, 0.8 at 0.025.
  4. **The maps' lambda_1 stays on top-K under release noise.** N3: top-K
     (mean-dynamics Jacobian) against Benettin (same increments), four
     conditions, n = 100 over 300 s and n = 500 over 100 s, at (r_s,
     sigma_gamma) from (0.002, 0) to (0.01, 0.014): largest difference
     0.031 1/s, no trend in sigma_gamma, no consistent sign, the same size
     with the leak alone. The plan's risk of a bias growing as
     sigma_gamma^2 does not apply: with state-independent increments the
     pathwise tangent multiplies a pool's perturbation by a factor whose
     logarithm has mean zero. The N2 case (n = 50, -2.14 against -2.84) was
     a path effect of a 3 s window: on 300 s both estimators give -2.14
     with the leak alone and -2.78 with kicks. `lya_method = 'benettin'`
     is an option of `run_mc_gain_sweep`; the stage plan does not pass it
     on (a one-word addition to its run options if a bundle ever wants
     it; suggestion, not done).
  5. **200 Hz stays.** Same increments at 400 and 200 Hz: stable cases
     agree to 1 to 2 % of the spread of x and 0.008 in lambda_1; chaotic
     cases differ by no more than a second noise realization does.
  6. The new tolerance reference is 15 MB, in line with the other suites
     (9 to 14 MB); kept.
  7. To make room for the one essential run, the essential run of
     2026-11-13 was renamed, not deleted:
     `data/mu7chain_AC_essential_2026-11-13` and
     `figs/mu7chain_AC_essential_4cond_2026-11-13`.
- **Also from N3, for the report:** at (0.002, 0.01) the exact kick's mean
  spontaneous release is 0.91 r_s (the exact pool update releases less
  than the linear law for large events).
- **Result (2026-11-14 night):** built, merged (`76201a0`, `bd2de69`,
  `3e0c43f`, `cdf3afd`), gated at `cdf3afd` (quick suite 90 of 90 in
  1034 s; stages tier exact, 1245 of 1245 leaves) and pushed (`70bec07`).
  **The one essential run** of `mu7chain_AC_run('essential')` at `70bec07`
  on 12 workers: 1 h 40, every selected stage ok, 51 of 51 block C jobs
  with no failed row (58.9 min), 32 of 32 figures; data
  `data/mu7chain_AC_essential`, figures
  `figs/mu7chain_AC_essential_4cond`. The worker did not use a timer (a
  timer callback does not run in a worker's no-desktop MATLAB); it made
  one blocking call through a wrapper outside the repo with marker files.
  - Memory capacity / lambda_1 (input on), one seed, filtered readout.
    Gain 0.632, release noise sigma_gamma = 0 / 1e-3 / 1e-2 (leak 0.002):
    none 0.11 / 0.09 / 0.12; 1TS 12.4 / 4.3 / 1.1; chained MTS 11.6 / 4.1
    / 1.1; product MTS 9.1 / 3.0 / 0.9. Gain 0.632, Wiener sigma_u = 0 /
    2.5e-3 / 2.5e-2: none 0.11 / 0.11 / 0.11; 1TS 12.6 / 4.1 / 0.7;
    chained 11.7 / 3.8 / 0.7; product 9.2 / 2.8 / 0.5. Gain 1 (the
    self-coupling grid at s = 0), sigma_gamma = 0 / 1e-3 / 1e-2: none
    0.08 / 0.15 / 0.12; 1TS 9.5 / 6.2 / 1.1; chained 12.5 / 8.5 / 1.6;
    product 13.4 / 5.0 / 1.6.
  - Read with care (3 x 3 levels, one seed): either noise source at its
    middle level cuts memory capacity to about a third at gain 0.632 and
    to about 1 at the top; lambda_1 of the stable adapting networks does
    not move with noise (1TS -0.39, both MTS forms -0.10 at gain 0.632);
    at gain 1 the chained form keeps the most at the middle level. At
    gain 0.632 the leak alone changes memory capacity by about 1 %
    (against 12 % at gain 1).
  - Consistency: the Wiener grid's sigma_u = 0 row and the self-coupling
    grid's s = 0 row are the same network at gains 0.1 and 4; lambda_1 is
    identical to all 16 digits in the four conditions; memory capacity
    differs by the readout only (6.78 filtered against 6.52 synaptic for
    chained MTS at gain 0.1).
  - Cosmetic, not fixed: the maps' caption says the noise axis is broken
    below the lowest positive level but no break mark is drawn; in the
    time-series figures the product column's lowest x tick touches the
    neighboring panel.
  - Open, Tom's: whether these go into the paper; a fast run (block C
    about 11 h 40 with the noise grids); the leak's size (a larger leak
    is needed to reach the product form's Wiener-equivalent level); the
    reservoir's Benettin-without-noise defect noted above.

### FD-028 A run mode between fast and medium, sized for about 20 hours

- **Status:** done (asked for by Tom on the evening of 2026-11-14; the
  run ended 2026-11-15 19:18).
- **What:** a run mode `fastmedium` between `fast` and `medium`, sized so
  that `mu7chain_AC_run('fastmedium')` (blocks A and C, both figure sets)
  takes about 19 hours on 12 pool workers and no more than 20; then that
  run, launched by an Opus worker in its own MATLAB session. Tom: "rather
  than 13 by 13, maybe you go with 9 by 9 on some of those memory
  capacity tests ... scale things reasonably. I still want as high of
  resolution as I can, but we have to fit within 20 hours." This run is
  Tom's explicit instruction; the rule that agents do not start `medium`
  or larger runs is otherwise unchanged.
- **Done means:** the mode is in `run_mode_names` and every stage's size
  table, no existing mode moves, the quick suite and the stages tier
  pass, the run is launched and its result reported.
- **Lead's decisions:**
  1. **No new essential run for the timing.** Tom suggested one; two runs
     on the same code already give per-stage times: the essential run of
     2026-11-14 (1 h 40, with the noise grids) and the fast run of
     2026-11-13 (7.6 h). Repeating an essential run would cost 1 h 40 and
     add nothing.
  2. **The timing model for block C:** 10.24 worker-minutes per job
     without release noise (fast run: 336 jobs in 286.7 min on 12
     workers), 1.35 times that with it (157 s against 116 s per
     condition-run, FD-027). It reproduces the essential run's 58.9 min
     once the partly idle last wave of 51 jobs on 12 workers is counted.
  3. **Block C is 9 x 9 levels x 2 networks:** 846 jobs, 324 with release
     noise, about 13.6 h. 9 x 9 x 3 would be 20.5 h for block C alone and
     11 x 11 x 2 20.2 h; an even count would lose the zero level of the
     symmetric axes (bias 0, self-coupling 0). Two networks give a median
     and a spread per cell.
  4. **Block A gets about 4.5 h**, each stage between `fast` and `medium`
     within a per-stage budget (sweeps 90 min, resolution before reps;
     transient gain stays at `fast`'s 76 min); the noise switch takes
     `medium`'s size. With the figure passes the estimate is about 19 h.
- **Built and merged (2026-11-14):** the mode `fastmedium` (worker's
  commit `60e08d8`), gated on its branch: quick suite 90 of 90 (16.9
  min), stages tier exact; every existing mode's planning outputs
  `isequaln` to before, except the block C stage's time estimate, which
  now counts a release-noise job at 1.35 times a plain one. Sizes (fast /
  fastmedium / medium) and estimates:
  - 1-D sweeps 5 x 5 / 11 x 7 at fast's window / 11 x 15: 28 min
  - tau sweep 7 x 7 / 11 x 7 at medium's 50 s window / 11 x 25: 16 min
  - joint sample 128 points / 192 points, 4 levels / 128 at fs 400: 40 min
  - memory capacity 5 / 15 / 15 trials: 15 min; mc_example medium's: 5 min
  - eig heatmap T 40, 40 samples / T 60, 80 samples / T 100, 150: 18 min
  - numerics: medium's windows for checks L and C, fast's for A and B: 18 min
  - Lyapunov spectrum T 20 / T 40, 1 seed, K 50 / T 40, 3 seeds, K 200: 8 min
  - transient gain: fast's: 76 min; local Lyapunov: 8 min; dc_lle 15 seeds: 19 min
  - noise switch 16 copies x 20 s: 3 min
  - block C 9 x 9 x 2: 846 jobs (324 with release noise), 819 min
  - total about 18 h 25: block A 4 h 15, block C 13 h 40, the rest 0.5 h.
- **Lead's decisions at the merge:**
  5. **The bias axis stays nine evenly spaced levels** (-0.6 to 0.6 in
     steps of 0.15), so the preset's bias 0.2 is not a level. The maps
     are unaffected. In the gain-curves figure the main network's row is
     drawn at bias 0.15 and labeled "nearest to 0.2", while the E:I
     networks run at 0.2. Adding 0.2 as a tenth level would make the map's
     bias axis irregular; the mismatch is stated in the figure and here.
     If Tom wants the rows at exactly one bias, the main network can be
     run along gain at its own bias as a variant (18 jobs).
  6. The worker's note that `mc_example` failed in the fast run refers
     to the first pass of that run; the cause was fixed and merged
     (`a6a1095`) and the stage passed when rerun.
  7. The least certain estimates are numerics and the eigenvalue heatmap
     (the logs give no per-block times); the margin to 20 h is about
     1.5 h.
- **Result (2026-11-15):** `mu7chain_AC_run('fastmedium')` at `06ef945`
  on 12 workers, launched by an Opus worker in its own MATLAB session:
  **19 h 28** (2026-11-14 23:50 to 2026-11-15 19:18), inside the 20 h
  limit. All 12 stages ok; block C 846 of 846 jobs, no failed row; both
  figure sets 60 of 60. Data `data/mu7chain_AC_fastmedium`; figures
  `figs/mu7chain_AC_fastmedium_3cond` (the paper's three conditions) and
  `..._4cond`.
  - Times against the estimates (min): sweeps 83.2 / 84; memory capacity
    15.7 / 15; mc_example 3.6 / 5; eig heatmap 16.6 / 18; numerics 20.6 /
    18; Lyapunov spectrum 8.0 / 8; transient gain 77.2 / 76; local
    Lyapunov 7.9 / 8; dc_lle 28.3 / 19; block C 873.4 / 819; noise switch
    1.4 / 3; the two figure passes about 29. Block C ran 7 % over: 64
    jobs an hour on the first grids, about 48 once the noise grids
    dominated, so the Wiener grid's jobs cost more than a plain job too
    (the model counted only the release grids as heavier). For the next
    estimate: about 12.4 worker-minutes a job averaged over the five
    grids.
  - **The numerics stage's verdict is FAIL on two claims** (a verdict,
    not a stage failure), at this mode's windows (medium's for checks L
    and C): L (SRA1 against ode45, Benettin) no adaptation 0.252 against
    0.05 (scatter 0.674), chained MTS 0.0422, inside 0.05 but above its
    scatter limit 0.0366; C (Benettin and top-K against QR, reduced
    network) chained MTS 0.0211 and 0.0237 against 0.05 and 0.02. 1TS and
    product MTS pass both; the Jacobian check passes in all four
    conditions (about 1e-10). Not investigated; raised for Tom.
  - Drawn as designed, reads oddly: in the chained-MTS columns of the
    three noise maps lambda_1 at gain 1 sits at about zero, so the
    lambda_1 = 0 edge zigzags between cells. In the gain-curves figure
    the main network's row is at bias 0.15 (labeled nearest to 0.2) and
    the E:I rows at 0.2 (decision 5).
  - The request was first dated 2026-11-15 in this entry, `CLAUDE.md` and
    code comments; it was made and merged late on 2026-11-14 and the
    dates were corrected after the run.

### FD-029 The memory-capacity grid figure restyled; one grid in the runs

- **Status:** in progress (asked for by Tom, 2026-11-16, from Brian's
  feedback:
  `../StochasticPlasticDynamicalSystemPaper/docs/final_draft/feedback_from_Brian/memory_capacity_grid_figure_feedback.md`).
- **What:** (1) the maps: no ticks on the top and right, no lambda_1 = 0
  line, no saturated or silent markers, no spread row; a three-color
  diverging colormap with a dark center for lambda_1 and a white-to-that-
  color map for memory capacity. (2) The grid: self-coupling -4 to 6, gain
  0.05 to 5; 11 x 11 at `fastmedium`, 21 x 21 at `medium`, at least five
  networks per cell at both. (3) Only the gain by self-coupling grid runs
  in the bundle from now on. (4) A revised figure drawn from the run of
  2026-11-15 into `figs/revised_figures/`; the new sizes wait for Tom's
  next run.
- **Done means:** the options exist with tests, existing figures unchanged
  unless the bundle asks for the new style, the quick suite and stages
  tier pass, the revised figure is drawn and looked at.
- **Lead's decisions:**
  1. The style changes are options of `fig_mc_gain_bias_maps` whose
     defaults keep today's figure; the bundle's entry sets them. The grids
     that no longer run stay defined and selectable (`cfg` names which
     grids run), so nothing is deleted and an old run still draws.
  2. The gain axis of the self-coupling grid stays linear, as it is now;
     the feedback gives its range only. With 0.05 to 5 the preset's gain
     of 1 is not a level at 11 or 21 levels; flagged for Tom.
  3. `essential` and `fast` keep their sizes (3 x 3 x 1, 7 x 7 x 3) with
     the new ranges; the feedback names fastmedium and medium only.
- **Tom's answers (2026-11-16), which replace decisions 2 and 3:**
  - The gain axis of this grid is **log-spaced**, 0.05 to 5; whether gain
    1 is a level does not matter.
  - `essential` is **7 x 7 x 2** on this grid; `fast` stays 7 x 7 x 3.
  - **Two 1-D noise sweeps at the preset network replace the 2-D noise
    grids** in the runs: memory capacity against sigma_u (release off)
    and against sigma_gamma (leak 0.002, Wiener off), both through the
    filtered readout. Lead's sizes (noise levels including zero x
    networks): essential 5 x 2, fast 7 x 3, fastmedium 11 x 5, medium
    21 x 5. A new figure draws both in one sheet; a preview is drawn from
    the 2026-11-15 run's rows at gain 1.003.
- **Result (2026-11-17, done):** merged `0050ccc` and `8f01c03` (guppy on
  the symlog lambda_1 scale, Tom's choice). The overnight run
  `mu7chain_gainbias_run('fastmedium')` at `2cc5d3f` on 12 workers: 7.41 h
  (2026-11-16 22:20 to 2026-11-17 05:45), 715 of 715 jobs, no failed row,
  7 of 7 figures; data `data/mu7chain_gainbias_fastmedium`, figures
  `figs/mu7chain_gainbias_fastmedium_3cond`. Measured cost 7.43
  worker-minutes per three-condition job (estimate 7.89). Gain by
  self-coupling map, median of five networks: peak memory capacity 9.5
  (none, gain 0.32), 15.0 (1TS, gain 0.79), 14.4 (chained MTS, gain 0.79),
  all at s = 0; share of the map at or above half the best of any
  condition 0.02, 0.10, 0.21; measured half-maximum width along gain at
  s = 0: 1.99, 2.07, 2.27 octaves (all three Gaussian fits rejected).
  Noise sweeps at gain 1: memory capacity at zero noise about 10.4
  (chained) against 3.8 (1TS), chained above 1TS at every level until
  both reach the floor; lambda_1 does not move with either noise.
  Cosmetic, not fixed: the scatter's marker-size legend runs to -6 though
  the grid stops at -4.

### FD-030 Product MTS leaves the larger runs: three conditions from fast upward

- **Status:** in progress (Tom's decision, 2026-11-16).
- **What:** Tom: "It would be fine if we started leaving off the prod MTS
  ... I've decided that it will not go into the paper. We will only keep
  4 conditions for the essential run and for test. For fast, fastmedium,
  and medium, we will only have chained MTS, not prod MTS. And there will
  only be 3 condition figures then." So at `fast` and above the mu7chain
  bundles (block A, block C, A + C) simulate three conditions (no
  adaptation, 1TS, chained MTS) and draw the three-condition figure set
  only; `essential` and the tests keep four conditions and the
  four-condition set. This replaces "every analysis runs four conditions"
  (to-do list, block A, 2026-11-11) for those modes.
- **Done means:** one place states which conditions a mode runs; every
  stage of the bundles honors it; a three-condition run directory draws
  its figures; `essential` and the tests are unchanged; the quick suite
  and the stages tier pass.
- **Lead's decisions:** `medium2` and `production` follow `medium`. The
  product route model, its preset conditions and its tests stay in the
  code; only what the larger runs simulate changes.
- **Result (2026-11-17, done):** merged `60a6f0b`, `3121514` (quick suite
  90 of 90, stages tier exact on the final code). `cfg.run_conditions` by
  mode in `mu7chain_config`; first used by the overnight block C run
  (FD-029, result): three conditions, 7.43 worker-minutes a job.

### FD-031 Every figure fix of the 2026-11-17 review comes back on a new run

- **Status:** open (Tom's instruction, 2026-11-17).
- **What:** Tom: "all fixes must be made so that they would come back on a
  new run. patch work fixes are not acceptable." During the figure review
  of 2026-11-17 workers fixed figures by redrawing them from saved data,
  some through functions the run pipeline never calls, some through
  scripts with hard-coded run folders. A fix counts as done only when the
  run that produces the figure (`mu7chain_AC_run`, `mu7chain_gainbias_run`,
  the IED stimulation run, the clinical runner) regenerates it, unchanged,
  from a clean `main` with no hand step.
- **Done means:** for every row below, a fresh `fast` (or `essential`)
  run of the named bundle writes the figure with the fix into its own figure
  root, the paper repo's `figure_sources.json` points at that output, and a
  test or registry check fails if the entry is removed. The quick suite and
  the stages tier pass.
- **Already permanent** (in code the runs call, merged to `main`):
  - Fig 4: panel letter (A) placed like (B) (`style_main4_grouped`, 23334d5).
  - Fig 6: panel A lower limit −0.2, no mean markers (`style_main6_grouped`,
    23334d5).
  - Fig 7's own styling (canvas 1100 px, gain ticks 0.05/0.25/1/5, σu ticks
    in 1-sig-fig scientific notation, (C) median + IQR only and no markers,
    "Self-Coupling, s", letters A/B/C) is in `fig_main_mc_grouped`
    (2628d36, 03547af, db3ba85) — but see item 1: no run calls it.
  - Fig 8's styling (mirror layout, 9-pt text, 12-pt letters, no-removal
    clinical PSD option) is in `fig_stim_combined` (cb7fc92, e875b60,
    14efabf) — but see items 4–6: it is built by a script, not a run.

**To do**

1. **Fig 7 into the block C run.** Add `fig_main_mc_grouped` to
   `mu7chain_gainbias_config`'s `cfg.figures`, after its two sources
   (`fig_mc_maps_selfcoupling`, `fig_mc_noise_sweeps`), `in_paper` true,
   writing to `<fig_root>/fig_main_mc_grouped/`. Also into the A + C bundle
   (`mu7chain_AC_config`) if that bundle still draws block C.
2. **Fig 7 letter (B).** It sits beside the bottom of the memory-capacity
   row; place it at the top of the λ1 row, at (A)'s offset from its own row
   (Tom: (A) top row, (B) bottom row, (C) noise).
3. **Placeholders out of the registry.** `grouped_figure_registry` still
   registers `fig_main7_grouped` and `fig_main8_grouped`, placeholders that
   are not the paper's Figs 7 and 8 (handoff 2026-11-17). Drop them, or mark
   them `in_paper` false, so a run's manifest lists only real paper figures.
4. **IED stimulation block run as a run, not an exploration.** Move
   `scripts/explorations/IED_model/ied_stim_blocks.m` and
   `fig_ied_stim_blocks.m` into the paper scripts as a bundle with a config
   (12 networks 42 73 101 137 211 307 409 503 601 709 811 907, 4 + 4
   five-minute blocks, input 0.2, run13 model), a `<name>_run('<mode>')`
   entry point, a dated run folder under `data/IED_model/` and figure root
   under `figs/IED_model/`, and register its figures: the model traces /
   normalised rate / PSD source figure, the standalone rate figure, and the
   **supplementary state-change figure** (rate, SFA, Depression = 1 − b₁).
5. **Fig 8 built by that run.** The combined figure is made by
   `scripts/paper/make_fig_stim_combined_v2.m` with hard-coded paths (model
   run `stim_blocks_20261117`, clinical folder, and the clinical PSD from the
   exploration folder `psd_2hz_check`). Make it a registered figure of the
   IED stimulation run (item 4) that takes the clinical figure folder from
   one config setting, writes into that run's figure root (never
   `git add -f`: clinical recordings), and drops `stage`.
6. **Clinical panels regenerated by the clinical runner** (in
   `cscs_stim_stability`, coordinate with the CSC session): rerun
   `run_manuscript_stim_awake` on master (dcb7e98 has the new defaults: no
   harmonic removal, every bin drawn) so `tica_awake/panels/` itself carries
   the no-removal PSD, and point item 5 at `panels/`, not `psd_2hz_check`.
   **Cleaning decided (Tom, 2026-11-17): `tica_awake_best`** (v4awake for
   885, 987, 877; v5 for the rest; 926 and 1533 still excluded by hand), so
   the rerun and Fig 8's clinical panels use that run, not `tica_awake`.
7. **Fig 3 new layout as the paper default** (approved by Tom 2026-11-17;
   option `show_lambda_row` false, 2b95c89). Make that layout the default of the paper's group 3 (through
   `grouped_figure_registry`/`fig_grouped_main` or the bundle config), not an
   option only a hand call sets.
8. **Production top-K: K = 150** (Tom, 2026-11-17; timing: about 11–12 min
   for three conditions on an idle machine). Put it in the run config of
   `local_lyapunov` for the production mode. The multiple-timescale
   expansion does not converge in K; the caption calls it a lower bound.
9. **Exploratory eigenvalue-by-step figure.** If Tom keeps it, register it
   (stage + figure) in the A + C bundle; if not, leave it in explorations.
10. **Paper repo.** Since 2026-11-17 the paper repo keeps committed copies
    of every figure in `figures/` (`set_figs.py --sync`, provenance log in
    `figures/PROVENANCE.md`). After items 1–5, point `figure_sources.json`'s
    `figures` entries at the run outputs (no hand-named folders such as
    `stim_combined_v2`), run `uv run set_figs.py --sync`, commit and push the
    paper repo, and update the Fig 8 comment in `Manuscript5.md`.
12. **Fig 2F plots b₁** (Tom, 2026-11-17: b₁ scales 0 to 1 and is the
    synaptic depression). Make group 2's row F plot the first depression
    variable b₁ for every condition (state which variable in the provenance),
    labelled synaptic depression.
13. **Numerics acceptance** (Tom, 2026-11-17): check L uses ≤ 0.05 alone
    (scatter clause dropped); check C top-K vs QR ≤ 0.03. Being done on
    branch `numerics-fs`; the verdict must print that both were changed after
    the fastmedium run. Production fs stays 400 Hz.
11. **Guard.** A test (quick suite) that every figure the manuscript embeds
    has a registered entry in some bundle config: a list of the paper's
    figure names checked against the bundles' `cfg.figures`.

- **Rule for workers from now on (lead):** a figure fix is briefed as a change
  to the function *and* its registration in the run config; a redraw by hand
  is only a preview.

**Work split (lead, 2026-11-17; Opus 5.5 workers only, Tom).** Four
parallel jobs with no shared files; each in its own FractionalReservoir
worktree from `main`, committed on its own branch, merged by the lead after
review. Pool: 3 each (12 in all).

| Job | Worker | Items | Files it owns |
|---|---|---|---|
| J1 Figure registration | matlab-opus-4 | 1, 2, 3, 11 | `scripts/paper/mu7chain_gainbias_config.m`, `scripts/paper/mu7chain_AC_config.m`, `scripts/paper/grouped_figure_registry.m`, `src/figures/fig_main_mc_grouped.m`, a new test |
| J2 Block A figures | matlab-opus-5 | 7, 8, 12 | `src/figures/fig_grouped_main.m`, `src/figures/fig_main3_stability.m`, `src/figures/fig_main2_dynamics.m`, `src/analysis/run_paper_illustrations.m`, `scripts/paper/mu7chain_config.m` |
| J3 IED stimulation run and Fig 8 | matlab-opus-6 | 4, 5 | new `scripts/paper/ied_stim_*` bundle, `scripts/explorations/IED_model/ied_stim_blocks.m` and `fig_ied_stim_blocks.m` (moved), `src/figures/fig_stim_combined.m`, `scripts/paper/make_fig_stim_combined*.m` |
| J4 Clinical panels | matlab-opus-2 | 6 | `cscs_stim_stability` only (its own worktree; tell the CSC session first) |

Item 13 is on branch `numerics-fs` (matlab-opus-1). Item 9 waits for the
eigenvalue-by-step figure (matlab-opus-3). Item 10 is the lead's, after J1
and J3 are merged: point `figure_sources.json` at run outputs.

Each job is done when a fresh `essential` (or `fast`) run of its bundle, from
its branch, writes the figures into the run's own figure root with the fixes,
the guard test passes, and the quick suite passes.

**Addendum (Tom, 2026-11-17): fs = 500 Hz for runs from now on.** Item 14:
make 500 Hz the integration rate of every run mode of the paper bundles
(`mu7chain_config` and what it feeds, the block C config, the IED
stimulation run of item 4), in one place, so the next run uses it with no
hand step. The current 400-Hz data stay as they are; the text is written from
them and updated after the next run. Belongs to job J2 (owns
`mu7chain_config`); J3 sets it in the IED stimulation config. Item 9
(eigenvalue by step) is dropped from FD-031: it is FR-002 in the manuscript
repo, code on branch `eig-by-step-a8ca`.

**Result (2026-11-17).** Jobs merged into main: J2a 77643f7, J3 3337830,
J2b 752eb56, J1 6ab4df6, J5 part 1 678e181 (quick suite 94/94). J5 part 2
redrew every paper figure through its run's registered figure step on the
existing data (A + C partial pass and block C partial pass at 678e181, clean;
`ied_stim_figures('stim_blocks_20261117')`), and the paper repo's
`figure_sources.json` now points at those outputs (paper repo synced and
pushed). Items 1–8, 10–14 done; item 9 moved to FR-002. Left open, small:
- `fig_stim_engages_adaptation` (the two bursting supplementary PNGs)
  simulates a 50-neuron network inside its figure function, so it was not
  redrawn in the figures-only pass; its PNGs date from the 2026-11-15 run.
- `ied_stim_figures` writes no FractionalReservoir git-provenance file (the
  combined figure's provenance names the cscs commit but not the FR commit).
- Stale worktrees under `.claude/worktrees/` from this session to remove.

### FD-032 A ranked Lyapunov spectrum and its histogram on an 80-neuron network, made by every run

- **Status:** in progress (Tom's request, 2026-11-19).
- **What:** Tom: "I think we could probably have a ranked Lyapunov plot and
  histogram in the supplement of the paper ... it should get made when we
  do a run. It should use the 80 neuron network and use topk = 240." At 500
  neurons the leading exponents of a stable adapting network are a band of
  slow single-neuron adaptation variables that top-K never gets past; at
  80 neurons 240 exponents reach well into the spectrum
  (`scripts/explorations/small_network/`, commits `cce0fd9`, `2d5664b`,
  `4bf32d4`).
- **Done means:** an 80-neuron preset in the mu7chain bundle (the mu7chain
  network with only its size changed: n 80, indegree 16, F_ref 80 / 16); a
  stage of the mu7chain bundles that computes the top 240 exponents
  (capped at the state dimension) per condition on it, in every run mode;
  a figure with the sorted exponents against rank and their histogram per
  condition, registered so `make_all_paper_figures` draws it from the run
  directory; a fast test of the stage and figure in the quick suite; the
  existing `lyapunov_spectrum` stage unchanged to the bit (ultrarapid and
  stages tiers pass).
- **Lead's decisions:** the settled window Tom chose from the exploration
  (60 s of settling, 20 s warm-up, exponents accumulated over 80 to 140 s;
  a 10 s window from a cold start put the top band 0.04 1/s too low);
  preset noise on only; the per-neuron spreads as the preset has them; the
  existing `run_lyapunov_spectrum` is reused with new optional arguments,
  not copied; the same network, K and window in every run mode, with more
  seeds in the larger modes.
- **Result (2026-11-19, built, not closed):** preset `..._mu7chain_n80`;
  opt-in stage `lyapunov_spectrum_n80` (`lyapunov_spectrum_n80_stage_plan`,
  `run_lyapunov_spectrum_n80_stage`), named in `cfg.stages` of
  `mu7chain_config` in every mode; `run_lyapunov_spectrum` gains optional
  `T`, `lya_T_interval`, `lya_warmup`, `fs`, `K_max` and caps K at the
  state dimension; `fig_lyapunov_ranked_spectrum` registered in both
  figure sets; `test_lyapunov_spectrum_n80_stage` (27 s). Ran at
  `essential` through `run_all_paper_analyses` with only this stage
  selected (3.9 min on the laptop) and drew through
  `make_all_paper_figures`. **Two things keep it open.** (1) Built on the
  MacBook, where the exact tiers (`test_regression_rapid`,
  `test_regression_stages`) fail by round-off against the workstation's
  references whatever the code; the edited `run_lyapunov_spectrum` was
  shown bit-identical to HEAD's on the stages tier's own call on the same
  machine, and the tolerance tier passes. Both exact tiers are to be run
  on the workstation. (2) On the stage's seed [1 2] the 80-neuron network
  without adaptation is pinned (lambda_1 -6.0, 72 of 80 exponents at
  -1/tau_d) and 1TS has lambda_1 +0.0025; on seed [7 8] (the exploration)
  no adaptation oscillates with lambda_1 +0.17 and 1TS is stable at
  -0.41. The regime at 80 neurons depends on the seed and is not the
  500-neuron network's; whether that is acceptable for a supplementary
  figure is Tom's to decide.
- **To check later (Tom, 2026-11-19):** "you can skip the regression tests
  for now since we aren't on the pc. we can make a note in issues to check
  it later." So on the workstation, before the next real run: 
  `run_all_tests('test_regression_rapid')` and
  `run_all_tests('test_regression_stages')` on commit `d227e95` or later.
  If either fails there, the change to look at first is
  `run_lyapunov_spectrum` (the stages tier calls it with its defaults).

### FD-033 Ritz overlay for Figure 3: the Jacobian projected on the leading Lyapunov directions

- **Status:** in progress (Tom's request, 2026-11-19: "build the Ritz
  overlay for figure 3").
- **What:** the top-K Lyapunov computation carries an orthonormal basis Q;
  H = Q' J Q at a sampled state has the local Lyapunov rates on its
  diagonal and complex eigenvalues (Ritz values) that carry rotation as
  well as growth. Drawn over the eigenvalue density of Figure 3 at the
  same sampled states, they show where the directions the exponents
  measure sit in the complex plane. Specification:
  `../StochasticPlasticDynamicalSystemPaper/docs/future_directions/adaptation_reins_in_outlier_eigenvalues/Complex_spectrum_from_the_Lyapunov_computation.md`.
- **Done means:** `lyapunov_topk` returns H at chosen stored states as an
  option, every existing output bit-identical with it on or off;
  `run_eig_heatmap` makes the Ritz pass when asked (off by default, an old
  run directory still draws); `fig_eig_heatmap` and the composite Figure 3
  draw the overlay as an option under a separate file tag; tests on a
  linear system with known complex eigenvalues, the trace identity on the
  model, and the figure with and without the overlay; one essential-size
  run of the stage with both versions drawn.
- **Lead's decisions:** exact H from one Jacobian product at the sampled
  state (not the interval average from the QR factors, which aliases above
  10 Hz); a second top-K pass with K = 50 in every condition, the existing
  pass untouched; raw and scaled-by-variable-type versions both computed,
  scales per condition; opt-in and a separate `_ritz` file until Tom has
  seen it; condition colors; an optional inset on the real axis near zero.
  Expected at 500 neurons, and to be stated with the figure: in the
  adapting conditions all 50 directions are slow single-neuron adaptation
  modes, so their Ritz values sit on the real axis near -0.1 1/s.

**Note, 2026-11-19 (not an issue):** the pool module of FD-017 left this
repo for the shared `MatlabAgenticOrg` repository (commits `e11aa4e`,
`91f7d17`, `4c75bdb`; Tom's request). FD-017's text above still describes
it under `src/util/`; `CLAUDE.md` has the current arrangement. Each
machine needs that repo cloned and `setup_repo.py` run once.
- **FD-033 result (2026-11-19, built; opt-in, not in any bundle run):**
  commits `1ea6379`, `2f90ec5`, `b22c491`, `d996819`, `8708aec`,
  `0f3c049`, `53640a1`; the real-axis histogram Tom asked for alongside
  it, `e3f833d` (`fig_eig_real_histogram`). Gates on the MacBook: HEAD
  copies of `lyapunov_topk` and of the default `run_eig_heatmap` call
  identical to the edited ones, tolerance tier and the covering tests
  pass, new tests `test_lyapunov_topk_ritz` and `test_ritz_overlay_bundle`
  pass; the exact tiers are deferred to the workstation with FD-032's.
  **What the overlay turned out to be:** the tracked subspace is far from
  invariant under the instantaneous Jacobian (median residual 0.56 / 0.75
  / 0.88 for no adaptation / 1TS / chained MTS), so the Ritz values are
  instantaneous rates of the tracked directions, not approximations of
  eigenvalues. Their median sits on the slow band in the adapting
  networks (-0.098 1/s for chained MTS) and the tracked subspace holds
  little x (0.057), in either norm; how many lie right of zero depends on
  the norm (11.5 % raw, 0.4 % scaled by variable type, chained MTS). The
  full Jacobian itself has eigenvalues right of zero at 27 of 40 sampled
  states of the stable chained MTS network (rightmost +0.4 median, +1.3
  max). Tom's choices: density drawing of the Ritz values, raw norm, no
  text on the panels, one title. Whether it goes into Figure 3 is open.

### FD-034 Figure 3 with panels B and C on one trajectory, 100 directions throughout

- **Status:** in progress (Tom's request, 2026-11-20: "make a new version
  of Figure 3 that is computed from the switching run itself so that B and
  C share the trajectory ... with top 100 Lyapunov exponents, not 50").
- **Why:** Tom's reading of the FD-033 overlay: the Ritz values show where
  in the spectrum the directions sit whose expansion panel B plots. That
  link is exact only if both come from one pass: the diagonal of
  H = Q' J Q holds the local rates B sums, so the real parts of the Ritz
  values at a state add up to the sum of those rates. Today C (density
  and Ritz values) is a separate baseline run with no input steps and a
  top-K pass of its own.
- **Done means:** opt-in, nothing registered changes with it off; at 40
  states evenly over 1 to 40 s of the switching run (5 per input step),
  the full-Jacobian spectra and H from the same top-100 pass whose local
  rates B plots; K = 100 in B, in the Ritz values and in the exponent
  ticks; raw norm, density drawing, inset, no text on panels; the
  composite and the stand-alone C panel at `essential` under
  `figs/fd034_mu7chain_essential_switchK100/`; checks that H's diagonal
  matches the pass's local rates, that early states are aligned, and that
  the option-off output equals HEAD's on the same machine. Exact tiers
  deferred to the workstation with FD-032's and FD-033's.
- **If adopted:** the Figure 3 caption's "In separate baseline
  simulations" and "50 tracked QR directions ($q_{50}$)" change, and the
  quoted growth rates must come from the run that makes the figure.
- **FD-034 result (2026-11-20, built; opt-in, not in any bundle run):**
  commits `b90990f` (the eig-heatmap stage's spectra sampling and Ritz
  pass become shared functions, `jacobian_spectra_at_states`,
  `ritz_pass_at_states`) and `3eb72b6` (`run_local_lyapunov`
  `'spectra_n_samples'`, `'spectra_source'` in `fig_eig_heatmap`,
  `fig_main3_stability`, `fig_grouped_main`, `with_switch_spectra`,
  `test_local_lyapunov_spectra`). States at t = 1, 2, ..., 40 s. The class
  cannot return H from its own pass and `SRNNCellTypePairs.m` was off
  limits (another session's uncommitted edits), so the stage repeats the
  top-100 pass through `projected_jacobian` and errors unless the two
  passes' exponents are bit-identical (they were); folding `H_idx` into
  `compute_lyapunov` would remove the repeat. Gates on the MacBook:
  option off equals HEAD at `essential` (`isequaln`), covering tests
  pass; exact tiers deferred to the workstation; `with_switch_spectra`
  through the two bundle entry points not run end to end. Checks: the
  Ritz real parts sum to trace(H) to 1e-13; H's diagonal against the
  pass's 50-ms rates correlates 0.986 to 0.992; sum of positive diagonal
  entries against panel B's plotted value 0.951 / 0.995 / 0.980 (none /
  1TS / chained MTS); first and second half of the window agree, so 15 s
  of alignment is enough for the distribution (not for rank order inside
  the chained band, -0.080 to -0.111 1/s). At K = 100: median Ritz real
  part -8.95 / -0.456 / -0.097 1/s; Ritz Re > 0 12.9 / 7.8 / 7.2 %;
  full-Jacobian eigenvalues Re > 0 per state, median 8 / 4 / 0; x share
  1.00 / 0.149 / 0.032. Stage 13.7 min on 4 workers; only the dense eig
  step uses the pool. Whether this replaces Figure 3 is Tom's call.
- **Plan for the next version (2026-11-20):** `docs/Plan_Figure3_update.md`
  (new timing: alignment -10 to 0 s, accumulation 0 to 40 s; open
  questions). Not to be executed until Tom says go.
- **FD-034, later the same day (2026-11-20):** Tom chose the switching-run
  version as the paper's Figure 3, asked for a fourth row and released the
  new timing. Commits `99c3466` (the switching-run spectra save the frozen
  gains; `spectra_start_s`, so the first sampled state may come after the
  accumulation start), `08decab` (row D, `'real_histogram_row'`: the
  eigenvalues projected on the real axis against the uniform disk, under
  row C on the same x limits; `fig_eig_real_histogram` takes the switching
  source), `49960a1` (`mu7chain_config`: accumulation from 0 s, alignment
  10 s, simulation from -15 s). No regression reference depends on the
  mu7chain timing (`regression_fast_config` keeps the old one). Run at
  `essential`, serial, 13.3 min, 3.05 GB peak, into
  `figs/fd034_mu7chain_essential_switchK100_t0/`. New against old timing:
  lambda_1 +3.3210 (+3.3288), -0.0036 (+0.0060), -0.0869 (-0.0795); positive
  exponents of 100: 7, 0 (was 1), 0. **The single-timescale lambda_1
  changes sign**; its Benettin value in the same run is -0.0254. The
  trajectory, eigenvalues and gains are bit-identical to the old-timing
  run; only H, the Ritz values, the exponents and panel B moved. Row D,
  eigenvalues right of zero per state against the uniform disk: 8.72 vs
  68.67, 5.00 vs 52.66, 2.00 vs 18.76. Open: the stand-alone C panel still
  has a title line plus an on-panel lambda_1 label; the figure entries
  were called directly with the 3cond set, `make_all_paper_figures` was
  not run; `with_switch_spectra` is not yet the bundle's default.

### FD-035 Complex-plane eigenvalue plots in Tom's style, and which figures could move to it

- **Status:** function built; the paper's figures not changed (Tom,
  2026-11-20: see it on the outlier comparison first, "then we'd probably
  want to see if there's other figures, like maybe figure 3 or others,
  where this type of style could be implemented").
- **What Tom asked for:** axes through the origin, 1:1 aspect, one scale
  across compared panels, a break in the real axis for a far eigenvalue,
  ticks only outside the bulk (recorded in `Figure_style_guide.md`).
- **Built:** `src/plotting/complex_plane_axes.m` with
  `scripts/tests/test_complex_plane_axes.m` (commit `75c5ebd`), and the
  outlier comparison redrawn with it,
  `scripts/explorations/outliers/plane_fig_outliers.m` (`91ec441`),
  output `figs/explorations/outliers/outliers_complex_plane_v2.png`.
  Existing through-origin code it follows: `src/plotting/plot_eigenvalues.m`
  and the Figure 1 discs (no ticks, no break).
- **Known limits:** a right-hand break only; the origin must lie inside
  the window; a line drawn across the gap is not detected. With E-to-E
  x 1.5 and adaptation, one real eigenvalue per state lies far left of
  the window (Re -59 to -42 1/s): a left-hand break would be needed to
  show it.
- **Survey (worker, nothing edited):** `outliers_slow_variables` and the
  eigenvalue panel of `fig_example_timeseries` are easy; the Figure 1
  discs already have the look and could call the function with no ticks;
  Figure 3 panel C (`fig_eig_heatmap` through `fig_main3_stability`) is
  the hard one: the density image can sit under hand-drawn axes, but the
  Ritz inset is a boxed axes placed relative to the panel, the composite
  re-places panels and restyles ticks, and tick clearing needs a bulk
  radius the heat map does not have (the disc of `fig_eig_real_histogram`
  could supply it). `fig_eig_heatmap_imbalance` follows Figure 3.

### FD-036 The outlier complex-plane figure with neurons on the response curve, as a paper figure

- **Status:** wanted for the paper or its supplement (Tom, 2026-11-20, on
  `figs/explorations/outliers/outliers_complex_plane_v3_alt.png`: "looks
  awesome. That, or something like it should go in the paper, or at least
  the supplement"). Not started; placement open (manuscript
  `docs/final_draft_to_do.md`, entry of 2026-11-20).
- **What it is today:** `scripts/explorations/outliers/plane_fig_outliers.m`
  with `'inset', true, 'theory_circle', true, 'mark_outliers', true,
  'inset_split', true`: two networks (reference, E-to-E x 1.5) by three
  conditions; the frozen-gain spectrum at 12 states on shared axes through
  the origin (`complex_plane_axes`), the theoretical bulk radius solid and
  the null-calibrated edge dashed, eigenvalues beyond 1.03 times the
  theoretical radius marked, the uniform-gain diamond beyond a break, and
  at lower right the nonlinearity with one dot per neuron per state,
  E above the curve and I below. Per-neuron states come from re-simulated
  runs (`plane_states.m`), verified against the saved spectra.
- **Tom's choices so far:** axes through the origin, 1:1, one scale, a
  break for the far diamond, ticks outside the bulk only; no ringed
  rightmost markers; outliers marked against the unscaled radius at 103 %;
  no adaptation in dark red; E and I in the established colors; the split
  dots preferred to the mixed dots and to the ribbon variants (`_v4`,
  `_v4_alt`), which he has seen. Other figure details he set aside for
  now.
- **To make it a paper figure:** a registered stage and figure function
  in place of the exploration scripts (saving the per-neuron states and
  gains at the sampled states, so nothing is re-simulated or recovered);
  more seeds, and a decision on which seed is drawn; the run level the
  paper uses, not 500-neuron `essential`; the marking judged against each
  state's own radius or the drawn one (they differ for single-timescale
  in the reference network, 5.8 against 15.7 per state); the one real
  eigenvalue per state far to the left (-59 to -42 1/s) with E-to-E x 1.5,
  which needs a left-hand break or a sentence in the caption; larger break
  marks; a caption and a `_table.md` sidecar; and the choice between a
  figure of its own and the responsiveness panel of the closing figure.

### FD-037 The outlier dose figure for the supplement, with more seeds

- **Status:** wanted (Tom, 2026-11-20, on
  `figs/explorations/outliers/outliers_dose.png`: "a good figure that
  should go into the supplement. We will need it with more seeds
  though"). Recorded in the manuscript's `docs/final_draft_to_do.md`.
- **What it is today:** `fig_outliers.m`, dose section: E-to-E mean at 1,
  1.1, 1.25, 1.5 and 1.75 times the reference, placed by the structural
  outlier over the structural bulk radius; three panels (detachment of
  the rightmost frozen-gain eigenvalue with the uniform-gain diamonds,
  responsive fraction of E neurons, E over I mean gain); three
  conditions; ONE seed ([7 8]); light sampling (401 states, 8 calibration
  states, no full-Jacobian pass); runs in `data/explorations/outliers_dose/`.
  Its detachment is being moved to the theoretical radius the same day.
- **Done means:** the same figure over several seeds (lead's proposal:
  ten), drawn as the median across seeds with the spread, detachment
  against the theoretical radius; the structural outlier of each seed on
  the horizontal axis or its median, stated; a `_table.md` sidecar with
  the per-seed values; no text on the panels; and, for the paper, a
  registered stage and figure function in place of the exploration
  scripts (as FD-036).

### FD-038 The slow-variables figure of the outlier exploration, for the supplement

- **Status:** wanted (Tom, 2026-11-20: "7 should go in the supplement",
  figure 7 of the November 20 figure report,
  `figs/explorations/outliers/outliers_slow_variables.png`). Not started.
- **What it is today:** `fig_outliers.m`, section 4: two networks
  (reference, E-to-E x 1.5) by three conditions, a close-up
  ([-14, 10] x [-9, 9] 1/s) of the dense full-Jacobian spectrum at the 12
  calibration states of one seed; open markers the rightmost frozen-gain
  eigenvalue, filled markers its continuation in the full Jacobian (the
  eigenvalue whose dendritic pattern overlaps it most), each with its
  conjugate; no adaptation in dark red. Box axes; the open markers are
  hidden under the filled ones where there are no slow variables.
- **To make it a supplementary figure:** Tom's complex-plane style
  (`complex_plane_axes`: axes through the origin, 1:1, one scale, ticks
  outside the bulk; survey in FD-035 calls this figure easy to move);
  more than one seed, or a stated choice of seed; the continuation's
  identification stated with its overlap (0.97 to 0.98 for the E-to-E
  outlier with multiple timescales, 0.42 to 0.93 for bulk-edge modes),
  and the 10 % dendritic-fraction rule varied once; a caption and a
  `_table.md` sidecar; a registered stage and figure function, as for
  FD-036 and FD-037. The frequency-response exploration explains the
  figure (the full spectrum solves z = (lambda(M(z)) - 1)/tau_d, and the
  continuation pairs sit in the band between the adaptation filter and
  the dendritic low-pass, near 0.6 to 0.9 Hz): the caption can say so.

### FD-039 The dwell-time figure of the outlier exploration: more seeds, a much longer run, medians

- **Status:** wanted (Tom, 2026-11-20, on figure 9 of the November 20
  figure report, `figs/explorations/outliers/outliers_dwell.png`: "could
  become a good figure. It would need more seeds and then we could plot
  the median for each. And we would need to run it for much longer").
  Queued behind the ten-seed dose run (FD-037), which holds the pool.
- **What it is today:** `fig_outliers.m`, dwell section: survival curves
  of the durations of excursions of the rightmost eigenvalue beyond zero,
  frozen gains (dashed, every 10 ms) and full Jacobian (solid, every
  100 ms), two networks, three conditions, two seeds drawn as separate
  curves, a 20 s window. Its weaknesses: excursions that run into the end
  of the window are drawn as if they ended there (single-timescale frozen
  gains in the reference network: one excursion of the whole 20 s per
  seed, a vertical line at the right edge); few excursions per curve; the
  full-Jacobian pass ran out of its time budget in two runs.
- **Done means:** a window long enough that the excursions seen so far
  are resolved many times over (lead's proposal: 200 s after settling),
  about ten seeds, one curve per condition as the median across seeds
  with the spread; excursions cut off by the end of the window marked or
  handled as censored, not counted as complete; the full-Jacobian pass
  completed in every run (cost to be timed first: it is the expensive
  part, and the run may belong on the workstation); the rightmost NETWORK
  mode used throughout (in stable networks the full Jacobian's rightmost
  eigenvalue is a single-neuron slow variable at a fixed rate, which is
  irrelevant beyond zero but matters if the threshold is ever moved); no
  text on panels; a `_table.md` sidecar with medians and quartiles of the
  dwell times and the fraction of time beyond zero per condition.

### FD-040 to FD-046 The spectral figures of 2026-11-20 as stages of the full run

- **Status:** in progress (Tom, 2026-11-20: "make the changes (e.g. with
  more seeds) discussed so far, and integrate these figures into the full
  run. Use fable 5.2 medium agents and opus 5.5 medium agents"; and no full
  run on the MacBook). The plan, the decisions the lead made where Tom
  left it open, the data contract, the sizes by run level and the order
  are in `docs/Plan_spectral_supplement.md`.
- **FD-040** stage `outlier_spectra` (data for FD-036 to FD-039, FD-041,
  FD-042). `matlab-fable-2`, branch `fd040-outlier-spectra`.
- **FD-041** stage `frequency_response` and its four figures.
  `matlab-fable-3`, branch `fd041-frequency-response`.
- **FD-042** stage `eigenvalue_density` and its five figures.
  `matlab-opus-1`, branch `fd042-eigenvalue-density`.
- **FD-043** stage `outlier_structures` and its four figures.
  `matlab-opus-2`, branch `fd043-outlier-structures`.
- **FD-044** no adaptation in dark red in `manuscript_style` (manuscript
  FR-004). `matlab-opus-3`, branch `fd044-no-adaptation-red`.
- **FD-045** the four outlier figures on FD-040's output (closes FD-036 to
  FD-039 as far as the MacBook can). After FD-040 and FD-037's ten-seed
  run.
- **FD-046** wiring into the `mu7chain` bundles, the switching Figure 3 as
  the bundle default, one `essential` run end to end, the cost table for
  the full run. Last.
- **Done means, for all:** section 6 of the plan; the full run and the
  exact regression tiers are Tom's, on the workstation.
- **Lead's decision at launch (2026-11-20):** FD-043 moves to the second
  wave. Its runs go through the same run code FD-040 is porting
  (`outlier_run` and its helpers), so building both at once would port
  those functions twice. Wave 1 is FD-040 (`matlab-fable-2`, pool 2),
  FD-041 (`matlab-fable-3`), FD-042 (`matlab-opus-1`) and FD-044
  (`matlab-opus-3`), each in its own worktree
  (`../FractionalReservoir_wt_fd04N`); the worktree and branch for FD-043
  exist and wait. The ten-seed dose run (FD-037, `matlab-fable-1`, pool 3)
  continues in the main checkout.
- **FD-044 done on the MacBook (2026-11-20):** commit `350b285`, merged.
  `manuscript_style` gives `no_adaptation` (and its display key
  `Baseline`) the dark red `[0.75 0.10 0.15]`; the now-dead substitution
  in `fig_eig_heatmap`'s Ritz drawing is removed, and that figure redraws
  pixel-identical. No test pinned the old black; the six covering tests
  pass. Lead's review: the diff is the two files and does what was asked.
  **Left for Tom (reported, not changed):** red sits beside green on the
  same panel in `fig_sensitivity_medians`, `fig_eig_real_histogram`, the
  Ritz inset, `fig_main3_stability`, `fig_lyapunov_ranked_spectrum` and
  every multi-condition overlay of the four-condition set (green product
  MTS); the red column heading sits above E-neuron traces of nearly the
  same red in `fig_main2_dynamics`, `fig_main3_stability`,
  `fig_example_timeseries` and `fig_local_lyapunov`; figures that draw
  every condition's traces in black, and the schematic, clinical and
  imported panels, do not follow the map and need a decision or a change
  by hand. Before and after PNGs:
  `../FractionalReservoir_wt_fd044/figs/fd044_before_after/`.
- **Wave 1 merged (2026-11-21):** FD-040 (`62643f2`, `112320c`), FD-041
  (`051dc34`, `e1505a1`, `0ec1d90`), FD-042 (`f23d8b6`, `9b92d7c`), each
  new files only, tests passing at 60 to 80 neurons, nothing at 500
  neurons beyond FD-040's one reproduction simulation (frozen-gain
  spectra of E-to-E x 1.5, `sfa3_stdc2`, seed [7 8] against the
  exploration's file: 1.7e-14; lambda_1 identical). Not wired yet.
  **Lead's decisions:** FD-040's proposed sizes stand (`essential` 2
  seeds, 20 s windows; `fastmedium` and above 10 seeds, 200 s at 50 ms
  for reference and E-to-E x 1.5, full-Jacobian series every 0.1 s);
  estimated cost at `fastmedium` on 13 workers 2 to 2.5 h and 35 to 50 GB
  at the start (3.5 to 4 GB per worker on the long multiple-timescale
  runs), to be measured on the PC, knobs `cfg.outlier_spectra_*`.
  FD-040's contract differs from the plan's sketch (`R.cal` a scalar
  struct, the null outputs in `R.null`, the kinetic edge in `R.full` and
  `R.dense`); its header in `ospec_load_run.m` is the statement of it,
  and FD-046 aligns the two readers. FD-040 found that in a stable
  network the rightmost NETWORK mode is not among the eight rightmost
  eigenvalues (number 679 from the right at E-to-E x 1.5 with multiple
  timescales), so the full-Jacobian series gives it only as an upper
  bound there; excursions beyond zero are unaffected. FD-041 drew its
  complex-plane figure through `complex_plane_axes` and the leftover mode
  as a filled dot; Tom had liked the earlier look, so that is flagged to
  him. **Wave 2:** FD-043 (`matlab-opus-2`), FD-045 (`matlab-fable-2`),
  FD-046 first part: readers aligned, the three stages and the
  switching Figure 3 wired (`matlab-opus-1`); three MATLAB processes.
- **FD-045 merged (2026-11-21):** commit `7c25053`: `fig_outlier_plane`,
  `fig_outlier_dose`, `fig_outlier_slow_variables`, `fig_outlier_dwell`,
  one reader (`outlier_fig_data`) and `censored_survival`; test passes at
  60 neurons on the real stage. Not registered yet (FD-046). Worker's
  choices the lead accepts: dose spread as thin per-seed lines (band an
  option); dwell as a Kaplan-Meier estimate per seed with cut-off
  excursions censored, median across seeds, a triangle where a curve
  ends above zero, a dashed level line for a condition beyond zero for
  the whole window; outliers marked against each state's own radius
  while the drawn circle is the median one. To check on 500-neuron data:
  the fitted windows of the plane and slow-variables figures against the
  exploration's (options pin them), the break, marker and inset sizes at
  14 pt. Covers FD-036 to FD-039 as far as the MacBook can.
- **FD-043 merged (2026-11-21):** commits `f703c25` (a `noise<k>` token
  in `ospec_network`, the one additive change in FD-040's code, its test
  rerun), `c394a56` (stage), `f5a8688` (figures, test). The runs go
  through `run_outlier_spectra_stage` itself. Before any run the stage
  checks each weight draw's structural spectrum for the intended
  eigenvalue (15 % tolerance, at least 1.05 R on the right) and skips and
  records a draw that fails. Seeds: new weights, patterns and noise per
  seed, except the two local-outlier networks, whose weight seed is part
  of the definition, so their further seeds are noise realizations on the
  same weights. `essential` 45 runs, `fastmedium` 225 runs; estimated 35
  to 65 min on 13 workers at `fastmedium`, about 2 GB per worker.
  Detachment is against the theoretical radius. Lead accepts the worker's
  choices (other outliers drawn only slightly less faint than the bulk;
  the no-adaptation reined fraction in a panel of its own). To look at on
  500-neuron data: the rotation plane figure is 7 rows (about 26 in tall)
  and may want splitting; the test needs 80 neurons because at 60 most
  networks fail the structural check, as they should. Not registered yet.
- **FD-046, first part, merged (2026-11-21):** commits `7472175`,
  `842244a`, `850402a`. `paper_opt_in_stages` has `outlier_spectra`,
  `frequency_response`, `eigenvalue_density`; `with_spectral_supplement`
  adds them and thirteen figure entries to the `mu7chain` bundles by
  default (the regression bundle has none, asserted);
  `with_switch_spectra(..., 'as_default', true)` makes `fig_main3_grouped`
  the four-row switching composite (file
  `Fig_Main3_Grouped_noC_switch_ritz_inset_realhist.png`), the baseline
  composite kept as `fig_main3_grouped_baseline`; `cfg.local_lyapunov_K`
  100. Both readers now use only the `ospec_*` accessors, and the two
  fixtures are replaced by the real stage at tiny size (the old eigdens
  reader would have failed on the first real run: the null spectra are
  in `R.null`). Ten bundle and stage tests pass; a smoke through both
  entry points at 40 to 60 neurons made 16 of 16 entries in under two
  minutes. **Two incidents, both the worker's and both over:** a bare
  `parfor` in `jacobian_spectra_at_states.m` (line 52), reached by
  `test_local_lyapunov_spectra`, opened the default 8-worker pool
  because automatic pool creation is ON in this MacBook's MATLAB
  preferences (closed; the hazard remains until Tom turns the preference
  off or that `parfor` goes through `pool_ensure`); and one smoke attempt
  ran `local_lyapunov` at 500 neurons for 8.7 minutes because MATLAB had
  not re-read an edited file (output deleted).
- **Found at the merge (2026-11-21), and it matters for the full run:**
  this clone's `main` was 75 commits ahead of `origin/main` and, after a
  fetch, 15 BEHIND it: the PC's FD-031 work of 2026-11-17 and 18 (the
  Figure 3 paper layout as the default, K = 150 for the larger modes,
  `cfg.fs` 500 Hz and `cfg.ode_solver` reaching every stage, the IED
  bundle, the solver audit; head `2dd8f0a`). Ten files are changed on
  both sides (`mu7chain_config.m`, `run_all_paper_analyses.m`,
  `run_local_lyapunov.m`, `run_eig_heatmap.m`, `run_lyapunov_spectrum.m`,
  `fig_grouped_main.m`, `fig_main3_stability.m`, two bundle tests,
  `ISSUES.md`). Everything since FD-032 was built without those commits.
  Lead's decision: merge `origin/main` into `main` here, with the
  conflicts resolved by a worker and the new stages made to take the
  bundle's `fs` and solver, before Tom pulls on the PC.
- **FD-046 done on the MacBook (2026-11-21):** second part `5a56182`
  (`outlier_structures` registered; ten more figure entries, 23 in all)
  and `2c651de`, the merge of `origin/main` (`2dd8f0a`), fast-forwarded
  into `main` after the lead's review (the bundle config holds `cfg.fs`
  500, `cfg.ode_solver` sra1, K 100, the new timing and both helpers; no
  protected file touched). The worker's decisions, which the lead
  accepts and Tom can reverse: the baseline composite is written as
  `Fig_Main3_Grouped_baseline.png`; the old with-lambda layout is
  reachable by option only; `outlier_structures` has its own `fs` knob;
  an adaptive solver is refused by the two outlier plans; K = 100 in
  every mode. Sixteen tests pass at tiny size; the smoke wrote 26 of 26
  entries. What remains is Tom's: push, the full run and the regression
  tiers on the PC, and section 8 of the plan.

### FD-047 to FD-052 Plan 2: the figures of the new figure plan

The plan, its phases and status are in the manuscript repository,
`docs/Advancing_the_narrative/Plan2.md`; the specification of every figure
(main, supplement, appendix, panel by panel, and the style rules) is
`figures_main_supp_appen.md` beside it. One issue per work package, each in
its own worktree and branch (`../FractionalReservoir_wt_p2<x>`, `p2-<x>`).
Shared files (bundle configs, registry, `make_all_paper_figures`,
`manuscript_style`, the registry tests, this file) belong to package A; the
other packages hand their registry rows to it as text.

**Baseline on `main` (8afd32d), phase 0, 2026-11-21:** the rapid exact tier
passes bit for bit. The stages exact tier differs from its reference
(made 2026-11-13) by one structural leaf, the extra
`transient_gain/transient_gain_trials.mat::P.ode_solver` (a field added
2026-11-17), and no value, in the lead's session; that counts as clean, and
the reference is re-captured at integration. The quick suite: 103 of 105
pass; `test_outlier_spectra_stage` fails only when a pool is up (it asserts
`n_workers == 0`), `test_local_lyapunov_spectra` fails one layout check
(row D of the histogram against the heat map's plot box, off by 0.0235;
probably a tall figure clamped to the 1710 x 1073 screen). The quick suite
takes about 35 minutes; run it in pieces.

### FD-047 Plan 2, package A: the three groups, condition colors, 150 directions

- **Status:** done. First job merged `bb508c5`; the wiring is FD-053.
- **What:** every entry of the paper bundles (`mu7chain_config`,
  `mu7chain_AC_config`, `mu7chain_gainbias_config`, `ied_stim_config`) in
  a group, `main`, `supplement` or `appendix` (`paper_figure_groups`,
  `paper_figure_entry`; `in_paper` derived from it); `make_all_paper_figures`
  writes `figure_groups.md` and counts by group; the guard test
  `test_paper_figure_groups` (at most 8 main and 10 supplementary figures
  across the bundles that make the paper, every entry grouped, names
  unique); every condition in its `manuscript_style` color and titled in
  sentence case (`srnn_condition_titles`), in every registered figure that
  no other package owns; Figure 3 with 150 tracked directions in every run
  mode (Tom, 2026-11-21: "go with 150"). Then, last, the wiring of the
  other packages' registry rows.
- **Done means:** the guard and registry tests pass; the covering tests,
  the rapid and stages tiers as at the baseline (title text apart); the
  other packages' rows wired, and `figure_groups.md` of a tiny-size pass
  lists eight main figures.
- **Result:** the groups, the manifest and the guard as specified; the
  stages tier differed only by the 12 sentence-case title leaves and the
  known `P.ode_solver` leaf, re-captured in FD-053. Package E's merged rows
  did not match the row form (a logical where the group goes); FD-053
  fixed them.

### FD-048 Plan 2, package B: Figure 1 and S3

- **Status:** done (merged `9308f81`; registered in FD-053).
- **What:** the `concept_examples` stage (four example structures at 500
  neurons, their equal-gain spectra and unadapted activity), the
  representative 30 by 30 weight image, the new Figure 1 with the kept
  sigmoid and circle diagrams, and the connectivity gallery S3.
- **Done means:** stage and figures built and tested at tiny size, PNGs
  looked at, registry rows handed to package A.
- **Result:** `fig_main1_concept_networks` (entry `fig_main1_grouped`),
  `fig_supp3_connectivity_gallery` (`fig_supp3_grouped`), stage
  `concept_examples` in every mode of the `mu7chain` bundles. No
  strengthened E-I loop oscillates in this model without adaptation, so
  column 4 is an added rotating low-rank mode (slightly off Dale's law).
  **Tom, 2026-11-21: column 4 stays as built**; no code change.

### FD-049 Plan 2, package C: Figures 3 and 4

- **Status:** done (merged `60272ab`; registered in FD-053).
- **What:** Figure 3 without the Ritz overlay in the composite and with the
  three labels on row D; `fig_local_lyapunov` on the stage's window;
  Figure 4 panel C (dendritic share of the leading perturbation against
  lambda_1, with the uncoupled reference).
- **Done means:** as FD-048.
- **Result:** Figure 3 on a canvas that fits the screen (the baseline
  failure of `test_local_lyapunov_spectra` was the clamped window); stage
  `uncoupled_reference` (-0.110 1/s with multiple timescales, -0.60 with
  one); `fig_main4_connectivity` (entry `fig_main4_grouped`). **Tom,
  2026-11-21: panel C is drawn WITHOUT the dotted uncoupled-rate line.**
  FD-053 made the line an option, off by default (`reference_line`), in
  `fig_leading_direction` and `fig_main4_connectivity`; the stage stays in
  the bundles and its numbers (the uncoupled rate per condition, the share
  of all and of contracting runs within 25 percent of it) stay in the
  `_table.md` sidecar for the text. Neither figure errors without the
  stage's output.

### FD-050 Plan 2, package D: Figures 5 and 6, S6 to S8

- **Status:** done (merged `22a2d56`; registered in FD-053).
- **What:** Figure 5 from `fig_outlier_plane` and `fig_outlier_dose` (E and
  I marks on the insets); Figure 6 from the transient-gain and
  frequency-response panels; the supplementary composites S6, S7, S8; the
  layout defects of the spectral figures of 2026-11-21, tall figures cut at
  export among them.
- **Done means:** as FD-048.
- **Result:** `fig_main5_mechanism`, `fig_main6_amplification`,
  `fig_supp6_grouped` to `fig_supp8_grouped`, the `composite_*` helpers;
  figures taller than the screen print whole. Registered by
  `with_spectral_supplement` (Figure 6 only where `transient_gain` runs).

### FD-051 Plan 2, package E: Figure 8, S10

- **Status:** done (merged `2c084b7`; registered in FD-053).
- **What:** the `burst_mode` stage (the bursting network before and during
  sustained input, several seeds, the frozen-adaptation arm, the network
  mode with gains frozen and in the full Jacobian), its panels A to C as
  rates, the combined Figure 8 in the new order, S10, and the network mode
  in the modular network as an appendix figure.
- **Done means:** as FD-048.
- **Result:** stage `burst_mode`, `Fig_Main8_Stim`, `fig_supp10_grouped`,
  `fig_burst_mode`, stage and figure `ied_network_mode`. A crossing of the
  network mode is necessary for a burst, not sufficient. Since FD-053 the
  stimulation bundle runs both stages into its own run directory.

### FD-052 Plan 2, package F: Figure 7, S1, S2, S4, S5, S9

- **Status:** done (merged `7c5ca6b`; registered in FD-053).
- **What:** the merged memory figure; the supplementary composites of
  existing figures (single neuron and depression models; numerics;
  sensitivity; joint sample; memory with the new responsive-share maps).
- **Done means:** as FD-048.
- **Result:** `fig_main7_memory`, `fig_supp1_grouped`, `_supp2_`,
  `_supp4_`, `_supp5_`, `_supp9_`; the responsive share as a row of
  `fig_mc_gain_bias_maps`. Figure 7 and S9 are entries of
  `mu7chain_AC_config` and read both blocks from its run directory
  (`mc_run_dir` left empty).

### FD-053 Plan 2, integration: the registry in three groups, the new stages, tests, the stages reference, a smoke, the `fast` estimate

- **Status:** done on branch `p2-a2` (worktree `../FractionalReservoir_wt_p2a2`),
  for the lead to merge. Commits `ab47f75`, `953737a`, `c346f41`,
  `0698a26`, `776d165` and the record.
- **The groups**, from `fast` upward (asserted by name in
  `test_paper_figure_groups`): main 8 (`fig_main1_grouped` to
  `fig_main7_grouped` in `mu7chain_AC_config`, `Fig_Main8_Stim` in
  `ied_stim_config`), supplement 10 (`fig_supp1_grouped` to
  `fig_supp9_grouped` in AC, `fig_supp10_grouped` in the stimulation
  bundle), appendix the rest (72 in AC, 6 in the stimulation bundle).
  Where they are written: `grouped_figure_registry` (main 1 to 4, S1 to
  S5, the old composites), `with_spectral_supplement` (main 5 and 6, S6 to
  S8), `with_switch_spectra` (the paper's Figure 3 without the Ritz
  overlay; `fig_main3_grouped_ritz` with overlay and inset in the
  appendix), `mu7chain_AC_config` (main 7, S9), `ied_stim_config`.
  `fig_main_mc_grouped` and `Fig_Stim_Combined` are appendix. `essential`
  draws Figures 1 to 5, S1, S3 to S8 (what its stages make).
- **One path per figure:** wrappers `fig_main1/4/5/6/7/8_grouped.m`
  removed; the old composites of `fig_grouped_main` (groups 1, 5, 6, 7, 8)
  are appendix entries through `fig_grouped_main_appendix`, with tags of
  their own (`Fig_Main5_Transient_old` and so on); group 4 is reached only
  through `fig_main4_connectivity`; the no-op `accumulated_lambda_label`
  line and the unused nested `raster()` are gone. `with_ritz_overlay`'s
  composite is renamed `fig_main3_grouped_baseline_ritz`.
- **Stages:** `concept_examples` and `uncoupled_reference` in
  `paper_opt_in_stages` (after `lyapunov_spectrum_n80`) and in every mode
  of the `mu7chain` bundles. Stimulation is self-contained: `ied_stim_run`
  runs `run_ied_network_mode_stage` and `burst_mode`
  (`cfg.burst_mode_stage`: the mode's size, `bursting_pairs`, 500 Hz,
  SRA1) into its own run directory, skipping a stage whose index is
  complete; Figure 8, S10 and `fig_burst_mode` read it there.
  `burst_mode` is not an opt-in stage of the `mu7chain` bundles.
- **Found:** package E's rows passed `true`/`false` as the group, so
  `ied_stim_config` errored in every mode; S10 and `fig_burst_mode` have
  the standard signature, which `ied_stim_figures` cannot call (an adapter
  in `ied_stim_config` maps `data_dir`). `test_bundle_fs_plumbing` had no
  stub for the two new stages and ran both for real at 500 neurons (29 min
  instead of 9 s); stubbed. Open, not fixed: `call_figure` in
  `make_all_paper_figures` retries without `run_dir` on any error whose
  message mentions `run_dir`, which turns a missing stage output into a
  misleading `resolve_data_file:NoRunDir`; the stages tier digests 0
  figure files (old and new reference alike), so its figure-name check
  compares nothing.
- **Tests:** the bundle and guard tests follow the registry; the slow list
  gains `test_leading_direction`, `test_composite_spectral_figures`,
  `test_memory_supplement_composites`, `test_burst_mode_stage`,
  `test_concept_examples_stage`. Quick suite, in pieces with a pool of 4:
  107 of 107 pass. Rapid tier passes. Stages tier: before the re-capture
  exactly 1 extra leaf (`P.ode_solver`) and 12 title texts, no value;
  re-captured (`0698a26`), then passes.
- **Smoke (tiny):** AC bundle, every stage at `essential` sizes on the
  80-neuron preset with the stages' size knobs: 88 of 88 entries written
  (main 7 of 7, supplement 9 of 9, appendix 72 of 72), after
  `outlier_structures` and `mc_gain_sweep` were rerun on the 500-neuron
  presets with their own size knobs (the smoke's substitute presets broke
  them: `outlier_structures` on the 80-neuron preset failed
  `SRNNCellTypePairs`' indegree check, and a noisy memory preset is refused by block
  C's integrator guard) and two sheets redrawn that a stray tool call of
  mine interrupted. Stimulation bundle at `essential`: 8 of 8 figures,
  3.7 min.

### FD-054 Memory in a `fastmedium` run: the DC staircase stage took 87 GB on a 63 GB machine

- **Status:** open. Logged at Tom's request, 2026-11-22, while the run was
  going. Nothing was changed in the run.
- **Serves:** the paper's runs (every block that `mu7chain_AC_run` feeds). A
  run that pages is slower than its estimate and can fail for want of memory.
- **What happened.** `mu7chain_AC_run('fastmedium')`, started 2026-11-22 05:45
  from `main` at `b3dd9d8`, pool of 12, on the machine with 63.4 GB of RAM.
  Stage 8 of 18, `dc_lle` (`run_dc_lle_analysis`), brought the machine to
  0 MB available. Tom saw it in the task manager at about 11:35.
- **Measured** (Windows counters, not MATLAB's):
  - The pool's 12 workers started at 11:06:21. At 11:35 each held 7.24 to
    7.26 GB of private bytes, 87 GB together; all MATLAB processes 98.4 GB.
  - Free physical memory 1.8 GB, then 1.3 GB. Commit charge 135.7 GB of a
    limit of 141.4 GB (the page file then grew; limit 151.8 GB). At 11:37:53:
    available 0 MB, modified page list 41.5 GB, about 58,000 pages per second.
  - Each worker got 0.4 to 0.6 of a core (2.4 to 3.5 CPU seconds in 6 s), and
    its resident memory was under 1 GB against a peak of 3.6 to 4.5 GB: the
    workers were waiting on the page file.
  - The first round of 12 seeds ended between 11:38 and 11:41, 32 to 35 min
    after the pool started. Unpaged, a round takes 8 to 10 min (5 seeds in one
    round: 7.8 min in the `fast` run of 2026-11-21, 9.7 min on 2026-11-13).
    After it: 41.2 GB free, commit 49.3 GB; the second round is 3 seeds.
  - No error was raised and the run went on.
- **Why this stage.** The parfor is over seeds and each seed is one
  simulation of the whole staircase: 9 levels of 30 s at 400 Hz, 108,000
  steps, the three conditions one after another inside the seed.
  `store_full_state` is false, yet a worker holds 7.25 GB, which is about
  8,400 doubles per step, more than the state. **Which arrays those are has
  not been traced.** `fastmedium` has 15 seeds, so 12 simulations run at once;
  `fast` has 5, about 36 GB, which is why the `fast` run showed nothing.
- **Not the run's:** two MATLAB sessions of agents drawing figures (2.3 and
  2.6 GB, no pool) and an idle editor session (2.9 GB). The two agents were
  stopped, which gave back about 5 GB; the cause was the stage. The pool
  budget of 12 counts workers, not memory. No stage sizes its parfor from
  memory (two pass a worker limit to parfor for other reasons:
  `run_outlier_spectra_stage`, `run_mc_gain_sweep_set`). `pool_restart`
  (MatlabAgenticOrg) prints the client's available RAM and records an earlier
  episode, August 2026, in which a stage returned "Out of memory" on 88 of
  195 runs, cause not established.
- **Not known:** memory per worker of every other stage at this size. The
  lead's estimate for `outlier_spectra` (3.5 to 4 GB per worker from its 200 s
  windows, so 42 to 48 GB) is not a measurement. Whether the paper run of
  2026-11-15 paged is not known; nobody looked.
- **Being measured now:** a sampler writes one line a minute for the rest of
  this run (free memory, commit, MATLAB private bytes, the largest pool
  worker, the stage) to `data/p2_fastmedium_launch/memory_log.csv`. Its peak
  per stage is to be added here when the run ends.
- **Done means:**
  1. The arrays behind the 7.25 GB are named, and the staircase simulation
     keeps only what its result needs (the local exponent and the level
     means), or the stage caps its own parfor at what fits.
  2. A stage whose jobs are large caps its workers from an estimate of memory
     per job and the machine's RAM (`parfor (..., max_workers)`), so the cap
     is in the stage and holds on any machine. The estimate is checked against
     a measured peak in a test at small size.
  3. The run log records the peak memory of the client and of the largest
     worker for each stage, next to the stage's time.
  4. The mode tables that give times (`run_dc_lle_analysis`,
     `mu7chain_AC_config`, `mu7chain_AC_run`) give memory per worker as well.
  5. A `fastmedium` run on this machine with a pool of 12 stays above 5 GB of
     free physical memory in every stage.
- **Depends on:** the end of the present run (for the measured peaks), and
  Tom's agreement on items 1 and 2 before any stage is changed.

**Measured, 2026-11-24 (the run ended 2026-11-23 22:57).** A sampler ran once a minute from 2026-11-22
11:46 (the end of `dc_lle`) to 2026-11-23 22:30, when the system stopped it for low memory:
`data/p2_fastmedium_launch/memory_log.csv`, 2168 samples. Stages 1 to 7 ran before it started. Per stage, on
the 63.4 GB workstation with 12 pool workers (GB; "free" is the lowest sample):

| Stage | Samples | Largest worker | All MATLAB | Free, lowest | Commit, highest |
|---|---|---|---|---|---|
| `dc_lle` (its last 6 minutes only) | 6 | 7.26 | 33.7 | 22.7 | 61.6 |
| `paper_illustrations` | 3 | 0.65 | 14.9 | 34.2 | 42.4 |
| `lyapunov_spectrum_n80` | 5 | 1.30 | 15.5 | 32.8 | 43.6 |
| `concept_examples` | 1 | 0.64 | 13.6 | 36.3 | 39.9 |
| `uncoupled_reference` | 3 | 1.20 | 19.0 | 31.5 | 45.2 |
| `outlier_spectra` | 404 | 4.07 | 47.7 | 3.7 | 73.8 |
| `frequency_response` | 18 | 1.72 | 13.4 | 35.0 | 40.1 |
| `eigenvalue_density` | 2 | 2.20 | 13.8 | 35.2 | 40.3 |
| `outlier_structures` | 152 | 2.26 | 34.5 | 13.9 | 71.7 |
| `mc_gain_sweep` | 1532 | 1.47 | 32.4 | 10.8 | 69.2 |
| `noise_switch` | 42 | 1.47 | 16.0 | 24.8 | 49.0 |

So after `dc_lle` (87 GB, above) the stage that comes nearest the limit is `outlier_spectra` (4 GB a worker
while its long runs simulate; free memory down to 3.7 GB), and the 24-hour `mc_gain_sweep` is modest.

**The stimulation bundle is a third case, and it is not in the log.** `ied_stim_run('production')` started at
22:30 on the same pool; its 12 workers took 4.2 to 4.3 GB each at once (55 GB of MATLAB). Free memory fell to
zero about every two minutes, with 10,000 to 38,000 pages a second, and came back to about 25 GB when a batch
of blocks was written (samples taken by hand, 22:31 to 22:33). It finished in 27 minutes. Claude Code stopped
the session's background commands for low memory at that point, the sampler among them. Eight workers would
need about 34 GB.

Since then: `outlier_spectra` gives its 200 s window to the reference network only (FD-057), which halves the
number of its 4 GB runs. Still open: a worker count per stage from a memory estimate (`dc_lle`,
`outlier_spectra`, the stimulation bundle), or a check of free memory before a stage opens its batch.

### FD-055 CPU priority of a large pool: twelve workers at normal priority starve everything else on the machine

- **Status:** open. Logged at Tom's request, 2026-11-22, while the `fastmedium`
  run was going. The run was not changed; the priority of its worker processes
  was, by hand (below).
- **Serves:** every long run on a shared machine, and whatever else has to be
  done on that machine while it goes (this time: MATLAB workers of agents
  redrawing figures, Plan 3).
- **What happened.** The machine has 14 logical processors. The run's pool
  holds 12 workers, all at normal priority and all busy, so the total load sat
  at 100%. Three to five other MATLAB sessions (one each, no pool) were drawing
  figures at the same time and had two processors between them and the
  system. Their calls were slow, a PowerShell query of the load took over two
  minutes, and Tom saw the figure work lagging.
- **What was done, by hand, at 22:39.** The 12 pool worker processes (the
  children of the client, `MATLAB.exe -parallelserver`) were set to
  below-normal priority from PowerShell, without stopping anything:
  `(Get-Process -Id <pid>).PriorityClass = 'BelowNormal'` for each. The
  client stayed at normal priority, so the run's own bookkeeping is not
  starved. Tom, a little later: "seems much more responsive."
- **What it means.** Below normal does not cap the pool: the workers take
  every processor nobody else wants and give one up when another process asks.
  Nothing is paused.
- **Not measured:** how much the run slows while other work is going. To be
  read from the rate of the memory-grid stage before and after 22:39 when the
  run ends.
- **Known limits of the hand fix:** a pool that a stage starts again comes up
  at normal priority; nothing records that the priority was changed; it is
  Windows only.
- **Proposed by Tom:** set the CPU priority to below normal for any session
  that uses a parallel pool of more than 8 workers.
- **Done means:**
  1. The pool module (`pool_set` / `pool_ensure` / `pool_restart`,
     MatlabAgenticOrg) sets its workers to below-normal priority when the pool
     has more than a threshold of workers (8 unless told otherwise), each time
     a pool is created or restarted, and says so in what it prints. The
     threshold and the choice are settings, with an off switch.
  2. It is done from inside MATLAB on the workers themselves (for example
     `parfevalOnAll` with
     `System.Diagnostics.Process.GetCurrentProcess().PriorityClass`), so it
     needs no outside script and survives a pool restart; on a system where
     that is not available it does nothing and says so.
  3. The client's priority is left alone.
  4. A test at small size: a pool above the threshold reports below normal on
     every worker, one at or below it reports normal.
  5. The slowdown is measured once on a real stage and written here.
- **Depends on:** Tom's agreement on the threshold and on where the code
  lives (the pool module is in another repository). Related: FD-054 (memory in
  the same run); the two together say what a large pool costs the rest of the
  machine.

### FD-056 Plan 3: the figure revisions after Tom's review of 2026-11-22

- **Status:** in progress. Integration branch `p3` (worktree
  `../FractionalReservoir_wt_p3`), one branch per package, merged by the lead;
  `p3` goes to `main` only after the `fastmedium` run ends. The plan, the
  packages and the lead's decisions are in the manuscript repository's
  `docs/Advancing_the_narrative/Plan3.md`; Tom's notes, figure by figure, in
  `Plan2_figure_feedback.md` there. Neither is copied here.
- **Serves:** the 18 main and supplementary figures of the manuscript, drawn
  from the `fast` run of 2026-11-21/22 for Tom to look at, then from the
  larger run.
- **The canvas:** every main and supplementary figure is 9 in wide
  (`manuscript_style`: `canvas_w` 9, `canvas_max_h` 11.8, `canvas_tol` 0.35),
  type unchanged in points by role. One test, `test_canvas_standard`, over
  the 18 (it replaces `test_canvas_standard_a` and `_b`); the gray column
  dividers of Figures 2 and 3 are placed from the drawn tick labels
  (`column_dividers`).
- **What changed, figure by figure** (registry name in brackets):
  - Figure 1 (`fig_main1_grouped`): eigenvalues gray and black either side
    of the boundary, far outliers larger and green; letters by row; the
    activity row as rates r_i on one 0 to 1 axis; the SFA and STD arrows
    back; row D closer.
  - Figure 2 (`fig_main2_grouped`): ticks 0 and 1 on unit axes, tick labels
    on the left column, row G on plus or minus 1 with adaptation, input axis
    0 to 0.35; 20 s with the pulse in the middle third, 8 neurons per type,
    key and letters moved.
  - Figure 3 (`fig_main3_grouped`): row D simplified (-11 to +3, no disk
    curve, no labels, "Eigenvalues per snapshot"); inputs colored by E or I;
    row B on one axis, 0 to 75 bits/s.
  - Figure 4 (`fig_main4_grouped`): three rows: the sweeps without off-scale
    markers, lambda_1 by E:I weight ratio, lambda_1 against rate from the
    joint sample only with a black median line and its key; the former
    panel C left for the leading-direction figure.
  - Figure 5 (`fig_main5_grouped`): laid out for 9 in; larger response-curve
    insets hanging down and left; 40 percent less space under them; no
    dashed circles.
  - Figure 6 (`fig_main6_grouped`): laid out for 9 in.
  - Figure 7 (`fig_main7_grouped`): a top row of four (reconstruction against
    delay, its cumulative sum, the memory horizon, capacity against input
    noise), then the two maps with self-coupling 0 marked; the former panel A
    left for the leading-direction figure.
  - Figure 8 (`Fig_Main8_Stim`): in progress in package `fig8` (patients
    first, the new patient panel, 5 s and circles on the model signals,
    scale bars, the no-stimulation continuation).
  - S1 (`fig_supp1_grouped`): two panels (shared y axes from 0; the two step
    responses stacked); its single neuron on the 20 s illustration run.
  - S2 (`fig_supp2_grouped`): legend wording, the slope-2 line as a band
    behind the data, panel B zoomed with four traces and QR on top, panel C
    at 15 time points on 1e-12 to 1e-8 with no threshold.
  - S3 (`fig_supp3_grouped`): the eigenvalue convention of Figure 1; each
    structure as the balanced matrix plus what was added.
  - S4 (`fig_supp4_grouped`): no off-scale markers.
  - S5 (`fig_supp5_grouped`): histograms stacked by E:I weight ratio; the
    lambda_1 histogram is now Figure 4B.
  - S6 (`fig_supp6_grouped`): panel C as box plots with the reference
    diamonds beside; S8's gain and phase panels as D and E.
  - S7 (`fig_supp7_grouped`): laid out for 9 in.
  - The leading direction (`fig_supp_leading_grouped`, new, supplement, not
    yet numbered): lambda_1 and the leading-direction shares against the
    longest SFA time constant, the dendritic share against lambda_1 per
    condition (Figure 7's former A, S9's former B, Figure 4's former C).
  - S9 (`fig_supp9_grouped`): memory only (reconstructions, the responsive
    share with self-coupling -4, 0 and 6 marked, capacity against lambda_1).
  - S10 (`fig_supp10_grouped`): in progress in package `fig8`.
  - S8 (`fig_supp8_grouped`) is no longer supplementary: one neuron, one gain
    and one phase panel, registered in the appendix; its panels are S6 D and
    E.
- **The registry:** from `fast` upward again 8 main and 10 supplementary
  figures (`test_paper_figure_groups`, by name and order): main
  `fig_main1_grouped` to `fig_main7_grouped`, `Fig_Main8_Stim`; supplement
  `fig_supp1_grouped` to `fig_supp5_grouped`, `fig_supp_leading_grouped`,
  `fig_supp6_grouped`, `fig_supp7_grouped`, `fig_supp9_grouped` (AC bundle),
  `fig_supp10_grouped` (stimulation bundle). Function names keep their
  numbers; the order of first citation in the text sets the final numbers.
  `essential` draws main 1 to 5 and 8, S1, S3 to S7 and S10 (no tau sweep,
  so neither S9 nor the leading-direction figure).
- **Saved data that changed** (each stage's test and the stages exact tier
  change with it):
  - `numerics`: the Jacobian check at 15 time points (S2 C).
  - `concept_examples`: the added part of each structure and the rates
    (Figure 1, S3).
  - the illustrations (`paper_illustrations`): 20 s with the step over the
    middle third, in every mode (`mu7chain_config`:
    `illustration_display_window`, `illustration_step_window`); this also
    makes S1 panel A's single-neuron run 20 s.
  - `burst_mode`: the no-stimulation continuation of each network (Figure 8
    G), in progress in package `fig8`.
- **Leftovers, recorded and not cleaned up:** `fig_grouped_main` group 4 has
  no caller any more (kept for its tests); `draw_offscale_markers.m` was
  deleted; `fig_ostruct_plane.m` (appendix) still types `fig_w = 12`.
- **Left for after the long run** (Plan 3, phase 7): the joint sample at 256
  networks (needs the pool); the stage tests and both exact tiers, once, on
  `p3` merged into `main`; the stages reference re-captured; the patient
  panel's branch in the clinical repository (`p3-patient-panel`) merged and
  its panels made again in the main checkout.
- **Done means:** the 18 figures accepted by Tom (phases 4 to 6 of the plan),
  redrawn from the `fastmedium` data, `p3` merged into `main` with the tests
  above passing.

### FD-057 outlier_spectra: the long window for the reference network only; the dwell-time figure on the reference

- **Status:** done on branch `p3-owin` (commits named in the closing report);
  the wall time is to be confirmed by the next run at `fastmedium` or above.
- **Serves:** the supplementary dwell-time figure (`fig_outlier_dwell`, drawn by
  `scripts/paper/with_spectral_supplement.m` only) and the cost of the stage
  `outlier_spectra` in every run mode above `fast`.
- **Asked.** Tom, 2026-11-23, why the stage took 388 min on 12 workers in the
  `fastmedium` run, and what its 200 s window (reference and E-to-E x 1.5,
  added 2026-11-20 for the dwell-time figure, FD-039) buys. Then, on the page
  with the study's figures: "I don't think we need the E to E x 1.5 panel in
  this plot. We can remove that. The current 200 s excursion time figure for
  the reference network answers the question sufficiently for me."
- **Measured** (`scripts/explorations/outlier_window/`, on a copy of the
  `fastmedium` stage; README there):
  - The 60 long runs took 89 percent of the stage's worker time (3593 of 4030
    worker-min); the 20 multiple-timescale long runs about 2800, nearly all in
    the full-Jacobian pass (3 to 4 s a state at 4000 state variables, against
    0.13 to 0.15 s for the frozen-gain spectrum).
  - Truncating the 200 s series to 20, 50 and 100 s: the full-Jacobian dwell
    quartiles are identical at every length (reference: median 0.8 s with
    one adaptation timescale, 0.3 s with several; beyond zero throughout
    without adaptation; E-to-E x 1.5: no excursion with adaptation).
  - Only two frozen-gain medians need the length: the reference without
    adaptation (not reached at 20 and 50 s, about 130 s at 200 s with half the
    excursions cut off) and the reference with multiple timescales (12.7 s at
    20 s, 2.3 s from 100 s on).
  - The window-wide quantities of `fig_outlier_dose` and `fig_outlier_plane`
    change between the first 20 s and 200 s by far less than the spread
    across seeds.
- **Changed.**
  - `fig_outlier_dwell`: `cfg.networks` defaults to `{'reference'}`, one
    panel on the canvas width; both networks when named.
  - `outlier_spectra_stage_plan`: knob `outlier_spectra_long_networks`,
    default `{'reference'}`, the full networks that get `full_window_s` and
    `full_dt_sample`. E-to-E x 1.5 stays a full network (S6, S7 and
    `fig_outlier_slow_variables` read its dense spectra) over 20 s at 10 ms,
    its full pass every 0.1 s. Keeping it short is the lead's inference, not
    Tom's words; `{'reference', 'EEx1p5'}` gives it 200 s again.
  - `outlier_fig_data` returns `window_txt`, so the dwell, dose and plane
    tables name each network's window instead of the first run's.
  - Plans: `essential` and `fast` identical run by run; in `fastmedium`,
    `medium`, `medium2`, `production` the 30 E-to-E x 1.5 runs go from 200 s
    at 0.05 s to 20 s at 0.01 s, nothing else (`ow_plan_compare`).
  - The dwell-time figure became **S7 panel C** on Tom's word (2026-11-23: "I
    want the dwell-time figure promoted to supplement as part of S7"):
    `fig_supp7_grouped` draws the reference network's panel with a key of the
    two line styles; A and B were made shorter to keep S7 within 11.8 in
    (11.70 in on the `fast` run). The stand-alone `fig_outlier_dwell` stays.
- **To confirm on the next run:** the stage's wall time, estimated at about
  254 min on 12 workers (extrapolated from the measured per-pass times,
  `ow_cost_fd057`), bounded by the longest reference run with multiple
  timescales (245 min in `fastmedium`); and that the figures draw from data in
  which the two full networks have different windows.

### FD-058 S5 panel B on the switching-input run, as its caption says

- **Status:** open. Raised 2026-11-30 from the Rust port
  (`FractionalReservoirRust`, `docs/ISSUES.md` FR-019); nothing is changed
  in this repo yet.
- **Serves:** Supplementary Figure S5 (`fig_supp5_grouped`, the joint
  sample), panel B, and the sentence of the Results that cites it
  (`{supFig:joint_sample}B`, in the paragraph on the switching-input run of
  Figure 3).
- **Found.** The caption of S5 in `Manuscript6.md` says panel B compares
  "instantaneous local growth rates (pale histograms) against finite-window
  accumulated growth rates (dark histograms) along the switching-input
  run". The figure does not show that run. `fig_supp5_grouped` draws
  `fig_local_vs_finite_lle` (line 54), which reads the 1-D sensitivity
  sweeps at the level nearest the preset: 49 networks per condition at
  `fastmedium`, 10 s each, no input; pale is the leading local rate pooled
  over time and networks, dark is one `lambda_1` per network. The function's
  header and the figure's own table say so ("the networks near the
  preset").
- **Decided.** Tom, 2026-11-30, first "Keep the figure", then: "actually,
  i've change my mind. we should go with the caption actually. I need to
  fix that in the matlab code too then." So the caption stands and the
  panel changes: panel B is to show the switching-input run of the stage
  `local_lyapunov` (the run of Figure 3).
- **To do.** In `fig_supp5_grouped`, draw panel B from the `local_lyapunov`
  stage file instead of from the sweeps: per condition, the pale histogram
  of the leading direction's local rate over the run, and the dark
  histogram of its finite-window accumulated rate over the same run; update
  the figure's table and its provenance text ("the networks near the
  preset" goes).
- **To be settled with Tom before it is built** (these are the lead's
  questions, not decisions):
  - ~~The length of the finite window.~~ **Settled: 5 s.** Tom,
    2026-11-30: "you need like 5 seconds to accumulate a good lyapunov
    spectrum." (It is also the time between input switches.) Still open
    within that: whether the 5 s windows slide along the run, as
    `lya_summary`'s finite-time windows do (many overlapping values), or
    are the eight disjoint windows of the 40 s run (eight values per
    condition, a thin histogram).
  - Whether the local rate is the leading direction's alone (as now) or
    the positive-sum expansion of Figure 3 B.
  - What becomes of `fig_local_vs_finite_lle`: its header argues that the
    claim needs many networks, not one trace. It can stay as a stand-alone
    figure with its table, or go.
- **Done when:** S5 panel B is drawn from the switching-input run on a
  `fastmedium` run, its table gives the numbers drawn, and the caption and
  the panel agree. The Rust port then follows (its `sweeps/near_preset.h5`
  reproduces the present panel's 18 table numbers to every printed digit;
  FR-019 there).

### FD-059 Plan 4, Track A: the figure revisions after Brian's review

- **Status:** done (2026-12-03): the final run and its figures are made (worklog, 2026-12-03). Earlier: code done and merged into `main` (2026-12-01); the final full
  run (pass 3) is left, Tom's to start. Integration branch `p4`
  (`../FractionalReservoir_wt_p4`); one branch per package, `p4-<name>`.
- **Serves:** the seven main figures and four supplementary figures of
  `Manuscript7.md`. The specification is `Plan4.md`, section 2, in the
  manuscript repository (`docs/edits_from_Brian_11_29_26/`).
- **Decided by Tom, 2026-12-01.** S8 panel A follows the structural mode,
  as panel B does. The old Figure 1 panels A to C go into the connectivity
  gallery, not a figure of their own. The old Figure 4 panels C and D are
  appended to S5 (`fig_supp6_grouped`). The merged Figure 5 is drawn twice,
  with random input switches and with labeled directional ones, and Tom
  picks. Three passes: (1) new figure code drawn from the existing
  `data/mu7chain_AC_fastmedium`; (2) only the stages that changed are
  rerun, into an overlay run directory, the existing run untouched; (3) one
  final full run, every figure reachable from `reproduce_paper_run`
  (Tom's to start).
- **Packages (wave 1).** `p4-fig1` new Figure 1, the roadmap
  (`fig_main_roadmap`); `p4-mech` the mechanism figure with a Linear column
  and no `d_rms` diamonds, and S8; `p4-fig5` the merged Figure 5
  (`fig_main_transients`), a new stage `switch_boundary` for the boundary
  drawn on its heat map, and an `input_directions` option of
  `run_local_lyapunov`; `p4-fig2` median traces, step amplitude and noise
  of Figure 2; `p4-labels` "(normalized)", `w_self`, `(s^{-1})`; `p4-s5`
  S5 panel C as boxes and the loop-gain row; `p4-gallery` the traces in
  the gallery; `p4-fig8` iEEG titles (in `cscs_stim_stability`).
  Wave 2: registry, groups (7 main), canvas test, `reproduce_paper_run`.
- **Done means:** the figures of `Plan4.md` section 2 drawn from one run
  directory by `make_all_paper_figures`, 7 main and 10 supplementary; the
  quick suite and the canvas test pass on `p4`; `p4` merged into `main`.
- **Known.** The saved structural outlier of E-to-E x 1.5 (seed [7 8]) is
  +252 s^-1; `Plan4.md` says +212. `outlier_spectra`'s plan changed after
  the existing run (FD-057), so the mechanism figure's numbers will move
  in the final run.
