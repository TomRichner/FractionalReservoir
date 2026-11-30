# CLAUDE.md

This file provides guidance to Claude Code (claude.ai/code) when working with code in this repository.

## Scope

Finish what was asked, and raise anything else rather than absorbing it into the
task. A defect you notice in the middle of another job is worth reporting in a
sentence or two; it is not a reason to go fix it, least of all in shared code
(`src/plotting/`, the model classes, `ParamSpaceAnalysis2`) or folded into a
commit about something else.

Commit messages are the record of what was done. Write them so a later session
can reconstruct the reasoning without a separate narrative file, and note what
turned out to be **wrong** as well as what worked — the wrong turns are the part
that is otherwise lost, and they are what stops the next session re-deriving a
dead end.

## Current work (as of 2026-11-12)

**Since 2026-11-22 the work in hand is Plan 3, the figure revisions after
Tom's review** of all 18 main and supplementary figures. Read, in the
manuscript repository under
`../StochasticPlasticDynamicalSystemPaper/docs/Advancing_the_narrative/`:
`Plan3.md` (the plan: workers, branches, waves, the checks at the end),
`Plan2_figure_feedback.md` (Tom's notes figure by figure, with the rules
for every figure at its foot: this is the specification) and
`Plan3_worker_brief.md` (the rules for a worker). In short: the integration
branch is `p3` in `../FractionalReservoir_wt_p3`, one worktree and branch
per package (`../FractionalReservoir_wt_p3_<name>`, `p3-<name>`); every
main and supplementary figure on one 9 in canvas with the type sizes of
`manuscript_style`; no pool while the long run goes; nothing merged into
`main` and nothing written in the main checkout until that run ends.

**2026-11-24: Plan 3 is merged.** `main` holds `p3` and the fixes that followed; the slow tests passed on it (canvas test on all 18, the quick suite, both exact tiers). The `fastmedium` run (main bundle) and the `production` stimulation bundle finished on 2026-11-23; four stages whose saved fields changed were rerun in their folders (`numerics_verification`, `concept_examples`, the illustration stages, `burst_mode`; the old outputs are in `data/p3_phase7/before_rerun/`), and the 18 figures drawn from them are in `figs/p3_fastmedium/` and in the manuscript repository's `figures_latest/`. The worktrees named below are history.

**2026-11-23, the third round.** Phases 1 to 6 of Plan 3 are done. Tom then
answered the open questions and decisions; the record is `Plan3_round3.md`
beside `Plan3.md` (his answers as rules G1 to G6 for every figure and items
by figure, the packages `p3-r3a` to `p3-r3d`, `p3-s2fix`, their status, and
what is left for the consistency pass). Read it after `Plan3.md`. The rules
it added, all in `manuscript_style`: axis labels in sentence case; `E_color`
pure red and `I_color` blue (the first anchors of `excitatory_colormap` and
`inhibitory_colormap`); the leading exponent is "Growth rate, lambda_1"
(`label_growth`) where it fits and "lambda_1" (`label_lle`) where it does
not; the two reference networks are "Reference" and "E-to-E x 1.5"; ticks
case by case, fewer where they can be. The figures of this round are in
`../FractionalReservoir_wt_p3/figs/p3_r3/` (not in git; Figure 8 holds
patient recordings and never leaves the machine). Two investigations are on
side branches, scripts and README only: `p3-s2b`
(`scripts/explorations/s2b_estimators/`: in the multiple-timescale network
the leading exponents are nearly equal, so a local growth rate depends on
the vector it started from; the accumulated lambda_1 does not) and `p3-owin`
(`scripts/explorations/outlier_window/`: what the 200 s window of
`outlier_spectra` buys and costs). Still to do: the last answers, one final
redraw of all 18 from the merged branch with the tests run once, then
Phase 7 of `Plan3.md` when the long run ends.

Plan 3 revises what Plan 2 built. **From 2026-11-21 that was Plan 2, the
figures of the new figure plan** (Tom, 2026-11-21). The plan and its status are in the manuscript
repository:
`../StochasticPlasticDynamicalSystemPaper/docs/Advancing_the_narrative/Plan2.md`.
The specification of every figure (main, supplement, appendix; panel by
panel; the style rules) is `figures_main_supp_appen.md` beside it. Read both
before touching a figure, a figure registry or a bundle config. Plan 2's
rules in short: each work package in its own worktree and branch
(`../FractionalReservoir_wt_p2<x>`, `p2-<x>`); new files where possible; only
the package that owns a shared file edits it, the others hand their registry
rows and config lines to package A as text; no simulation inside a figure
function; the gates of "Regression tests" below; nothing pushed.

We are bringing the manuscript to a final draft from Brian Lundstrom's
feedback.

**Quality comes first, and the plan is the guide** (Tom, 2026-11-11). A
reasonable draft already exists, so nothing here is to be cut down,
reordered, deferred or left partial in order to finish sooner. Lay an
excellent foundation first and go fast on top of it. No date governs
this work, and none is to be written into these documents. Where compute
is costly, save on compute, not on scope: use the regression tiers and
`fast` pre-production runs; `medium` and larger runs are Tom's to start.

**Runs and tests are minimal and fast; code is never cut short** (Tom,
2026-11-13): "I want all tests going forward to be minimal, fast tests. I
just don't want deadlines leading to truncated code or shortcuts in
written code. I am in favor of only doing fast, efficient tests, and
leaving all long tests over 40 min to a future date." So size every run
an agent makes, and every `essential` / `fast` entry of a size table, to
the smallest that shows the result, each under about 40 minutes and
preferably 10 or less ("if tests can be 10 min or less, even better"); more
seeds and finer grids go into the `medium` / `production` sizes for
later. What is written in code is complete whatever the run size. And
the same morning: "i want the effort going into writing high quality,
generalized, readible, maintainable, best practice code, not have the
effort go into long runs." Where the work could go either way, it goes
into the code.

**US English from now on** (Tom, 2026-11-13): color, behavior, center,
normalize, gray, in new docs, reports, comments, figure labels and
commit messages. Existing text is not respelled unless asked, and
identifiers that already use British spelling keep it (renaming one is
an interface change).

Two documents to read first:

- **`../StochasticPlasticDynamicalSystemPaper/docs/final_draft_to_do.md`** is
  the to-do list and the record of what was asked and decided: the 1TS versus
  MTS normalization, the stimulation causality experiments, the gain sweep of
  LLE and memory capacity, the closing figure, and the reframing of the text.
  It lives in the manuscript repo (see "Workspace" below).
- **`docs/notes/Codebase_map_2026-11-10.md`** maps the manuscript's figures
  back to the script, analysis stages and classes that produce them. It is a
  snapshot of what the current manuscript exercises, not a maintained
  reference.

Reorganising and archiving this repo (`scripts/paper/`, `data/`, `figs/`) is
deferred until the final-draft work is finished (TR, 2026-11-10). Until then, new
experiments follow the existing conventions and nothing is moved or deleted.
**One exception (Tom, 2026-11-11): `scripts/paper/archive/`** holds the 18
`*_config.m` / `*_run.m` pairs that neither produced the manuscript's figures
nor are needed for block A. They were moved, not changed, and `setup_paths`
adds the folder to the path, so every one still resolves and runs by name
(`test_mu7revised_bundle` and `run_overnight_queue`'s default queue call some
of them). What stays in `scripts/paper/` is the manuscript bundle
(`mu7revisedMedium_config` / `_run`, the two entry points,
`grouped_figure_registry`), the regression bundle (`regression_fast_config` /
`_run`), the four STD-matching bundles (`stdScaled_fast`, `stdUsage_fast`,
`stdUsage_med`, `stdSingleMatched_fast`), and `paper_config` with
`reproduce_paper_run`. A new bundle still goes in `scripts/paper/` itself.
**`reproduce_paper_run` runs the manuscript's bundle** (`mu7revisedMedium_config`)
since the same day; `paper_config`, the default of a bare call to either entry
point, still names the older mu8p25 network and is not what the paper was
built from.

### How the work is tracked

The work is too large for one session, so it is tracked in three documents.
**Start every session by reading them in this order:**

1. `../StochasticPlasticDynamicalSystemPaper/docs/final_draft_to_do.md`:
   **what and why**. Feedback, decisions, manuscript-level tasks.
2. **`docs/ISSUES.md`**: **what exactly, in this repo**. One entry per
   checkable piece of code work (`FD-001`, ...), with what "done" means and
   what it depends on. Issues come out of planning with Tom; an agent does
   not open one on its own initiative.
3. **`docs/WORKLOG.md`**: **what happened**. One short entry per session,
   newest first: commits, what was verified and how, what was not, what is
   next. Read the top entry before starting; add one before stopping.

Each file's header states its own rules. Two that are easy to get wrong:
decisions are recorded in the to-do list, not in an issue; and the worklog
points at commits, it does not replace them. **Commit messages are still the
record of reasoning** (see "Scope" above).

**The plan's timeline is in `docs/gantt/`** (Tom, 2026-11-12):
`Plan_Timeline.md` and a static page with an estimated Gantt chart of the
high-level steps, at 15-minute resolution, every step of block A and
blocks B, C and D roughly. Each task has a code, `<stage>_<step>_<kind>`
with P for Plan, B for Build, T for Test (`A_0c_T`, `B_3_B`, `C_0_P`) and
U for waiting on the user, or the user having a conversation before
anything proceeds.
**It is for visibility only.** Tom: "I don't want any calendar target
dates. I just want estimates to aid in planning. I am not shooting for a
specific done datetime. ... Agents which are building or testing are not
beholden to the gantt chart. It is just to help the user estimate how
the plan is shaping up." So:

- It sets no target, deadline or done date, and none is written into it.
  The future is shown as estimated working time, not as calendar dates.
- **No agent shortens, skips, reorders or hurries a step to match it.** A
  step takes as long as doing it properly takes. One that runs past its
  estimate is not a problem to fix; the estimate is corrected at the next
  update. "Quality comes first" above is unchanged by the chart.
- **It is updated after each merge into main:** the lead briefs an Opus
  worker (no MATLAB, `pool: 0`) to mark what finished, correct the
  estimates and regenerate the page, following the procedure in
  `Plan_Timeline.md`. Blocks B, C and D are redrawn as they are planned.

Working arrangement (TR, 2026-11-10, revised the same day): **a lead agent
orchestrates and worker agents build.** The lead writes the briefs, reviews
every diff, sees that the regression gates are run and handles the merges,
so it keeps the architecture in view; it was first planned that one agent
would do all the building, and that was dropped.

**The lead runs nothing in MATLAB that takes more than roughly 30 seconds
(Tom, 2026-11-12).** "Your main job is orchestration, merging, planning
and decisions"; "I don't want you launching matlab yourself or being
blocked. You should be orchestrating agents and planning with me." Until
then the lead ran the gates and several runs in the desktop MATLAB, which
tied up both the lead and Tom's session. So:

- **Runs, gates and anything that waits go to a worker**, in its own
  MATLAB session: the quick suite, the stages and full tiers, tolerance
  suites, bundle runs, example scripts that simulate for minutes. The
  brief says what to run, what a pass looks like and what to report; the
  worker launches, watches, and relaunches if that is needed.
- **A worker also watches a job already running** (through its log,
  marker files and process CPU time), so the lead never sits on one.
- The lead's own MATLAB calls are short look-ups: reading a value off a
  model or a saved file, a config's fields, `which`, a single fast test.
  If a call might run past half a minute, it is a worker's.
- The desktop MATLAB (the `matlab` MCP server) is Tom's interactive
  session. A worker cannot reach it; figures Tom should see there are
  opened by the lead with a short call, or Tom is given the script. Up to two Fable 5.2 workers at medium
effort take the difficult work (re-implementing classes, numerical methods,
equations in code); up to three Opus 5.5 workers at medium effort take the
straightforward work (configs, scripts, plots). The workers are the eleven
agents in `.claude/agents/` (`matlab-fable-1..3`, `matlab-opus-1..8`), each
with a private MATLAB session. Since 2026-11-19 they and the pool module
come from the shared repository `MatlabAgenticOrg` (github TomRichner, one
clone per machine; `~/.matlab_agentic_org` holds its path on this machine);
**read its `README.md` before delegating MATLAB work**: one instance of
each agent at a time, and every brief states `pool: N`, within the
machine's budget of pool workers summed over all MATLAB sessions on the
machine, other repositories' included (12 on the workstation; `pool_status`
prints the budget and what is available). Commit at logical intervals.

**The lead carries Plan A through to completion without stopping to ask
Tom (Tom, 2026-11-11).** A question left waiting while Tom is away or
asleep stops all progress for hours, and he does not want that. So:

- **Work through `docs/Plan_A_chained_vessicles.md` in order until it is
  complete**, orchestrating the workers as it describes. When one step is
  merged and its gates pass, brief the next. Do not end a turn to wait for
  an answer; waiting for a worker or a long run is the only reason to
  pause.
- **Decisions are the lead's to make, with its best judgement.** Where
  the lead would once have asked (a design choice the plan leaves open, a
  worker's departure from its brief, whether a slowdown or a thin spot is
  acceptable or worth fixing, how to resolve a failing gate), it decides,
  **writes the decision and its reason into `docs/ISSUES.md` (under the
  issue) or the session's entry in `docs/WORKLOG.md`**, and proceeds. Tom
  reads those afterwards and can reverse a decision then. The earlier
  "come back to Tom" points in the plan (the 10 % timing rule of step 0d
  among them) are the lead's own decisions now.
- **Use the worker agents to get the work done**; the lead briefs,
  reviews every diff, runs the gates and merges.
- **Rules written in advance are guides for judgement, not absolutes**
  (Tom, 2026-11-11: "Writing down strict rules prospectively can cause
  problems later where judgement after investigation would be best").
  The tolerances are the example he gave. A tolerance-tier failure is
  first a defect to look for, and a tolerance is not adjusted while
  something may be wrong. But a tolerance that was set once is not
  absolute: **if a thorough investigation explains why it cannot be met
  and shows there is nothing wrong with the code, the lead may adjust it**
  (1e-9 to 5e-9, say) **and documents it**: the cause, the evidence, the
  old and new value and the margin that remains, in
  `regression_tol_settings` beside the value, in the commit, and under
  the issue or in the worklog. The same goes for the other rules in this
  file: the lead says what it found and why it departed, in writing.
- **What does not change:** agents never run `medium` or larger (Plan A
  was to end with one `fast` run; **since 2026-11-12 it ends with one
  `essential` run**, FD-023, made by an Opus worker, then a report to
  Tom, after which block B is planned with him; no `medium` run before
  block C is done); workers do not change
  a tolerance or replace a reference on their own (they report, the lead
  decides); a reference is replaced only deliberately, with the reason
  in the commit;
  the lead pushes this repo's `main` to origin after a reviewed merge
  whose gates passed (Tom, 2026-11-13: he is the only one working on it;
  never a force-push, never a worker branch; the manuscript repo only
  when Tom says); the scope is Plan A as written, and work the lead
  would like to add beyond it is noted in `ISSUES.md` or the worklog as a
  suggestion, not done.
- Decisions that record what the paper will say (parameter values,
  condition names) still go into the to-do list in the manuscript repo,
  marked as the lead's decision so Tom can find them. **Which figures the
  draft shows, and in what version, goes into
  `../StochasticPlasticDynamicalSystemPaper/docs/final_draft/Figure_plan.md`**
  (since 2026-11-13): one row per figure (status, what changes, the
  function and run that make it, who decided), then a dated log. A
  proposal there is marked "lead (proposal)" until Tom decides.

How to use the worker agents:

- Each is defined by one file, `.claude/agents/matlab-fable-N.md` or
  `matlab-opus-N.md`: its model and effort, its own MATLAB MCP server
  (tools `mcp__matlab_fN__*` or `mcp__matlab_oN__*`), and its standing
  instructions. **The files are generated and not tracked**: on each
  machine `uv run <MatlabAgenticOrg clone>/setup_repo.py <this repo>`
  writes them from one template with that machine's MATLAB paths (add
  `--force` to replace existing ones). Never edit them here; change a
  worker's behaviour in `agents/matlab-worker.md.tmpl` of MatlabAgenticOrg
  and rerun the script. The template names no repository, so what a worker
  must know about this one is in this file: the path setup is
  `setup_paths`, the stages and full regression tiers need a pool up, and
  `run_all_paper_analyses` and `make_all_paper_figures` are whole-machine
  entry points.
- The lead starts one with the Agent tool, `subagent_type` set to the
  agent's name (`matlab-fable-1`), and `isolation: "worktree"` when another
  worker is running. **They are listed only in a session started with this
  repo as the working directory, after the files existed**; if they are
  missing from the agent list, restart the session here.
- **Three things found on 2026-11-30** (in FractionalReservoirRust, on the
  Mac mini; MatlabAgenticOrg's README has the measurements):
  - **Listed is not enough.** A worker gets its MATLAB only when this
    folder itself is trusted in `~/.claude.json` (run `claude` once in a
    terminal here and accept the trust dialog; the user does that, not an
    agent). Without it the worker starts with no `mcp__matlab_*` tool and
    nothing says why.
  - **Workers started together can run each other's code**, silently,
    when their calls arrive at the same moment (a fault in the MATLAB MCP
    server's helper, not fixed in v0.16.2). The worker prompt's first
    MATLAB call, `mcp_private_session()`, prevents it: look for
    `private ids set` in the report of every worker started in one
    message with another. A session keeps the worker prompts it started
    with, so after `setup_repo.py --force` start a new session, or put
    that call in each brief. Workers were started together on the
    workstation before this was known; run
    `uv run <MatlabAgenticOrg clone>/tests/crosstalk.py` there to see
    whether it happens on that machine.
  - **A pool is held only while it is needed** (Tom): a worker releases
    its pool when the parallel part of its job is over, not only before it
    finishes.
- A brief follows Plan A, section 7.4: `pool: N` on the first line, the
  goal and its issue number, what to read, the files it may edit, the
  acceptance commands, the commit rules, what to report.
- A worker commits on its own branch and reports. It never merges, never
  replaces a regression reference, never edits `ISSUES.md`, `WORKLOG.md`
  or the plan: those are the lead's. The lead sets the issue to
  `in progress` when it briefs the worker, and to `done` with the commits
  when the merge has passed its gates; the worker's report goes into the
  session's worklog entry.

**The plan for block A is `docs/Plan_A_chained_vessicles.md`**: the design
of the chained-pool model and its per-neuron spread, the tests, the gates,
the order of the builds and which worker did each. **Block A's code is
built and the plan is closed out (2026-11-12)**; its section 10 says, item
by item, what is met and what is not. Read it before changing the route
models, the spread or the `mu7chain` bundle. Three things it leaves open,
all by Tom's decisions of 2026-11-12: the full regression tier is
deferred and its reference is stale; on the preset with the depression
spread only the `essential` run and a three-trial memory-capacity run
have been made, so the three-condition figure set and the stages behind
figures 5 to 8 (memory capacity apart) have not run on it; and the
`medium` run waits until block C is done.

**Block B is being planned (from 2026-11-12).** It starts from pilots,
each a short exploratory run with its own report under
`figs/explore_B/<pilot>/` (local) and its scripts under
`scripts/examples/` or `scripts/explorations/block_B_pilots/`. The two
networks' conditions are defined once, in
`run13_condition_model` and `bursting_condition_model`; pilots call
those and do not re-derive them. Nothing in a pilot is tuned to produce
an effect.

**Block C (FD-010, from 2026-11-12 night): memory capacity over gain and
bias.** The plan is `docs/Plan_C_memory_capacity_gain_bias.md`; the
lead's decisions are numbered under FD-010 in `docs/ISSUES.md`. The stage
is **`run_mc_gain_sweep`** (`src/analysis/`): memory capacity and
$\lambda_1$ at every point of a grid of `level_of_chaos` (gain) by `S_c`
(bias), every condition built on the same seeds per job, one small file
per finished job under `<output_dir>/mc_gain_sweep/jobs/`, so a repeat of
the same call resumes (checked on the real run: 126 done, 28 run). It is
a plain `parfor` over a job table, not a `ParamSpaceAnalysis2` sweep (PSA
has no hook for a per-job memory task). Its sizes are its own table by
run mode: `essential` is 12 jobs, about 10 minutes on 12 workers, the
size agents run; `fast` is the report's grid (11 gains by 7 biases by 2
seeds, about 2 h 40, Tom's); `medium` and `production` finer. A job file
becomes table rows through `mc_gain_sweep_job_rows` only, and the delay
axis comes from `mc_delay_axis` only. `read_mc_gain_sweep` reads a
result, `read_mc_gain_sweep_jobs` a run still in progress (read-only),
and `make_block_C_figures` draws the whole set (maps, gain curves with
variant networks as rows, robustness, statistics tables) in one call.
From the entry points it is the **opt-in stage** `mc_gain_sweep` of the
bundle `mu7chain_gainbias_config` / `_run`: opt-in stages are entries
of `paper_opt_in_stages` (name, plan, run), run only when a bundle names
them in `cfg.stages`, so no other bundle runs it; a new opt-in stage is
an entry there and two functions. The variant networks are named by the
bundle (`cfg.mc_gain_sweep.variants`: tag and preset), `..._mu7chain_EI3to2`
and `..._mu7chain_EI2to3` (mean weights 8.4 / 5.6 and 5.6 / 8.4, sum held
at 14), each run gain only at its own bias into
`<run_dir>/mc_gain_sweep_<tag>/`. The result of the quick test is
`docs/notes/Block_C_results_2026-11-13.md`. **The second axis need not be
the bias** (FD-024): `second_axis` names any one scalar model property
(`S_c` by default) and `second_levels` its levels; `mc_sweep_second_axis`
is the one mapping from the property to the table column, the job-file
token and the settings names. The bias keeps its old names (column
`bias`, token `b`, `bias_levels`), and the job signature gains
`second_axis` only off the default, so results made before still read
and resume. **Self-negative feedback** is `SRNNCellTypePairs.self_feedback`
(`1 x C`, k in units of `R_gain1`, the bulk radius at gain 1): applied in
`get_params` only, after `level_of_chaos` and the route `scale`, as
`W_sim = g W_drawn - diag(k) R_gain1`; it breaks Dale's law for E cells,
accepted (Tom, 2026-11-13). `self_coupling` is its signed alias
(`W_ii = +s R_gain1`, s < 0 negative feedback), the axis Tom's figures use.

**Block C runs with block A since FD-025** (Tom, 2026-11-13 evening):
`mu7chain_AC_run(run_mode)` (bundle `mu7chain_AC_config`, composed from
`mu7chain_config` and the block C stage; `mu7chain_config` alone is
unchanged; block B stays out). The block C stage runs a list of grids
(`cfg.mc_gain_sweep.grids`), all jobs through one parfor: gain x bias
(gains log-spaced 0.1 to 4, bias -0.6 to 0.6) with the two E:I networks
along gain, and gain x self-coupling (gains linear 0.1 to 4, s -4 to 4),
into `<run_dir>/mc_gain_sweep_bias/`, `..._bias_EI3to2/`, `..._bias_EI2to3/`
and `mc_gain_sweep_selfcoupling/` (one function names them,
`mc_gain_sweep_folder`; the old single-grid folder still reads). Sizes in
one place, `mc_gain_sweep_grid` (levels per axis x networks): essential
3 x 3 x 1 (about 20 min), fast 7 x 7 x 3 (about 4 h 25), medium 13 x 13 x 10
(about 48 h, Tom's), production 17 x 17 x 10. Registered figures: maps
with linear color scales for both grids, gain curves with two columns and
the E:I rows, robustness for both, memory capacity against lambda_1 from
the self-coupling grid, three free scatters, statistics.

**The noise-switch rollouts run with it too** (FD-026, 2026-11-14): the
opt-in stage `noise_switch` (`noise_switch_stage_plan`,
`run_noise_switch_stage`, into `<run_dir>/noise_switch/`). Copies of one
network share the noise for 10 s and then each runs on its own noise
seed (`SRNNCellTypePairs.noise_seed_schedule`, rows of [t_start, seed],
spliced by `wiener_increments` at the same absolute time index, so copies
are bit-identical up to the switch); `run_noise_switch_rollouts` measures
how fast the copies drift apart per state variable, and
`fig_noise_switch_rollouts` draws a time series per condition and a
summary. This is the spread of the state under independent noise, not a
Lyapunov exponent (there the copies share the noise). Sizes: essential 4
copies and a 5 s rollout, fast 8 and 10 s, medium 16 and 20 s. Three fixes
went in first, each of which moved numbers:

- **Every seeding call names its generator** (`rng(seed, 'twister')`;
  F1). A pool worker's default generator is not a client's, so a model
  built in a `parfor` used to differ from the same seeds built in a
  session. Client-built numbers are unchanged; sweeps run before
  2026-11-12 night (the `essential` run among them) cannot be reproduced
  to the bit. A new seeding call names the generator too
  (`test_rng_generator_independent`).
- **A reps axis is added with `psa.add_grid_levels('reps', 1:n_reps)`**
  (F2), never `add_grid_parameter`, which reads a two-element value as a
  `[min max]` range and expanded `1:2` to `n_levels` repetitions.
- **With one SFA timescale the neuron's constant is the fast end of its
  ladder draw** (F3; `build_tau_a_matrix`, `w = 0` at K = 1), so the 1TS
  constant equals the first rung of the MTS ladder on the same seed. It
  moved every one-timescale result with `tau_a_spread > 0`.

**Release noise: a second noise source, off by default** (FD-027,
2026-11-14; plan `docs/Plan_release_noise.md`; equations in
`Equations_stability_paper.md`, section "Release noise", and section 13
of `Equations_chained_MTS.md`). Spontaneous synaptic release as a gamma
process: the release of presynaptic neuron j in a step is
`F_j (r_j dt + dR_j)`, with `F_j` the route's output factor and `dR_j` a
gamma increment of mean `r_s dt` and variance `sigma_gamma^2 dt` that does
not depend on the state, one draw per neuron shared by its routes. It
reaches the network through the weights, depletes the pools and is seen
by the memory readout; SFA sees the rate only. The Wiener term stays, and
the two can be on together.

- **Properties** on `SRNNCellTypePairs`: `release_rate` (r_s) and
  `release_sigma` (sigma_gamma), `1 x C` by presynaptic type, both 0 by
  default, with scalar aliases `release_rate_all` and `release_sigma_all`
  for sweep axes. With both at 0 the code path is the earlier one to the
  bit (`release_noise_off_reference.mat`, and every existing tier).
- **How it is computed: a leak and a kick.** The mean goes into the
  drift: a route supplies its release drive `r + r_s` for the synaptic
  output and the depletion of its pools (not for facilitation or the
  calcium trace), so `dynamics_fast`, `compute_Jacobian_fast`,
  `jacobian_times` and `unpack_and_compute_states` hold no branch for it
  and the Jacobian is that of the mean dynamics. The zero-mean remainder
  is a kick applied after the whole deterministic step
  (`SRNNCellTypePairs.release_kick`, the route interface's `kick` and
  `released`; a hook in `sde_fixed_step`): pools are updated by the exact
  solution of the kick, so a pool never goes negative. The increments are
  a function of (seed, absolute step) (`release_increments`), so a
  segmented run equals a single pass. Release noise needs a stochastic
  solver (`'euler'`, `'heun'`, `'sra1'`); noise is "on" when either
  source is on.
- **Memory capacity: the lean path only** (the other path refuses it),
  with the noise held per segment (`wiener_segments`). The readout
  `'release_filtered'` is the realized release through a tau_d filter,
  computed from the stored states and the increments; no state variable
  is added for it.
- **Lyapunov exponents:** top-K runs unchanged on the mean-dynamics
  Jacobian. Against Benettin on the same increments it agrees to about
  0.03 1/s at every noise level of the maps, the size of their difference
  with the kicks off, so the maps use top-K;
  `run_mc_gain_sweep(..., 'lya_method', 'benettin')` is the pathwise
  alternative. 200 Hz is enough.
- **References of its own:** the exact tier `rapid_release`
  (`run_all_tests('test_regression_rapid_release')`,
  `make_regression_reference('rapid_release')`) and the tolerance suite
  `release` (`regression_tol_check('release')`,
  `regression_tol_release.mat`, 20 mutations in
  `regression_tol_mutations_release.m`, all caught). Both are in the
  quick suite.
- **In the A + C bundle, every mode:** three more grids of the block C
  stage, all read through `'release_filtered'`: gain x sigma_gamma
  (`mc_gain_sweep_releasenoise/`), self-coupling x sigma_gamma
  (`mc_gain_sweep_selfcoupling_releasenoise/`), both at the leak
  r_s = 0.002 with the Wiener noise off, and gain x sigma_u
  (`mc_gain_sweep_wienernoise/`) with release off. A noise axis is a zero
  level followed by log-spaced levels (the grid table's spacing
  `'zero_log'`, on either axis; sigma_gamma 1e-4 to 1e-2, sigma_u 2.5e-4
  to 0.025; the calibration is in `mu7chain_gainbias_config`), and the
  maps draw it as its log ladder with the zero one step below
  (`mc_axis_spacing`). A grid may carry its own `model_args` and
  `readout_signal`. With them block C is 51 jobs at `essential` (about
  45 min), 777 at `fast` (about 11 h 40) and 8710 at `medium` (about
  131 h); the sizes quoted above are the first two grids alone. The leak
  alone moves the network (memory capacity 11.2 to 12.5 on chained MTS),
  so the zero-noise row of a release map is not the network of the other
  maps.
- **Time series:** `fig_noise_levels_timeseries` draws the conditions at
  several levels of any scalar property; the bundle registers it for
  sigma_u and for sigma_gamma (`Fig_noise_levels_wiener`,
  `Fig_noise_levels_gamma`).
- **`SRNNModel2` is defunct** (Tom, 2026-11-14): it has no release noise,
  gets no new support and is left as it is. Statements below that name it
  as the default class predate this.

Decisions already made that affect the code: depression gains a **chained
vesicle-pool model** as an opt-in per route, beside the current product,
which stays the default and gives the same numbers to round-off (FD-004).
A route with one depression component is the single-timescale condition.
It is equivalent to the chain with the reserve held full, but it carries
**no reserve variable**: the model never keeps an unused or clamped state
variable, because it enlarges the state and adds zero eigenvalues and zero
Lyapunov exponents that mean nothing. The same rule holds for
facilitation. **Every analysis runs four conditions** (no adaptation, 1TS,
chained MTS, product MTS); **the paper shows three**. In the figures
chained MTS takes over product MTS's base colour and position, and a
second version of every figure adds product MTS as a fourth column in
green. **Since 2026-11-16 (FD-030) that holds at `essential` and in the
tests only:** product MTS will not be in the paper, so from `fast` upward
the mu7chain bundles simulate three conditions and draw the 3cond set
alone. `cfg.run_conditions` (stated by mode in `mu7chain_config`, empty =
every condition of the preset) selects them and reaches every stage by
argument; `make_all_paper_figures` refuses a figure set naming a condition
the run did not simulate. **Block C since FD-029 (same day):** only the
gain by self-coupling grid runs of the 2-D grids (self-coupling -4 to 6,
gain 0.05 to 5 log-spaced; essential 7 x 7 x 2, fast 7 x 7 x 3, fastmedium
11 x 11 x 5, medium 21 x 21 x 5), with two 1-D noise sweeps at the preset
(`noise1d_wiener`, `noise1d_release`; `fig_mc_noise_sweeps`); the bias
grid, the E:I networks and the 2-D noise grids stay defined and are
switched on by tag in `mu7chain_gainbias_config`. The maps' paper style is
guppy on a symlog lambda_1 scale with no top or right ticks, zero line,
flags or spread row (`dark_center_colormaps`). The sizes and grids quoted
in the block C and release-noise paragraphs above predate both.

**The code is to be general, not branched per model** (Tom, 2026-11-11;
plan, section 2). Product depression, today's facilitation, the chain and
chained facilitation sit behind one route interface. Do not leave the
product code untouched and add `if chain` branches to keep a byte-exact
test passing: that was the plan's first rule and Tom rejected it. The
build order is: the pool module (FD-017), a **tolerance regression tier**
with an anchor from the untouched model class, mutation checks on it, the
refactor behind the interface with no new model, then the chain, then
chained facilitation.

### Regression tests: run these around every change

Three tiers, each comparing against a reference saved from the code as it
stood on 2026-11-10, **before** the model class was touched (FD-003). All
use the 100-neuron regression network (`regression_pairs_*` presets, the
manuscript network at one fifth the size; do not retune them).

| Tier | Run it with | Time | What it covers |
|---|---|---|---|
| Ultrarapid | `run_all_tests('test_regression_rapid')` | 36 s | `SRNNCellTypePairs`, `ParamSpaceAnalysis2` and `SRNN_ESN_reservoir` called directly: trajectories, Jacobians, all three Lyapunov estimators, transient gain, a sweep, memory capacity, and the synapse options the paper's presets leave off. Bit for bit. |
| Stages | `run_all_tests('test_regression_stages')` | 2 min | Three stage functions (Lyapunov spectrum, transient gain, memory-capacity example) and four figures. |
| Full | `run_all_tests('test_regression_bundle')` | about 50 min | Every stage and all 36 figures of the manuscript's bundle (`regression_fast_config`). |

Run the ultrarapid tier after every edit to the model, the reservoir or the
sweep driver; the stages tier before committing a change to a stage or a
figure; the full tier at milestones. **As of 2026-11-12 the full tier is
deferred and its reference is stale** (Tom: skip it for now, proceed
without it, possibly run it overnight from a checkout). The stored
reference predates the retitled product condition, the spread fields in
`resolved_defaults` and the stage selection of FD-023, so it gates
nothing until a run against it has been looked at and the reference
replaced deliberately; `docs/WORKLOG.md`, entry of 2026-11-12 16:30. The code is in
`scripts/tests/regression/` and the references in `scripts/tests/fixtures/`
(force-added). **A reference is replaced only deliberately**: delete the
fixture, run `make_regression_reference(tier)` from a clean tree, and say in
the commit message why the expected values moved. Figures are compared by
file name, not by pixel.

**These three tiers compare bytes, so they gate changes that should move
no number** (the pool module, configs, figures, plumbing). They cannot
gate a rewrite of the model's arithmetic, where a reordered expression
changes the last bit, and a tolerance cannot be applied to their chaotic
trajectories. For that there is a **tolerance tier** (FD-020, Plan A
sections 2 and 6; built 2026-11-11). **Its tolerances are fixed** (Tom,
2026-11-11) after the mutation checks: 55 deliberate errors in the model
and reservoir classes, every one caught by compared values
(`docs/notes/Tolerance_tier_mutation_checks_2026-11-11.md`; the harness
is `regression_tol_mutate`). Those checks calibrated the tolerances and
that job is finished; see "When to run mutation checks" below the table
for what they are used for now:

| Run it with | Time | What it covers |
|---|---|---|
| `run_all_tests('test_regression_tolerance')` (in the quick suite), or `regression_tol_check('anchor')` | 24 s | **Pointwise:** `dynamics_fast`, `compute_Jacobian_fast`, `jacobian_times` and a canonical view of the parameters at 111 states stored in the fixture (chaotic and stable networks, three conditions, noise off and on, and the three-cell-type options network), at rtol 1e-12. **Stable, end to end:** small stable networks (`regression_stable_steps_*`, gain 0.2, n = 40): trajectories, all three Lyapunov estimators, transient gain, a sweep, memory capacity, at rtol 1e-9, discrete outputs exact. |
| `regression_tol_band_check('rapid' \| 'stages' \| 'full')` | as that tier | The existing digests with a loose tolerance: structural rows fail, value rows are listed as a band. On demand. |

It compares **element by element** (`regression_tol_compare`; the exact
tiers' `regression_compare` compares digest statistics) and reports the
largest difference per leaf on a pass too, so a pass says how close it
was. An element passes when it moved by no more than rtol times the
largest magnitude in its leaf. Every tolerance, and the four leaves that
need a looser one with the measured reason for each, is in
`regression_tol_settings`. The tier stores physics, never the `params`
struct, so it survives a refactor of the model; leaves that exist only in
a new run are reported, not failed.

**When to run mutation checks (Tom, 2026-11-12).** The normal standard
for a change is: unit tests of the equations (finite-difference
Jacobians, closed forms), the tolerance tier within its tolerances, and
the lead's review of the diff. When those hold, proceed to the next
step. Mutation checks are not part of that standard. They say nothing
about whether the equations are right; they only show whether a
reference would notice a later error, and they are slow (the spread's 57
mutations, run twice, took about two hours on the critical path and
found two low-stakes gaps). So:

- Run them only for a change that adds **new arithmetic to the dynamics
  or the Jacobian** (a new route model, a new term), not for
  parameter plumbing, draws, configs or display code.
- Keep the list **short and targeted: 10 to 15, one per kind of site**
  (a term's sign, a dropped Jacobian block, a parameter off by 1e-6, one
  function of the four computing with different values from the others).
  Near-duplicates of a kind already covered are left out.
- When a reference changes, **re-run only the mutations that the change
  affects**, not the whole list.
- The lists already written (`regression_tol_mutations_*.m`) are kept as
  they are and are not re-run as a matter of routine.

**The anchor**, `scripts/tests/fixtures/regression_tol_anchor.mat`
(8.7 MB), was captured from the model class before it was touched (blob
`2b0118d4`) and is kept throughout: compare against it after every merge
that touches `src/model/` or `ParamSpaceAnalysis2.m`. Before a critical
edit also capture a pre-edit reference,
`make_regression_tol_reference('<name>')` (written under
`data/regression_tol/`, never committed), and compare after with
`regression_tol_check('<name>')`. **A tolerance-tier failure is a defect
to look for first.** Investigate it; do not adjust a tolerance or
re-capture while something may be wrong. If the investigation explains
why the tolerance cannot be met and shows the code is right, the lead may
adjust it and documents the cause, the evidence and the remaining margin
(see "Rules written in advance" under "Current work"). The tier
runs serially in the client and does not need a pool; at its sizes the
thread count moves nothing in the pointwise layer. The three exact
references were re-captured once after the refactor of Plan A step 0d
passed it (2026-11-12).

**The anchor is kept, and 176 of its leaves are superseded**
(2026-11-12 night, FD-010 decision 12). The one-timescale SFA fix (F3
under "Block C" above) moved the `sfa1_std1` cases on purpose. The
anchor's maker refuses to overwrite it, by design, so those leaves are
listed in `regression_tol_settings` as `T.anchor_superseded`, with the
reason: `regression_tol_check` does not compare them against the anchor
(and only against the anchor), counts them and prints one line.
`test_regression_tol_superseded` and `test_regression_tolerance` fix the
count at 176. The same cases are guarded bit for bit by the ultrarapid
tier, whose references, with the stages reference and the `chain`,
`stf_chain` and `spread` suites, were re-captured after F3 (`373155b`).
A later deliberate change of physics is recorded the same way: a pattern
and a reason, never a looser tolerance.

**The chain has references of its own** (Plan A step 5, 2026-11-12),
because the anchor and the three exact references above contain no chain
route. A second suite of the tolerance tier, `chain`
(`regression_tol_check('chain')`, reference
`scripts/tests/fixtures/regression_tol_chain.mat`,
`test_regression_tolerance_chain`): the regression network with four
chain routes and a mixed four-cell-type network in which one presynaptic
type has a chain, a two-component product, a one-component and an
undepressed route. And an exact tier, `rapid_chain`
(`run_all_tests('test_regression_rapid_chain')`,
`make_regression_reference('rapid_chain')`). Both are in the quick suite,
about 20 s each. A pre-edit capture of a suite other than the base one is
`make_regression_tol_reference('<name>', 'suite', 'chain')`. Each route
model added after the chain gets a suite of its own the same way:
release-coupled facilitation has the suite `stf_chain`
(`regression_tol_stf_chain.mat`, `test_regression_tolerance_stf_chain`,
2026-11-12), and release noise the suite `release` with the exact tier
`rapid_release` (2026-11-14). Whether it also gets a mutation list, and
how long a one, is decided by "When to run mutation checks" above.

**Route models, in one paragraph** (Plan A, sections 4.0 and 4.6; the
equations are in `Equations_stability_paper.md`). Depression and
facilitation of a route live in `src/model/routes/`: `route_product`
(independent pools multiplied, with the geometric mean and the zero
floor, times output-only facilitation; the default) and `route_pool`
(vesicle pools: `std.model = 'chain'` for a releasable pool and a
reserve; `stf.model = 'chain'` for release-coupled facilitation, with
`tau_h` for a calcium trace). `route_model(name)` is the registry.
`dynamics_fast`, `compute_Jacobian_fast`, `jacobian_times` and
`unpack_and_compute_states` call a route's model once and hold no
depression or facilitation arithmetic. **A new mechanism is a new or
extended route model, never a branch in those four functions.** Display
code asks the model: `SRNNCellTypePairs.std_route_factor` and
`stf_route_factor` for a route's factors, the model's `steady_state` for
the closed form; nothing outside `src/model/routes/` writes `prod(b)` or
`1/(1 + r tau_rec/tau_rel)`.

Two things to know. The full tier runs longer than the MATLAB MCP client
waits (a call silent for 30 minutes is dropped, though MATLAB carries on):
launch it and read `data/regression_fast/<tag>.result.txt`. And **no tier
covers the joint parameter-space sample**, because `ParamSpaceAnalysis2`
seeds it with `rng('shuffle')`: its 128 grid points differ on every run.
(Since FD-016 a bundle can set `cfg.param_space_seed` to make the sample
repeatable; the regression bundle and every existing config leave it
unset, so their behaviour and the references are unchanged.)

**Launching a long run through a timer:** the TimerFcn must be a plain
function-handle call, for example
`@(~,~) regression_check('tag', 'x')`, with an `ErrorFcn` that writes the
error to a file. An `evalc('try ... catch ME ...')` inside an anonymous
function fails at once with "Attempt to add ... to a static workspace",
silently as far as the MCP call can tell (this cost a 30-minute wait on
2026-11-11). Check that the run directory exists a minute after
launching.

**The stages and full tiers need a parallel pool up, of any size** (found
with FD-017). A pool of 4 and a pool of 14 give identical bytes, but a run
with no pool is serial in the client and differs from the references at
round-off (1e-13 to 1e-15 relative, 466 leaves of the stages tier): the
client is multithreaded and a pool worker is not. The ultrarapid tier is
serial by construction and passes with or without a pool. One leaf does
depend on the pool's size: three stages save `settings.n_workers`, and the
references were captured on 14 workers. Until the references are
re-captured with that leaf ignored, either hold 14 workers or call the
check with it ignored:
`regression_stages_check('ignore', {'settings\.n_workers$'})`,
`regression_check('ignore', {'settings\.n_workers$'})`.

### Parallel pools: one module, one allocation per MATLAB session

**All pool handling goes through the pool module** (FD-017): `pool_set`,
`pool_ensure`, `pool_restart`, `pool_release`, `pool_status`. **Since
2026-11-19 the module is not in this repository.** It lives in the shared
repository `MatlabAgenticOrg` (its `matlab/` folder; github TomRichner, one
clone per machine), so that MATLAB sessions of every repository on a
machine share one registry and one budget. `setup_paths` puts it on the
path through `use_matlab_agentic_org` (repo root), which finds the clone
from the environment variable `MATLAB_AGENTIC_ORG` or from the one-line
file `~/.matlab_agentic_org`, and errors with the fix on a machine that has
not been set up (`uv run <clone>/setup_repo.py <this repo>`, once per
machine). A git worktree finds the same clone. The module's own test is
`<clone>/tests/test_pool_module.m`; `scripts/tests/test_pool_entry_points.m`
here checks the two entry points' refusal. `src/util/pool_log_hook.m`
keeps the module's printed lines in the run transcript.

Nothing in `src/` or `scripts/` calls `parpool`, and nothing opens the
default profile, which on the workstation is `Just1` (one worker, kept on
purpose by Tom to hold a licence seat). Automatic pool creation is off
there, so a `parfor` reached with no pool runs serially (`pool_set` warns
on a machine where it is on).

- `pool_set(N)` records this session's allocation (in an environment
  variable of the MATLAB process, so it survives `clear all` and
  `clear classes`) and opens exactly N workers on the `Processes` profile;
  `pool_set(0)` states that the session holds none. Options: `'label'`,
  `'low_priority'`.
- `pool_ensure()` is what library code calls: the pool that is up, else
  the allocation opened now; empty at allocation 0; empty **with a loud
  warning** when no allocation is set. `pool_restart()` replaces
  `restart_parpool`. `pool_release()` closes the pool and sets the
  allocation to 0. `pool_status()` lists every session on the machine,
  whichever repository it was started from, with its allocated and
  actually running workers and its working folder, and prints how many
  workers are still available.
- **`run_all_paper_analyses` and `make_all_paper_figures` refuse to start
  until the session has an allocation.** Run `pool_set(N)` first.
- The budget is per machine: 12 workers on the workstation (6 on the
  MacBook Air), summed over every MATLAB on the machine (the lead's, each
  worker agent's, and other repositories' sessions). It is reported by
  `pool_status`, not enforced. The profile name is written once, in
  `pool_config`; the budgets are in `machines.json` of MatlabAgenticOrg.
- A stage's own `n_workers` argument no longer opens anything.

## What this project is

MATLAB research code for simulating and analyzing a Spiking Rate Neural Network (SRNN) reservoir with spike-frequency adaptation (SFA) and short-term synaptic depression (STD). The dynamics implemented are:

```
dx_i        = (-x_i + Σ_j w_ij · θ_j + u_i)/τ_d · dt  +  (σ_u/τ_d) · dW_i
θ_i         = r_i · Π_m b_{i,m}
r_i         = φ(x_i - (c/K) · Σ_k a_{i,k})
da_{i,k}/dt = (-a_{i,k} + r_i) / τ_{a_k}
db_{i,m}/dt = (1 - b_{i,m})/τ_rec_m - (b_{i,m} · r_i)/τ_rel_m
```

**The equations live in ONE human-written file**, `docs/EquationsParametersDocs/Equations_stability_paper.md`
(plus the *generated* `doc_equations_table/equation_table.md`, rebuilt from a live
model on every figure run). They were previously restated by hand in eleven
places and drifted apart; the block above is a summary for orientation, and that
file is authoritative. **Do not add a twelfth copy** — link instead.

**One second statement exists, by Tom's request (2026-11-12):**
`docs/EquationsParametersDocs/chained_MTS/Equations_chained_MTS.md`, the
chained multiple-timescale model written for a reader of the manuscript: its
notation extended per route and per neuron (every time constant carries the
neuron index, $\tau_{rec,im}$), the reductions, steady states, how the
per-neuron values are drawn, and what changes against the manuscript's product
form. Its equations were coded independently and checked against `route_pool`
and `dynamics_fast` at round-off. `Equations_stability_paper.md` remains the
statement the code is checked against; the chained-MTS file must agree with it,
so **a change to the route models or the spread is made in both**. Its PDF is
built beside it with pandoc and is not tracked.

Three things the block above is easy to get wrong:

**Placement of `b`.** `θ_i` is the SYNAPTIC OUTPUT — the rate after depression.
The rate `r_i` is the **pre-depression** output of the nonlinearity; depression
enters as the product `θ_j` in the recurrent sum, i.e. presynaptically and
multiplicatively. Consequently SFA and STD are both driven by the raw rate `r_i`,
not by `θ_i`. This is not cosmetic: the alternative framing `r_i = b_i·φ(...)`
would make SFA integrate `b_i r_i`, make the STD ODE depend on `b_i² r_i`, and
put a factor of `b` into the `a→x` and `a→a` Jacobian blocks. The code
(`dynamics_fast`, `compute_Jacobian_fast`) implements the form above.

**`c` is divided by `K`, the SFA timescale count** (`params.c_eff = obj.c ./ max(1, obj.n_a)`,
`SRNNCellTypePairs.m:659`). Every `a_k` relaxes to the rate, so `Σ_k a_k → K·r`
and the division makes the steady-state adaptation `c·r` exactly — independent of
how many timescales carry it. **`c` is therefore the TOTAL adaptation budget**,
and changing `K` changes the timescale *structure* without changing adaptation
*strength*. Depression USED to have no such factor: it enters as a PRODUCT, each
`b` rests at 1, and with both timescales at the same τ_rel/τ_rec the second
timescale SQUARED the steady-state depression, so the one-vs-multiple comparison
changed STD strength along with timescale count. Since 2026-09-13 the paper's
presets match the two at r_ref = 0.25 (a route `scale`, or usage-matched τ_rel;
see `docs/EquationsParametersDocs/Equations_stability_paper.md`, § "2026-09-13:
STD strength matching"). Note `SRNNModel2` also has `c/K` but
`src/model/jacobian/compute_J_eff.m` does **not** — see its header.

**Facilitation exists but is unused by the paper's preset.** `SRNNCellTypePairs`
supports per-route STF, contributing a further presynaptic product `Π_n g_{i,n}`
to `θ`, with `dg/dt = (1-g)/τ_dec + (G-g)·r/τ_fac`.

Connectivity uses Random Matrix Theory (Harris 2023) tilde-notation. Outputs are largest Lyapunov exponent (LLE), full Lyapunov spectrum (QR method), firing rate statistics, and parameter-sweep histograms.

## Running things

Path setup is a **once-per-session** action: run `setup_paths` with the MATLAB cwd at the project root (the function lives at `setup_paths.m` in the repo root, so it resolves with no prior `addpath`). It adds `src/` and `scripts/` recursively and is idempotent. After that, any script in the repo runs from any cwd.

Entry-point scripts (the `run_all_analyses` pipeline, the `Fig_*` presentation scripts, the runnable memory-capacity scripts) still call `setup_paths()` on their first line so they can be launched cold. Smaller scripts — everything in `scripts/tests/`, examples — assume the session is already bootstrapped and contain **no path code at all**. Do not reintroduce per-script `addpath`/`genpath` bootstrap lines.

**Console verbosity is ONE setting with three levels** (2026-09-14): `verbose` = everything (per model, per job, per seed; what used to print unconditionally), `minimal` = **the default** (one line per stage or batch, one per failure, the final summary; a full `fast` pipeline transcript fits a screen per stage, which is what an agent supervising a run over the MATLAB MCP needs), `near-none` = errors and the one-line outcome of each entry point. It is `cfg.verbose` in `paper_config` and every `*_config.m`, `ctx.verbose` from `resolve_run_context`, `opts.verbose`/`cfg.verbose` on every stage, a `verbose` property on `ParamSpaceAnalysis2` and on both model classes (so it rides `model_args` into the parfor workers), and `verbose` on `make_all_paper_figures`'s prefix into every `fig_*`. Print through `vprintf(level, needed, fmt, ...)` (`src/util/`), never a bare `fprintf`; `verbose_level` ranks the names and accepts a logical for old saved objects. **Warnings and errors are never gated**, `fprintf(2, ...)` failure lines stay, and `verbose` is excluded from `resolved_defaults` and `same_config`. The `evalc` wrappers the stages used to need are gone; tests still use `evalc` to capture what they assert on. `test_verbose_levels` checks a model and a sweep print nothing at the default. **The transcript is saved with the data** (2026-09-14): `run_all_paper_analyses` writes `<run_dir>/command_window.log` and `make_all_paper_figures` `<fig_root>/command_window.log`, each under an `onCleanup`. **Since 2026-09-15 the log is written by `vlog` (`src/util/`), not `diary`**: every `vprintf` line and every `vfail` line (the ungated stderr failure line, which replaced the bare `fprintf(2, ...)` calls in the entry points and the overnight queue) is appended to whatever log is open, so the transcript is complete however MATLAB was launched. `diary` only saw the command window, and the MATLAB MCP server captures that before `diary` does, so every MCP-launched run had two empty logs (the mu5 run among them; its transcript survives only as `data/sfaEI_mu5_fast_launch_log.txt` from an `evalc` wrapper). Not captured: MATLAB's own warnings (the last one raised during each stage is appended by `run_all_paper_analyses`) and anything a parfor worker prints. Bare `fprintf` in library code bypasses the log too, which is one more reason to use `vprintf`.

### The two entry points

**Everything the paper needs runs from two functions in `scripts/paper/`:**

```matlab
run_dir = run_all_paper_analyses();          % all heavy compute, hours
results = make_all_paper_figures();          % every figure, minutes
```

- **`paper_config.m` is the one file to edit.** It names the preset, the run mode, and the figure registry. Change the preset there and both masters follow.
- `run_all_paper_analyses` runs the sweep pipeline (which creates the dated run directory and its `run_manifest.mat`), then memory capacity, the MC example, and the eig-heatmap sampling into subfolders of it — so one run directory holds everything the paper was built from. Each stage is wrapped, so one failure does not cost the rest of an overnight run.
- `make_all_paper_figures` resolves **one** run directory and passes it to all 17 figures, then regenerates the manuscript's equation/parameter tables. It reports success as *files actually on disk*, not as "the call returned" — `save_some_figs_to_folder_2` catches export failures and carries on, so a figure can otherwise "succeed" having written nothing.

Four figures name their own preset because they are deliberately different networks (bursting, Sompolinsky, the STF single-neuron cartoon, and memory capacity); every other figure inherits `cfg.preset_name`.

### The sweep pipeline

`src/analysis/` holds the orchestrator and its three sub-analyses. **They are all functions**, taking a context struct and returning their output directory:

- `run_all_analyses(preset_name, run_mode, ...)` — orchestrator; runs the three below into a single dated `data/param_space/run_all_<dt>/` directory and returns it. Defaults to the paper's preset at `'medium'`. This is the **sweep** pipeline only.
- `run_sensitivity_analysis(ctx)` — 1D sweeps (`ParamSpaceAnalysis2` with `randomize_order=false` and `reps` as a grid axis). Returns one dir per swept parameter.
- `run_tau_sensitivity_analysis(ctx)` — vector-parameter sweep over `tau_a_E`.
- `run_param_space_analysis(ctx)` — multi-dimensional grid sweep. (Renamed from `run_param_space_analysis2.m`; the trailing `2` came from `ParamSpaceAnalysis2` and disambiguated nothing.)
- `resolve_run_context(analysis, ...)` — builds the `ctx` all three take: preset, model class, conditions, `analysis_run_config` output, merged `model_defaults`, `integer_params`, and the per-class `f_param`.

**No script in this repo runs another script and communicates through workspace variables.** Inputs are arguments; outputs are return values. The `master_*` base-workspace protocol that used to carry settings from the orchestrator into the sub-scripts (read with `exist(...,'var')`) is gone — see "Master-orchestrator conventions" below for what replaced it and why.

`setup_paths.m` lives at the **repo root** and derives everything from its own location. It deliberately enumerates `src/` and `scripts/` rather than `genpath`-ing the root: `data/`, `figs/` and `docs/` must stay off the path, and `data/param_space/run_all_*/` holds copies of the launcher scripts that would otherwise shadow the originals. It never calls `savepath`. `run_all_analyses.m` and friends derive `project_root = fileparts(which('setup_paths'))`, so they tolerate living in a subdirectory.

There is no standalone test framework; ad-hoc verification scripts live in `scripts/tests/` as `test_*.m` (e.g. `test_std_product_model.m`, `test_psa_saveload.m`, `test_SRNNCellTypePairs.m`, `test_SRNN2_S_c_heterogeneity.m`). **`run_all_tests` is the one entry point** (2026-11-10): `run_all_tests('quick')` runs the 55 fast tests in about 5 minutes (including the ultrarapid regression and the tolerance tier), `run_all_tests('slow')` the 9 slow ones (about 20 minutes plus the 50-minute full regression), and it takes a name, a wildcard or a cell of names; it returns a table and counts a printed `FAIL` as a failure even when nothing throws. Run single tests from the MATLAB editor or via the matlab MCP `run_matlab_file` tool. Two report styles coexist: some print `PASS`/`FAIL` per check and a final banner, others `assert` and are silent until they throw.

**Run the tests that cover what you touched, including the plotting assertions.** Several tests reach into figure objects (`test_SRNNCellTypePairs` checks the actual line colours of `plot_celltypes`), so a change to a colormap or a plot helper can break a test that looks unrelated to the model maths.

**Always run MATLAB through the matlab MCP server — never `matlab -batch` or any other shell invocation.** Use `check_matlab_code` for static analysis and `run_matlab_file` / `evaluate_matlab_code` for execution. The MCP server drives the user's running MATLAB desktop, which is the visible UI for any figures; a `-batch` process would be headless, would not share that session, and is not how this project is meant to be driven. Since the session is shared and live, leave it as you found it: restore the path if a check calls `restoredefaultpath`, and don't clear the workspace beyond what the script itself does.

**Gotcha: after editing a `classdef`, run `clear classes`.** `ParamSpaceAnalysis2.srnn_property_info` caches `SRNNModel2`'s property list in a `persistent` (it is called once per result by `effective_param`, so plotting loops hit it thousands of times; uncached it costs ~0.7 ms a call, which is seconds per figure on a production-size sweep). MATLAB does **not** invalidate that cache when a classdef changes on disk, so adding or renaming an `SRNNModel2` property mid-session makes the new name report as

> `'activation' is not a property of SRNNModel2. Did you mean one of: activation_function, ...`

which reads like a bug in the calling code rather than a stale cache. `clear ParamSpaceAnalysis2` and `clear functions` do **not** clear it — only `clear classes` does. That is a deliberate exception to "don't clear the workspace" above: it wipes the user's base workspace, so say so when you use it in their live session. MATLAB needs `clear classes` after a classdef edit anyway whenever live instances exist.

## Architecture

The codebase has converged on **one analysis driver** (`ParamSpaceAnalysis2`) and **two model classes it can drive** (`SRNNModel2` and `SRNNCellTypePairs`). Legacy predecessor classes and unused standalone duplicates were removed on the `refactor` cleanup branch; what remains is the current pipeline plus a small set of example/figure scripts that use the current classes.

The two model classes are **duck-typed siblings, not a hierarchy**: they share no implementation (separate `dynamics_fast`, `compute_Jacobian_fast`, state packing, and their own copies of the nonlinearity statics). A behavioural change to one is **not** inherited by the other — check whether the change belongs in both. `ParamSpaceAnalysis2` reaches either by name, so no base class is needed.

### `src/model/SRNNModel2.m` (the model)

A `handle` class encapsulating the full SRNN simulation: parameter storage (with RMT-derived dependent properties like `alpha`, `R`, `n_E`, `N_sys_eqs`), W matrix construction, stimulus generation, ODE integration, Lyapunov computation, decimation, and plotting. Lifecycle: construct with name-value pairs → `build()` → `run()` → `plot()`.

State vector packing is `S = [a_E(:); a_I(:); b_E(:); b_I(:); x(:)]` of length `N_sys_eqs = n_E*n_a_E + n_I*n_a_I + n_E*n_b_E + n_I*n_b_I + n`. The classes assume `n_b_E, n_b_I ∈ {0, 1}`.

Beyond `plot()` it carries `plot_W` (the **scaled** W — the one actually simulated, including `level_of_chaos` — imaged with a diverging colormap so zero is white and the E/I blocks read at a glance).

Many functions formerly in `src/` have been **internalized as static methods on `SRNNModel2`** (commit `6e2c58f`, 2026-02-27): `compute_Jacobian_fast`, `dynamics_fast`, `generate_external_input`, `compute_lyapunov_exponents_internal`, `benettin_algorithm_internal`, `lyapunov_spectrum_qr_internal`, `decimate_states`, `initialize_state`, `unpack_and_compute_states`, all `plot_*` and colormap helpers, and the activation functions. The standalone `src/` copies that were no longer referenced by any kept script have since been **deleted**; a few standalone helpers remain only because example/figure scripts still call them directly (e.g. `plotting/plot_firing_rate.m`, `model/jacobian/compute_Jacobian_fast.m`). When editing model behavior, **prefer the class method**, not any remaining standalone file. The original standalone-to-static mapping is in commit `6e2c58f` itself; the notes file that restated it was deleted 2026-09-02 as stale.

The older single-class predecessor `src/SRNNModel.m` (default `n=100`, `indegree=20`) was removed in the cleanup; `SRNNModel2` (default `n=300`, `indegree=100`) is the E/I model class. **Nothing in the paper pipeline uses it any more** — the last dependency, memory capacity, was ported on 2026-09-02. It is still driven by `ParamSpaceAnalysis2`, still covered by tests, and still the class `RMTMatrix`'s equivalence test is written against, but no `paper_config` preset names it.

### `src/model/SRNNCellTypePairs.m` (the per-cell-type model)

The generalization of `SRNNModel2` from two hardwired populations to **C named cell
types with per-route synapses**. Same lifecycle (`build()` → `run()` → `plot()`) and
the same duck-typed result contract, so `ParamSpaceAnalysis2` drives it via
`model_class = 'SRNNCellTypePairs'`.

What it buys, and what it costs:

- **Per-route STD/STF.** `synapse_config.<pre>.<post>.std` / `.stf` puts depression or
  facilitation on one route only — `synapse_config.E.E.std` is "STD on E→E
  connections and nowhere else", which `SRNNModel2` cannot express (its `n_b_E = 1`
  depresses *every* outgoing E synapse). STD fields are `tau_rec`/`tau_rel`; STF fields
  are `tau_dec`/`tau_fac`/`G`, with `dg/dt = (1−g)/tau_dec + (G−g)·r/tau_fac`, so `G`
  is the ceiling the facilitated gain approaches.
- **Required constructor arguments.** `n_cellTypes`, `cell_type_names`, `f`,
  `mu_tilde_relative`, `sigma_tilde_relative` have no defaults — the class is general
  over cell types, so there is no sensible one. Everything else defaults to
  `SRNNModel2`'s values (`n=300`, `indegree=100`, `S_c=0.40`, `tau_d=0.1`, …).
- **Per-type parameters are `1 x C` rows**: `f`, `n_a`, `c`, `mu_S_c`, `sigma_S_c`, and
  `tau_a` as a `1 x C` cell. `mu_tilde_relative` / `sigma_tilde_relative` are `C x C`
  blocks `(post, pre)`, or a `1 x C` presynaptic row broadcast down the columns.
- **Scalar sweep aliases** (Dependent *with* setters, so they count as settable) exist
  because a PSA grid axis has to be a settable property in its own right, and the
  per-type parameters are rows, blocks and cells. `mu_EE_relative`, `mu_EI_relative`, …
  and `f_E` (writing it sets `f = [f_E, 1-f_E]`) are **two-type only** and error when
  `n_cellTypes ~= 2`; `tau_a_E` aliases `tau_a{1}` for any number of types but errors
  unless `cell_type_names{1}` is `'E'`, so the name cannot lie. Add an alias rather than
  teaching the sweep scripts to special-case a shape.
- **`C = 1` works, and is for figures only.** A one-cell-type network builds, runs,
  and plots — `sompolinsky_pairs`, `single_neuron_stf` and `single_neuron_dualStd`
  are all `C = 1`, the last two at `n = 1` with `W = 0`. But the aliases above still
  refuse: `f_E` and the four `mu_*_relative` blocks are the sweep axes, and both are
  meaningless with one type (`f_E` is "the fraction excitatory"; the four blocks
  collapse into one). So the boundary is **`C = 1` for figures, `C >= 2` for sweeps**,
  and those errors are what enforce it — do not "fix" them, and do not teach the sweep
  scripts to select axes conditionally. A `C = 1` preset writes `1 x 1` `tau_a` rows
  in its own conditions; `test_pairs_single_celltype` checks both shapes.
  (Until 2026-08-23 `C = 1` failed in `build_network`, which configured `RMTBlocks`
  piecemeal where `set_types` is the only supported way to change `D`. If you touch
  that code, keep it atomic — and note `scripts/tests/test_pairs_single_celltype.m`
  freezes pre-fix `W` checksums for all 14 two-type presets.)
- **`plot_data.r` is keyed by `cell_type_names`**, and `br` is called
  **`synaptic_output`** here — with STF in play the quantity is not `b·r`, so it is not
  a misnamed `br`. It nests by route (`.E.E`), which is why PSA's poolers recurse.
- **Its own plots**: `plot` (compact summary), `plot_celltypes` (one column per type,
  every neuron trace, `prod(b)` collapsed across routes), `plot_eigenvalues(times_sec)`
  (needs `store_full_state = true`), `plot_W`, `plot_W_spectrum`,
  `plot_weight_histogram`. `type_colors` names its first two colours outright — type 1
  (E) warm, type 2 (I) cool — and takes `lines()` rows 3+ for further types. Wherever
  types or routes are **overlaid in one axes**, they are drawn back-to-front via
  `draw_order` (`n:-1:1`) so type 1 lands on top; colours stay indexed by type and
  legends are built in natural order, so the reversal is layering only. Per-neuron
  accents come from `neuron_colors`, which varies *lightness* within the type's hue —
  the previous `0.5*type_color + 0.5*lines(n)` blend pulled in a second hue and turned a
  fraction of the E traces blue, which the layering cannot tolerate.
- `RMTBlocks` returns a **dense** W; this class re-sparsifies, because its state
  indexing assumes sparse connectivity.

The earlier per-type class `src/SRNNCellTypes.m` — absolute tildes, no `_relative`
port, activation handles bound by capturing `obj` — was **deleted on 2026-08-19**,
along with its tests and examples and the parity section of
`test_SRNNCellTypePairs.m` that compared the two. `SRNNCellTypePairs` is now
verified against its own finite-difference Jacobian and internal consistency, not
against an independent implementation.

### `src/analysis/ParamSpaceAnalysis2.m` (the analysis driver)

A `handle` class that runs grid sweeps over `SRNNModel2`. Key behaviors not obvious from individual files:

- Configure with `add_grid_parameter(name, [min, max])`, `add_vector_parameter(...)`, `set_conditions(...)`, and `model_defaults` struct entries.
- **`model_class`** (default `'SRNNModel2'`) selects which model class to sweep — set it to `'SRNNCellTypePairs'` to sweep per-route synapse models. The classes are **duck-typed**, not a hierarchy: PSA needs a constructor and a property list, both reachable by name via `feval` / `meta.class.fromName`, so no shared base class is required. A run records its class in `resolved_defaults`/`summary_data`, and `same_config` refuses to pool runs from different classes.
- Conditions may carry **any** fields, not just `n_a_E`/`n_b_E` — a `SRNNCellTypePairs` condition can carry a whole `synapse_config` struct, which is how "STD on E→E only" becomes a condition. `run_single_job` builds constructor args in precedence order (`model_defaults` < condition < grid) and lets last-write-win, so a swept parameter is applied *after* the defaults that give it meaning.
- `model_defaults` is validated at the top of `run()` by `validate_model_defaults()`: unknown names (typos), `Dependent` properties (`alpha`, `R`, `n_E`) and non-public ones (`W`) are a hard **error** listing every problem at once. A name a **condition sets** only **warns** (it can never take effect). A name shadowed by a **grid axis** is silent — that is normal with parameter presets, which carry a value for every axis while each sweep varies a different subset; `run()` just reports it once under `verbose`. This runs before the output directory is created, so a rejected config leaves no empty dated folder.
- The condition fields `n_a_E` / `n_a_I` / `n_b_E` / `n_b_I` may **never** be grid axes — `add_grid_parameter`, `add_vector_parameter` and `run()` all reject them. Grid parameters are applied *after* condition parameters and the constructor is last-write-wins, so a gridded `n_a_E` would silently override every condition and collapse the four adaptation regimes into one. Vary adaptation with `set_conditions()` instead.
- Only the condition fields a condition **actually sets** are treated as condition-owned. The default conditions set `n_a_E`/`n_b_E` but not `n_a_I`/`n_b_I`, so `model_defaults.n_a_I` takes effect normally. (Before this was fixed it was silently dropped and the model ran at the class default.)
- To read a parameter back off a result, use `psa.effective_param(res, name)` rather than reaching into `res.config` / `model_defaults`. It applies the same precedence `run_single_job` uses (grid → condition → `resolved_defaults` → `model_defaults` → `SRNNModel2` class default) and handles vector parameters, where `res.config` holds a level *index* rather than the value. Pass `res = []` for run-wide parameters. `ParamSpaceAnalysis2.class_default(name)` gives the bare class default. Never hand-copy a class default as a plotting fallback.
- `run()` freezes the full effective parameter set into `resolved_defaults` (saved in both `psa_object.mat` and `param_space_summary.mat`), so a run directory describes itself. `same_config` compares that — runs predating the field are refused unless called with `'allow_legacy', true`. Grid axes and condition fields are excluded from it, as are the RMT `mu_*_tilde` defaults, which depend on the grid point and are filled in `build()`.
- Histogram plots colour by `f` by default; pass `'color_by', <param>` (`'ColorBy'` in the standalone `load_and_*` plotters) to colour by whatever was actually swept.
- The same network seed (W) is reused across all conditions for a given grid point so adaptation conditions can be compared fairly.
- Default conditions are 4 adaptation regimes: `no_adaptation`, `sfa_only`, `std_only`, `sfa_and_std` — toggle via `n_a_E` / `n_b_E`.
- Execution is **batched parfor with checkpoint files** (`batch_size`, `output_dir`); a run can be resumed by loading the PSA and calling `run()` again.
- `randomize_order=true` (default) gives representative early-stopping; `false` is required for sensitivity sweeps where ordered axes matter.
- **`sample_seed`** (FD-016, default empty) seeds the random order, and so the subset that `subset_fraction` keeps. Empty is the old behaviour, `rng('shuffle')` then `randperm`, so the sample differs on every run. A nonnegative integer draws the permutation from a private `mt19937ar` stream: the same sample every run, and the global random stream untouched. A bundle sets it through `cfg.param_space_seed`, which `run_all_paper_analyses` carries by argument to `run_all_analyses`, `resolve_run_context` (`ctx.param_space_seed`) and `run_param_space_analysis`. `same_config` ignores it, as it ignores `subset_fraction`. It is saved in `psa_object.mat` always and in the summary **only when set** (a summary field added unconditionally would have moved the full regression reference).
- Reps are added as a grid axis (`add_grid_parameter('reps', 1:n_reps)`), not as a separate property.
- Output directory defaults to `<root>/data/param_space/<folder_prefix>_<note>_<timestamp>/`. `folder_prefix` is overridden to `'1D_sensitivity'` / `'tau_sensitivity'` by the sensitivity scripts.

The older 1D-only predecessor `src/SensitivityAnalysis.m` was removed in the cleanup; sensitivity work uses `ParamSpaceAnalysis2` with one grid parameter + `reps`.

### Parameter presets vs. run modes

Two orthogonal knobs, deliberately kept apart:

All of these live together in **`src/presets/`**, which is the point: the two
orthogonal knobs used to sit in different trees, which hid that they are a pair.

- **`src/presets/srnn_param_preset.m`** — *which network*. `[d, model_class] = srnn_param_preset(name)` returns a struct of model overrides **plus the model class they are written for** (the name is only a lookup key; the struct is what reaches the model). Assign it to `psa.model_defaults` and layer tweaks on with plain field assignment. Presets carry physics **including** swept axes like `n`/`f`/`level_of_chaos` — a grid axis overrides the preset for the sweep that varies it, while sweeps holding that axis fixed use the preset's value. They must **not** carry `n_levels`/`n_reps` (not model properties), the run_mode timing knobs, or condition fields. The second output exists because the two model classes have **disjoint** parameter vocabularies, so a preset that did not carry its class would only fail later inside `validate_model_defaults`; it defaults to `'SRNNModel2'`. The third output is the **conditions**, which is how a preset states its own synapse routes.

  **Which routes carry STD is a property of the PRESET, not a global default.** `celltype_pairs_Sc0p2_noise0p025_dualStd_4cond` and `_7cond` — the paper's networks — put dual-timescale STD on **all four** routes (`E→E`, `E→I`, `I→E`, `I→I`), as does `mc_pairs_dualStd`. `bursting_pairs` uses `E→E`/`E→I` only, `single_neuron_*` the one `E→E` route it has, and `sompolinsky_pairs` none at all. There is no default: each case writes its own, and the difference decides whether `SRNN_ESN_reservoir`'s `'synaptic'` readout is even defined. A route may also carry `synapse_config.<pre>.<post>.scale` (positive scalar, default 1): a weight multiplier folded into `params.W` inside `get_params` and nowhere else, so the dynamics, both Jacobians and `jacobian_times` agree by construction while the drawn `obj.W` (`plot_W`, the MC shared-build check) stays unscaled. It exists for the STD strength match: `celltype_pairs_sfaEI_Sc0p2sig0p1_noise0p025_dualStdScaled_3cond_mu8p25` puts `scale = 3` on the four two-timescale routes so their steady-state synaptic output equals the single-timescale routes' at r_ref = 0.25, and `..._dualStdUsage_3cond_mu8p25` is the no-scale control that matches by lengthening τ_rel instead (`test_route_scale`).

  **EACH PRESET STATES ITS OWN ADAPTATION REGIMES, in full, in its own `case` block** — names, `tau_a` rows and `synapse_config` written out as a literal cell array. Read the block and you know the experiment; there is no second file to consult. **One exception (TR, 2026-09-14): within a run/config/preset bundle, presets MAY be related.** A derived preset that changes one named thing about its counterpart (`..._noise0_dualStd_3cond_mu8p25` calls `srnn_param_preset` on `..._noise0p025_...` and sets `sigma_u_noise = 0`, for memory capacity) is clearer than a 30-line copy that could drift. A preset must NEVER chain to one that belongs to another config's bundle; the case block says which config it belongs to.

  This replaced `srnn_adaptation_conditions`, deleted 2026-09-03, which turned a regime-set *name* (`'standard'` / `'timescales'` / `'single_multi'`) into condition structs. Two reasons it went: a preset stated its network in full but **delegated its experiment**, so understanding one meant tracing another file's locals; and only 2 of 10 presets named a set explicitly, so the other **8 inherited `'standard'` by default** and editing that one case silently changed eight networks' experiments. Regime *names* still mean one thing everywhere — `no_adaptation` is identical across the 3-, 4- and 7-condition presets, and `test_preset_conditions` asserts it — but that is now a checked invariant rather than a structural one.

  A condition is a plain struct of model-property overrides plus a `name`; `run_single_job` appends every field except `name` as a constructor argument. Note `struct('tau_a', {row})` needs the **double brace** — `struct()` given a bare cell builds one struct *per cell entry*, so the single-brace form silently yields a struct **array** instead of a condition.

  `SRNNModel2` presets spell adaptation as `n_a_E`/`n_b_E` **counts** (the class auto-fills `tau_a_E`); `SRNNCellTypePairs` presets spell it as an explicit `tau_a` cell plus a `synapse_config` — `tau_a`, not `n_a`, because on Pairs `n_a` is Dependent on `tau_a` and read-only, the reverse of `SRNNModel2`.

  **CONDITION NAMES STATE THEIR ADAPTATION STRUCTURE**: `no_adaptation`, or `sfaX_stdY` where X and Y are the number of SFA and depression timescales actually in use, plus `_stfZ` where facilitation is on. So a name means exactly one thing in every preset. Before 2026-09-03 the names were mechanism-based, and **`sfa_and_std` meant four different things** — 3 SFA + 2 STD in the paper's networks, 3 + 1 in `bursting_pairs` and both `SRNNModel2` presets, 3 + 0 in `sompolinsky_pairs`, 1 + 1 + STF in `single_neuron_stf`. Two run directories could carry the same condition folder name and different physics; `7cond` already had a *separate* regime genuinely called `sfa3_std1`.

  Consequences worth knowing: `sompolinsky_pairs` has **two** conditions, not four — it has no routes, so its old `std_only` was physically identical to `no_adaptation`, which the mechanism names concealed. `single_neuron_stf` is the only preset using `_stf`, and it needs it: without the suffix its full regime would be `sfa1_std1`, which is already the 3-condition preset's SFA+STD *without* facilitation.

  **This is a convention, not a rule.** Conditions stay fully general — one comparing `level_of_chaos` would not fit the scheme at all — so it is checked in `test_preset_conditions` as *names must not lie* (a name matching the pattern must match its actual counts; non-matching names are skipped), **not** enforced in `validate_preset_conditions`, which stays free of domain knowledge.
- **`src/presets/full_adaptation_condition.m`** — given a conditions cell, returns the name of the most-adapted regime. Needed because **four different names** now mean "fully adapted" (`sfa3_std2`, `sfa3_std1`, `sfa1_std1_stf1`, `sfa3_std0`), so the figures and tables that want one representative network cannot hardcode a literal. They used to hardcode `'sfa_and_std'`, and four figures plus the tau sweep failed with `NoSuchCondition` the first time a preset named that regime differently. `build_from_preset(preset, '')` resolves it; pass a name to override. **Beware MATLAB's `regexp`**: it returns no token for a trailing optional group even when that group matches, so `'sfa1_std1_stf1'` against `sfa(\d+)_std(\d+)(?:_stf(\d+))?` silently yields two tokens and reads STF as zero. Named tokens behave the same. Both this helper and the test therefore use **two exact patterns** instead.
- **`src/presets/validate_preset_conditions.m`** — called at the end of `srnn_param_preset`, so a malformed set fails **in the file you are editing** rather than inside a parfor worker mid-sweep. Conditions were previously the only unvalidated layer of a run: `model_defaults` and grid axes are checked up front, but condition fields reached only the model constructor. Five checks, deliberately **general** — it knows nothing about adaptation: scalar structs (catching the brace trap above); `name` present, char and unique; **every condition sets the same field set** (an omitted field does not fall back to a sibling — it falls back to `model_defaults`, silently running a different experiment); every field publicly settable on the model class; and every name a key of `srnn_condition_titles`, so no figure falls back to a raw snake_case panel title. It uses `meta.class` directly — `ParamSpaceAnalysis2.srnn_property_info` is a **private** static, and this also keeps `src/presets/` from depending on `src/analysis/`.
- **`src/presets/srnn_condition_titles.m`** — name → display text, kept **out** of the conditions on purpose. A map keyed by name is what lets a *saved* run be retitled without recomputing it; a title carried in the condition would be frozen into the run directory at compute time. Titles are **mostly structural** (`sfa3_std1` → "SFA 3τ + STD 1τ"), with two deliberate exceptions: `sfa1_std1` and `sfa3_std2` — the 3-condition preset's adapting regimes, i.e. the paper's actual comparison — are titled "Single-Timescale Adaptation" and "Multiple-Timescale Adaptation", because that is the claim being made rather than how it is implemented. That those words could be restored after the rename, in one file, without touching a preset or a saved run, is the point of keying titles by **name** instead of carrying one inside each condition. It also keeps the **pre-rename names as legacy keys**, so figures regenerated from older run directories still get sensible panel titles. Two other maps key on condition names and must gain any new one: `manuscript_style` (colours *and* short labels) and `load_and_plot_lle_by_stim_period`, which now delegates its titles here rather than carrying a private copy.
- **`src/presets/analysis_run_config.m`** — *how much compute*. `analysis_run_config(analysis, run_mode, preset_defaults)` returns `n_levels`, `n_reps`, and a `cfg.model` struct of timing settings (`ode_solver`, `fs`, `T_range`, and `lya_T_interval` only when it should be set).

  **`src/presets/run_mode_names.m` is the ONE list of run modes** — `essential` (since 2026-11-12, FD-023), `fast`, `fastmedium` (since 2026-11-14, FD-028: between the two, sized so `mu7chain_AC_run('fastmedium')` takes about 19 h on 12 workers; block C 9 x 9 levels x 2 networks, 846 jobs; block A about 4 h 15; each stage's table says its size and estimate), `medium`, `medium2`, `production` — and every stage validates against it. **How big is the mode; WHICH STAGES run is a separate knob**, `cfg.stages` and `cfg.sweeps` in a bundle config, resolved by `paper_stage_plan` against `paper_stage_names` before any compute (a bundle that names none runs everything, as before). `essential` is 4 levels x 2 reps in the 1-D sweeps, a 32-point joint sample, 3 memory-capacity trials, and `fast`'s sizes elsewhere; `mu7chain_config('essential')` selects the stages behind figures 2 to 4 and draws the four-condition set only, and `mu7chain_run(run_mode)` is a function. There used to be four separate lists: `analysis_run_config` accepted five modes while `run_memory_capacity`, `run_memory_capacity_example` and `run_eig_heatmap` each had a private switch accepting three. A mode valid for the sweeps was therefore invalid downstream, and since `run_all_paper_analyses` wraps each stage, that showed up as stages producing nothing *after* the sweeps had already run. On 2026-09-03 `single_multi_TS` did exactly that at `'fast2'`: three stages died, two figures failed on missing data, and `fig_memory_capacity` fell back to a twelve-day-old `.mat` and reported **success**. `'fast2'` was removed (it was `'fast'` with more reps and a longer window on two of three sweeps); `medium2` now collapses to `medium` in the stages that have no sweep dimension for it to affect. `run_all_paper_analyses` **pre-flights the mode before any compute**, and `test_run_modes` asserts every stage names the canonical list.

  **The two knobs are no longer fully orthogonal, and this is where they meet.** Every cell names *two* integrators — deterministic (`'rk4'` for fast/medium/medium2, `'ode45'` for production) and stochastic (`'sra1'` everywhere) — and the **preset** picks between them: `sigma_u_noise > 0` selects the stochastic one. That is why the third argument exists, and why the three sub-scripts resolve `preset_defaults` *before* calling this. Selecting here is what leaves everything else intact: `merge_struct` precedence is unchanged (`cfg.model` still wins), `ode_solver` stays banned from presets, and a σ = 0 preset is bit-identical to before the mechanism existed. `cfg.sde_solver` / `cfg.is_stochastic` live at the top level of `cfg`, never inside `cfg.model` — only `cfg.model` is merged into `model_defaults`, and neither is a model property. Note a stochastic `production` run is fixed-step and so does **not** carry `ode45`'s adaptive tolerance: there is no adaptive SDE solver, because step-size control is meaningless once increments are tied to the step.

`resolve_run_context` combines them with `merge_struct(preset_defaults, cfg.model)` — **preset first**, so `run_mode` keeps final say over its own knobs, and so a whole-struct assignment cannot clobber them. That call lives in exactly one place now; it used to be copy-pasted into each of the three sub-scripts. `run_all_analyses` takes `preset_name` as its first argument and records it, with the model class, in `run_manifest`.

### Master-orchestrator conventions

`run_all_analyses` passes one **`ctx` struct** to each sub-analysis, built by
`resolve_run_context(analysis, 'preset_name', …, 'run_mode', …, 'output_dir', …, 'save_figs', …)`.
Its fields:

- `output_dir` — the shared run directory. Empty means "let `ParamSpaceAnalysis2` create its own dated folder", which is what a standalone run wants.

**The invariant that generalizes: an analysis function defaults its output into `data/`, never next to its own `.m`.** Standalone runs are supported and useful — that is how one stage gets regenerated without a 3-hour sweep — but where they *land* matters. `run_all_analyses`, `run_memory_capacity`, `run_dc_lle_analysis` and `ParamSpaceAnalysis2` all obey this. `run_eig_heatmap` and `run_memory_capacity_example` did not (they defaulted to `this_dir`, being inside figure folders), and the result was a real bug: each dropped a `.mat` beside its `.m`, the matching figure read only that path, and on 2026-08-26 two figures plotted four-day-old data while the other sixteen used the run they were handed — with every provenance file claiming the same commit. **The smell is `this_dir` in an *output* path**; `this_dir` for locating a sibling *asset* is fine. On the reading side, resolve data with `src/figures/helpers/resolve_data_file.m`.

  **A FIGURE READS ONE RUN DIRECTORY, OR ERRORS. There is no fallback.** `resolve_data_file(explicit, run_dir, searched, pattern, hint)` takes `run_dir` as its own argument, requires it to be non-empty and to exist, and **enforces that every search directory lies inside it** — so the fallback cannot be reintroduced by a later edit.

  It used to search the run directory and *then* `data/<stage>/`, which is the same 2026-08-26 bug one step further out, and it duly recurred: on 2026-09-03 a `single_multi_TS` run lost its `memory_capacity` stage to an unsupported run mode, so `fig_memory_capacity` fell through to `data/memory_capacity/`, plotted a `.mat` from 2026-08-22 — a different network — and reported **success** with three files written. The manifest recorded nothing wrong. (The tier also held exactly one file in the entire repo, the stale one; `data/mc_example`, `data/dc_lle` and the `paper_ready/` subfolder never existed at all.)

  **Removing it cost no capability**, which is why it is a deletion rather than a warning: `<root>/data/memory_capacity` is just `<run_dir>/memory_capacity` with `run_dir = <root>/data`. So a standalone analysis is still plottable — by *saying so*:

  ```matlab
  fig_memory_capacity('run_dir', fullfile(project_root, 'data'))   % standalone output
  fig_memory_capacity('mat_file', '/path/to/one_results.mat')      % one specific file
  ```

  Same directory as before; the difference is that the caller chose it. `test_resolve_data_file` asserts a run whose stage produced nothing errors rather than borrowing a neighbour's, that an empty `run_dir` errors (it previously searched a *relative* path against the cwd — `fullfile('', 'x')` is `'x'`, so the old "drop empty entries" guard never fired), and that an outside search directory is refused.

  Related but **not** the same pattern, and deliberately left alone: `resolve_run_dir` picks the newest run matching a preset when `cfg.run_dir` is empty, and `check_sensitivity_sim` finds the newest sensitivity run when `psa_dir` is empty. Both are single-tier, both print or error rather than falling back, and both search *because no run was named* — never *outside a run they were handed*. `fig_sfa_EOC_allStd` and `fig_dc_lle` pick the newest of several stage folders **inside** one run, which is also fine.
- `save_figs` — a **logical**. (The old `master_save_figs` had a third value, `'follow_scripts_save_figs'`, meaning "let each sub-script use its own local flag". There are no local flags any more, so it had nothing left to mean.)
- `model_class` + `conditions` + `preset_defaults` — all three from **one** `srnn_param_preset` call, which is what stops a Pairs preset being swept with `SRNNModel2`-shaped conditions.
- `integer_params` — `{'n','indegree'}`, not the class default (which lists `SRNNModel2`'s adaptation counts, meaningless on Pairs).
- `f_param` — `'f'` on `SRNNModel2`, `'f_E'` on `SRNNCellTypePairs`. The fraction-excitatory axis is a scalar property on one and a scalar *alias* onto a `1 x C` row on the other. Note `plot`'s `color_by` must be given explicitly for Pairs, because its default `'f'` is a row there and breaks the histogram colouring.
- `cfg` / `model_defaults` — `analysis_run_config` output and `merge_struct(preset_defaults, cfg.model)`.

**Why this replaced the `master_*` variables.** The sub-scripts used to read
`master_output_dir` / `master_save_figs` / `master_model_overrides` /
`master_model_class` / `master_conditions` / `run_mode` / `save_figs` out of
whatever workspace called them, via `exist(...,'var')` — 37 such sites. You could
not tell what a sub-script needed without grepping; a variable left behind by one
run silently applied to the next (`run_overnight_queue.m` then existed *only* to
scrub them, as its own header admitted — it has since been rewritten as a proper
function taking a queue of `paper_config`-shaped cfg structs or config-function
handles, running **both** entry points per entry with a pre-flight that fails on a
bad mode, a bad preset or a non-empty `run_dir` before any compute, and is live); and the
sub-scripts had to skip their own
`clear`/`clc` when `master_output_dir` was set, leaking "am I being orchestrated?"
into their cleanup logic. All three problems are properties of shared mutable
scope, and all three vanish with arguments.

Preserve this pattern when adding new analysis functions: take a `ctx` (or plain
named arguments), return your output directory, and read nothing from the caller.

### `src/` layout

- `model/` — the three classes (`SRNNModel2`, `SRNNCellTypePairs`, `SRNN_ESN_reservoir`) and everything that defines what a network *is*:
  - `stimulus/` — `dc_staircase_stimulus.m`, `generate_paired_pulse_input.m`. These were `src/stimulus/` and `src/generate_stimulus/`, two folders holding one file each for the same job, merged 2026-09-02.
  - `integrators/` — `ode_rk4.m`, `sde_fixed_step.m`, and **the solver registry both model classes share**: `solver_names`, `deterministic_solver_names`, `stochastic_solver_names`, `resolve_solver`, `check_ode_solver`, `check_noise_settings`. These were statics duplicated verbatim on both classes (identical bodies, only the error identifier differing), and `check_noise_settings` existed on `SRNNModel2` alone — which `SRNNCellTypePairs.validate()` called, so **every Pairs model in the repo depended on `SRNNModel2` existing**. Each raising function takes an `err_id_prefix` so a class still raises its own identifier; note `SRNNModel2` passes `'SRNNModel'`, not its own name, a pre-existing inconsistency `test_ode_solver_name` asserts. That test now checks neither class *re*defines the registry, so a copy cannot creep back.
  - `jacobian/` — `compute_Jacobian_fast.m`, `compute_Jacobian_at_indices.m`, `compute_J_eff.m` (called directly by example scripts; `SRNNModel2` also carries internalized equivalents). The standalone `algorithms/Lyapunov/` files and `algorithms/info/mutual_info_SISO.m` were removed (internalized / unused).
  - `connectivity/` — **`RMTBlocks.m`** is the generator all three model classes now use. It extends Harris (2023) to full D×D block statistics indexed **(postsynaptic, presynaptic)**, so `mu_EE` can differ from `mu_IE`, and it supplies the bulk radius `R` and the outlier eigenvalues `lambda_O`. `RMTMatrix.m` remains as a **frozen reference implementation**: no source calls it, but `test_RMTBlocks_equivalence` asserts `RMTBlocks` reproduces it bit-for-bit in the `SRNNModel2` configuration, and that test *skips silently* if the class is absent — so deleting it would downgrade a test rather than fail one. Note `RMTBlocks` returns a **dense** matrix; the CellTypes classes re-sparsify after assembly.

  `RMTCellTypes.m` was **deleted 2026-09-02**. CLAUDE.md previously said it was "no longer used by the model classes", which was wrong: `SRNNCellTypePairs` called its `allocate_counts` and `make_type_indices` statics, and `allocate_counts` partitioned `(n, f)` by **largest remainder** where `RMTBlocks` uses **cumulative rounding**. Two algorithms for one partition, and the model indexed its entire state vector by one while `W` was built from the other. They agree for every `C = 2` model — which is why no preset was ever affected — and disagree for ~22% of `C >= 3` draws, where the model applied type-*q* parameters to a neuron whose outgoing synapses `W` had built as type-*q'*: a silent Dale's-law violation. `get.n_per_type` now uses cumulative rounding inline, so there is one algorithm. **If you touch it, it must stay the same function of `(n, f)` that `RMTBlocks.get.n_per_type` is** — `scripts/tests/test_celltype_partition.m` enforces that by reading the partition back out of `W`'s column signs at sizes chosen to hit the divergence.
  - **The nonlinearities are statics on the model classes**, not a folder. `src/model/nonlinearities/` was **deleted 2026-09-02**: it held `piecewiseSigmoid`, `tanhActivation` and their derivatives with **zero callers**, and had already **drifted** — the standalone copies lacked the `~isscalar(c)` branch both classes carry, so they would have silently mishandled a per-neuron `S_c` rather than erroring. The nonlinearity belongs to the class surface anyway: it is selected by name, parameterised by `S_a`/`S_c` properties, and that per-neuron branch makes it a method over model state.

    Select one with `activation` (see "Conventions" below), not by building a handle. The **default** is `'logistic'` = `logisticSigmoid(x, S_c)` = `1/(1+exp(-4*(x-c)))` (centred at `S_c = 0.4`, range (0,1), unit slope at centre) — chosen for more robust near-edge-of-chaos stability; `'piecewise'` (`S_a = 0.9`) and `'tanh'` are the alternatives. Each model class carries its **own copy** of these statics, so a fix to one is not a fix to the other. Reach for `SRNNCellTypePairs`'s when a figure needs the curve directly (`fig_FI_curve` does).
- `presets/` — the two orthogonal knobs, together: `srnn_param_preset` (*which network*, and *which adaptation regimes*) and `analysis_run_config` (*how much compute*), plus `validate_preset_conditions`, `full_adaptation_condition`, `srnn_condition_titles`, `run_mode_names` and `resolve_run_context`. See "Parameter presets vs. run modes" above. (`srnn_adaptation_conditions` was deleted 2026-09-03; presets state their own conditions.)
- `analysis/` — `ParamSpaceAnalysis2` plus everything that *runs* a sweep: the orchestrator `run_all_analyses` and its three sub-analyses (all functions taking `ctx`), `run_memory_capacity`, `run_eig_heatmap`, `run_memory_capacity_example`, and the standalone tools `run_dc_lle_analysis`, `check_sensitivity_sim`, `run_overnight_queue`. `mu_block_from_preset` is here too — it decides the mu sweep ranges and is shared by the 1-D and grid sweeps so they cannot drift apart.

  `run_eig_heatmap` and `run_memory_capacity_example` used to sit inside the figure folders whose data they produce, and defaulted to writing their `.mat` next to their own `.m` — which is exactly how two figures came to read four-day-old data. They are analyses; they belong here.
- `figures/` — the `fig_*.m` functions, **flat**, plus `plot_memory_capacity`, `replot_memory_capacity`, `plot_memory_capacity_combined`. They were one folder per figure under `scripts/presentations/Stability_Manuscript/`, which earned its keep while each folder also held that figure's outputs; once those moved to `figs/`, they were 17 directories holding one file each, with `fig_energy_landscape.m` four levels deep inside another figure's tree.
  - `helpers/` — was `_common/`: `manuscript_style` (fonts, condition palette — returns values, never sets global state), `with_manuscript_defaults`, `build_from_preset`, `resolve_run_dir`, `resolve_data_file`, `write_manuscript_tables`, `fig_doc_tables`, `write_figure_manifest`, `figure_settings`, `default_out_dir`, `existing_outputs`, `panel_letters`, `sort_axes_left_to_right`. Joined by `save_figure_stable`, `apply_percent_axis`, `preset_default_values` and `mark_default_value`, which had been stranded in the replot folder — `save_figure_stable` alone is called by 18 figures, and its own header records that it ended up there only because that is where it was extracted.
  - `replot/` — the `replot_*` regenerators, `assemble_sensitivity_figure`, `combine_runs`, `combine_two_runs`.
- `plotting/` — colormaps, line/scatter helpers, time-series panel plots, `param_space_plots/` for post-hoc visualization, `plot_saving/save_some_figs_to_folder_2.m` (used by everything that writes figures). **Kept separate from `figures/` deliberately**: these are primitives `SRNNModel2.plot()` itself calls, so they belong to the model's surface, whereas `figures/` is manuscript composition on top. Merging them would make the model depend on the manuscript.
- `util/` — cross-cutting helpers with no layer of their own: `merge_struct`, `struct2namevalue`, `pool_log_hook` (the pool module itself, `pool_set`, `pool_ensure`, `pool_restart`, `pool_release`, `pool_status` and `wait_for_parpool`, is in the shared `MatlabAgenticOrg` repository since 2026-11-19; see "Parallel pools"), `capture_git_provenance`, `verify_shared_build`, `write_run_parameters_md`.

### `scripts/` — the three things a human invokes

Everything else became library code and moved into `src/` on 2026-09-02. Of the
~55 `.m` files that used to live under `scripts/`, exactly one
(`reproduce_paper_run.m`) was a script you actually run; the rest were functions
called by something else, so the `scripts` / `src` line had stopped meaning
anything.

- `setup_paths.m` — shared bootstrap, **at the repo root**, not under `scripts/` (self-locating; resolvable from a cold session with cwd at the root).
- `scripts/paper/` — the two entry points, `paper_config.m` and `reproduce_paper_run.m`. **Start here.**
- `scripts/examples/` — exploratory scripts. Nineteen of them, thirteen having moved out of `tests/` where they had accumulated; several are stale, and reviewing them is tracked follow-up work.
- `scripts/tests/` — 64 `test_*.m` verification scripts (61 until FD-016, FD-017 and FD-020 each added one), three of them the regression tiers (audited 2026-11-10, FD-001: all pass; five exploratory scripts that asserted nothing were removed), `run_all_tests.m`, plus the two `*TestAccess` helper classes, `make_preset_golden.m` (a fixture generator, not a test) and `fixtures/`. Run them from the editor or via the matlab MCP `run_matlab_file` tool.

  **`fixtures/golden_preset_outputs.mat` is force-added to git** (`*.mat` is gitignored). It freezes every `srnn_param_preset` output — 44 presets and 142 conditions as of 2026-11-11, with the two `regression_stable_steps_*` presets of the tolerance tier (42 and 136 on 2026-11-10, after the four regression presets were added; 13 and 49 when first captured), plus the retired/unknown error identifiers — first captured *before* the conditions refactor and regenerated whenever a preset is added (2026-09-04 for the two `mu8p25` presets, 2026-09-09 for `sfaEI`), and `test_preset_golden` compares against it with no exclusions. Note the unknown-name error *message* is frozen too, and it embeds the valid-preset list, so **adding a preset legitimately fails this test** until the fixture is regenerated. If that test fails, fix the code, not the fixture: `make_preset_golden` refuses to overwrite an existing one, so regenerating means deleting the `.mat` deliberately and saying in the commit message why the expected values moved.

### Figure conventions

  **Output goes to `figs/`, not into these folders.** `cfg.fig_root` (in `paper_config`) names it: set — the default `figs/paper` — means a stable directory overwritten every run; empty means `make_all_paper_figures` auto-names `figs/figures_<dt>/` so a one-off cannot clobber the paper's set. Each registry entry gets `<fig_root>/<entry name>/`, and the root carries one `manifest.md` (run_dir, preset, run mode, per-entry results) plus `git_provenance.txt`. **`figs/` is gitignored on purpose** — a regeneration is ~200 MB of `.fig`/`.svg`, and one figure already accounts for 555 MB of this repo's history.

  Per-figure `README_*.txt` and per-figure `git_provenance.txt` are **gone** (2026-09-01) — 17 and 16 copies respectively, replaced by the one manifest. Do not reintroduce them.

  The per-entry subdirectory is load-bearing, not tidiness: `save_figure_stable` deletes `<out_dir>/<fig_tag>*` before saving, and `Fig_single_neuron_SFA_STD` is a strict *prefix* of `Fig_single_neuron_SFA_STD_STF`. Sharing a directory, the first tag's save destroys the second's outputs.

  **Every figure has the same signature**, so the master can loop over them:

  ```matlab
  function out = fig_whatever(cfg)   % cfg.run_dir/out_dir/preset_name/save/visible
  % out.figs / out.files / out.source
  ```

  Added 2026-09-14: `fig_STD_strength_matching`, `fig_local_vs_finite_lle`, `fig_lle_vs_rate`, `fig_eig_heatmap_imbalance`, and the `fig_example_timeseries` composite (built on `plot_local_and_finite_lle` and `SRNNCellTypePairs.routes_identical`); `paper_config` defaults to the unmatched sfaEI paper network again (TR, 2026-09-14: the STD matching stays out of the manuscript for now; `sfaEI_fast_config` is the bundle with every new analysis, memory capacity noise-free on `sra1` via `cfg.mc_ode_solver`, and no matching figure).

  **Figure polish and the mu = 5 bundle (TR, 2026-09-14 evening).** `sfaEI_mu5_fast_config` / `_run` was the bundle of that day (superseded 2026-09-15 by `sfaEI_mu7_fast_config` / `_run`: `mu_tilde_relative` 7, the four mu sweeps AND `level_of_chaos` ("All Weights") spanning -75 % to +75 % of the preset in the 1-D sweeps and the joint grid, fast sensitivity 5 levels x 5 reps, route labels pre -> post so mu_EI reads I->E, Okabe-Ito blue for the multi-timescale regime and a 20 %-darker orange for the single-timescale one, and statistics moved off the panels into each figure's `_table.md`; the mu5 files stay for reproducibility): three stand-alone-plus-chained presets ending in `_mu5` (`mu_tilde_relative` 5 on every route, `tau_a_spread` 0.25, no external input; a `noise0` twin for memory capacity and a `steps5s` twin for `run_local_lyapunov`). The noStim mu8p25 bundle it replaced was deleted (its presets chained across bundles). Global changes made with it: the four mu sweep axes span **-50 % to +50 %** of the preset (`mu_block_from_preset` factors `[0.5 1.5]`; earlier runs used 0.25x-3x and cannot be pooled); the joint `param_space` sample is **at least 128 points in every mode**; `plot_sensitivity` and `fig_sfa_EOC_allStd` **drop** values outside their histogram range instead of folding them into overflow rows, and `fig_sensitivity_medians` clips at the registry `median_ylim`; `fig_example_timeseries` shows 25 E + 25 I neurons with the per-neuron `(c/K) sum a`; `fig_adaptation_methods` runs `single_neuron_dualStd` noise-free from t = -15 s; the eig heatmaps are grayscale on white; `fig_introductory_concepts` is one figure (`Fig_Intro_Concepts`); `fig_local_vs_finite_lle` keeps only its top row; `fig_transient_amplification` saves two figures; `run_memory_capacity_example` simulates a 75-s test window at fast so the 60-s reconstruction is full; `fig_energy_landscape` and `fig_EI_param_space` are no longer registered (functions kept).

  **No figure calls `close all force`.** It is correct standalone — `replot_*` saves *all* open figures — but in a batch it destroys the previous entry's output before it can be verified. `make_all_paper_figures` closes each entry's returned handles once that entry has been checked, which also stops earlier figures polluting the `replot_*` prep folders.

  **Never `set(0, 'Default…')` without restoring.** Root defaults are process-global; a plotter that sets `DefaultTextInterpreter = 'none'` and does not restore it breaks the `\lambda_1` and `\mu_{EE}` labels in every figure drawn afterwards *in that session*. This actually happened. Use `with_graphics_defaults` (`src/plotting/`), which returns an `onCleanup`, or better, pass style per-object from `manuscript_style`.
**Memory capacity** was `scripts/memory_capacity/` and is now split by layer like everything else: `run_memory_capacity(cfg)` (the paired-trial ensemble, a function with its own `mc_run_config` local cost table) → `src/analysis/`; `plot_memory_capacity` and `replot_memory_capacity` → `src/figures/`; `example_memory_capacity.m` → `scripts/examples/`; `test_sample_hold_mc.m` → `scripts/tests/`.

`SRNN_ESN_reservoir` subclasses **`SRNNCellTypePairs`** (re-parented 2026-09-02, commit `7966fc7`), so the paper pipeline is now **single-class** — `mc_esn` was the last `SRNNModel2` preset in it and is deleted; `mc_pairs_dualStd` replaces it. Three consequences worth knowing:

- **The `'synaptic'` readout takes one route, and checks first.** Depression is per *route* on Pairs, so `theta_j^{q→s} = r_j ∏b ∏g` differs by target and "the synaptic output of neuron *j*" need not exist. `SRNN_ESN_reservoir.assert_route_redundancy` requires, **per presynaptic type**, that all of that type's outgoing routes carry identical STD *and* STF, then reads route 1. That is exact, not an approximation: identical routes integrate the same ODE from `b = 1` driven by the same `r_j`, so the trajectories are bit-identical. Per *presynaptic type* rather than globally, because neuron *j* of type *q* only has routes `q→*`; "E→\* depressed, I→\* not" is well defined and is accepted. `readout_signal = 'rate'` is the escape hatch for a preset with genuinely per-route synapses. Enforced by `scripts/tests/test_esn_route_redundancy.m`, which also asserts the bit-identity numerically.
- **`mc_run_config` selects its integrator** the way `analysis_run_config` does — `det_solver` at `sigma_u_noise = 0`, `sde_solver` above it — plus an explicit `'ode_solver'` override on both entry points. The override exists because `'sra1'` is legal at σ = 0 (`sde_fixed_step` treats an absent noise tensor as zero) and naming it is the only way to make an MC run use the same integrator as the sweeps with noise off. It previously hardcoded `'rk4'`, which meant a noisy preset could not run MC at all.
- **There is a lean memory-capacity path** (2026-11-12 night):
  `SRNN_ESN_reservoir.run_memory_capacity_lean` integrates the task
  segment by segment and keeps only the readout column of each hold, so
  no state trajectory is held (0.04 GB against 17 GB per trial at
  n = 500). Same protocol (`mc_protocol`, the one statement of the
  durations) and the same scoring code; R² and total memory capacity are
  identical to the existing path (`test_mc_lean_path`).
  `run_mc_gain_sweep` always uses it. `run_memory_capacity` and
  `run_memory_capacity_example` take `lean` (default false; `cfg.mc_lean`
  in a bundle), so the bundle's stage is unchanged until Tom switches it.
- **MC runs save snake_case condition keys**, like every other run directory, with display text from `srnn_condition_titles` via `src/figures/helpers/mc_display_names.m`. Unknown keys pass through unchanged so pre-2026-09-02 runs still plot.
**Deleted 2026-09-02**, recoverable from git history:

- `scripts/EI_balance/` — swept `f` over 0.4–0.6 under 4 conditions on `SRNNModel2`. Superseded twice over: `run_sensitivity_analysis` sweeps `f_E` over 0.2–0.8 with reps and `run_param_space_analysis` carries it as a grid axis, both under 7 conditions on `SRNNCellTypePairs`, and `fig_EI_param_space` / `fig_EI_weights_param_space` plot the result. Note the replacement is two-part — those figures plot, the pipeline sweeps.
- `scripts/sine_stim/`, `scripts/paired_pulse/` — **broken, not merely stale**: they called `SRNN_reservoir` and `SRNN_reservoir_DDE`, removed in the earlier cleanup.
- `scripts/presentations/{OCNS, STF, Angel_ESN_example}/` — one stray PNG each; the note from the last moved to `docs/notes/ENS_stretch.md`.
- The **602 MB** of figure outputs under `Stability_Manuscript/` (124 tracked files), now that `figs/` holds them. `doc_equations_table/` went with them — it is generated into `figs/paper/doc_tables/`. The hand-drawn reservoir diagram was *not* output and moved to `docs/diagrams/reservoir_diagram/`.

**Path convention:** scripts do not assume they sit at any particular depth under `scripts/`. Derive the project root as `project_root = fileparts(which('setup_paths'))` (depth-independent) rather than with a fixed-depth `fileparts(mfilename)` chain. Scripts that need their *own* folder (to locate a sibling data file or write a figure next to themselves) still use `this_dir = fileparts(mfilename('fullpath'))` — that is a data path, not a path bootstrap, and is fine to keep.

When working on the current pipeline, default to `SRNNCellTypePairs` + `ParamSpaceAnalysis2` (`SRNNModel2` is defunct since 2026-11-14 and gets no new support).

## Data conventions

- Output `.mat` files, figures (`.fig`/`.png`/`.pdf`/`.svg`) and the `.venv` are all gitignored — do not commit them. The `data/`, `figs/`, and `results_DDE/` output directories are now gitignored wholesale (added in the `refactor` cleanup), so their per-run `.m`/`.txt`/`.csv` contents stay out of git too.
- Each analysis writes `psa_object.mat` plus per-condition result `.mat` files and copies the launching script into the output dir for reproducibility (via `copyfile([mfilename('fullpath') '.m'], psa.output_dir)`).
- `data/` already contains historical run dirs (`data/param_space/`, `data/sensitivity/`, `data/sensitivity_tau_timescales_*`, `data/memory_capacity/`); leave these alone unless asked.

## Conventions worth knowing

- All scripts assume current MATLAB has the Parallel Computing Toolbox; set `psa.use_parallel = false` for serial debug runs.
- **The integrator is chosen by name**, exactly like `activation`: `ode_solver` is `'ode45'` (default) | `'ode15s'` | `'rk4'` | `'euler'` | `'heun'` | `'sra1'`. Passing a function handle raises `SRNNModel:RenamedProperty` naming the string that replaces it (`@ode_rk4` → `'rk4'`). Storing a name rather than a handle is what lets the choice sit in `resolved_defaults` as comparable data, be carried by a preset, and be validated against a known list. Both model classes route their trajectory through an `integrate()` helper — `SRNN_ESN_reservoir` (a `SRNNCellTypePairs` subclass) does **not** go through `run()` (it has its own `run_reservoir_esn`), so `integrate()` is what keeps it from silently missing integrator work.
- **Additive Wiener noise on `x`** — the model can be run as an SDE: `dx_i = (…)/tau_d dt + sigma_u_noise/tau_d dW_i`. `sigma_u_noise` is **input-referred** (same units as `u`, so comparable to `intrinsic_drive` and the stimulus amplitude); the Dependent read-only `sigma_x_raw = sigma_u_noise/tau_d` is what the integrator multiplies `dW` by, and `x_noise_std = sigma_u_noise/sqrt(2·tau_d)` is the nominal stationary std of `x`. Noise enters **only** `x`, which keeps the diffusion constant — that is what makes Itô = Stratonovich, kills the Milstein term, leaves the QR variational equation untouched, and makes the noise cancel in Benettin's trajectory difference (both trajectories share one path), so the LLE stays measurable at any noise level. `sigma_u_noise > 0` **requires** `'euler'`, `'heun'` or `'sra1'`; `'rk4'` stays deterministic so σ = 0 work is bit-identical to earlier runs. `ParamSpaceAnalysis2.run()` pre-flights a swept σ against the integrator before creating the output directory.
- **Prefer `'sra1'`** (Rößler SRA1): it costs the same two drift evaluations per step as `'heun'` but is strong order 1.5 rather than 1.0 — measured ~85× more accurate at the same step size. `src/model/integrators/sde_fixed_step.m` implements all three schemes in one file so the absolute-time noise indexing (`i0 = round((tspan(1) − t0)·fs) + 1`) is written once; that indexing is what lets Benettin re-integrate a segment against exactly the increments the original run used. The noise tensor is generated at the top of `run()` from `noise_seed` (empty → `rng_seeds(1) + 224737`), kept alive through `compute_lyapunov`, then cleared — it is ~96 MB at `n=300, T=50 s, fs=400` and is never saved because it is regenerable.
- **The QR Lyapunov method always integrates its variational equation with `ode45`**, whatever `ode_solver` says. It uses a 2-point span, which the fixed-step solvers reject (`ode_rk4.m:21`), so QR previously only worked with `ode45` at all; the variational equation is deterministic and independent of how the fiducial trajectory was produced. Benettin, by contrast, deliberately uses the **same** integrator as the trajectory, so discretisation error is common to the fiducial and perturbed runs and cancels in their difference.
- **`lya_method = 'topk'` is the K largest exponents by the discrete QR method** (`lya_K`, default 10; 0 = N), in the shared core `src/model/lyapunov/lyapunov_topk.m` that both classes call with their own Jacobian. It propagates an N x K basis by fixed-step Heun along the **stored** fiducial states, re-orthonormalises every `lya_dt` with an economy QR (diag(R) forced positive), and honours the window and warmup like the other two. On `SRNNCellTypePairs` the product J·Y is **matrix-free** (`jacobian_times`, passed as `opts.jac_times`): assembling the sparse Jacobian cost ~16 ms per step at N = 4000 against 0.3-3 ms for the product, so the class applies the blocks directly. **`jacobian_times` must equal `compute_Jacobian_fast * Y` to round-off; any change to `compute_Jacobian_fast` or `dynamics_fast` must be mirrored there and `test_jacobian_times` rerun.** `SRNNModel2` passes no `jac_times` and uses the assembled fallback. It also returns `h_KS`, `n_positive`, `D_KY` (+ `D_KY_resolved`), the conditioning `cond_max` and `Q_final`. `'qr'` stays the ode45 full-spectrum reference; `'topk'` at K = N is ~35x faster and verified against it and against Liouville (sum of exponents = mean trace J) in `test_lyapunov_topk`. Spectra **nest** across K on the unsorted columns. Do not compare individual exponents between methods on a **stable** net: its slow band is nearly degenerate and finite-time exponents there depend on the initial basis (`docs/notes/Lyapunov_estimation_methods.md`).
- **The sweeps use `'topk'`, and every job stores the spectrum-derived measures** (TR, 2026-09-12). `analysis_run_config` sets `lya_method = 'topk'`, `lya_K = 15`, `lya_K_auto = true`, `lya_K_max = 60`, `lya_dt = 0.05` for every analysis and mode; a config wanting the Benettin comparison sets `cfg.model.lya_method = 'benettin'` after calling it (same seeds, same networks, only the estimator differs; `same_config` refuses to pool the two). `lya_K_auto` doubles K on the stored trajectory while the Kaplan-Yorke dimension is unresolved, up to `lya_K_max`; the retry nests exactly. **`SRNNCellTypePairs.lya_summary()` is the one definition of the per-run scalars** (λ1, gap, n₊, h_KS in bit/s, D_KY + resolved flag, K used, conditioning, λ1 drift, the transient-divergence scalars from the leading direction's local rates, the leading vector's x/SFA/STD/STF fractions) and `ParamSpaceAnalysis2.run_single_job` copies all of them into every result, NaN where a method cannot supply one (`lya_summary_fields` is the list). **`src/presets/sweep_metrics.m` is the one registry of measures the figures plot**: label, ranges, zero line, figure-tag stem, and `in_sheets` (lle, r, hks, dky get their own sensitivity / medians / param-space / E:I sheets, tags `Fig_..._<stem>`). Add a measure there, not in a figure. `write_run_parameters_md` prints a Lyapunov-quality table per sweep and condition (share with D_KY resolved, share with n₊ at K, K used, worst conditioning, median drift). Two further stages: `run_eig_heatmap` records the **numerical abscissa** max eig((J+Jᵀ)/2) beside the spectral abscissa at every sampled state (`fig_transient_amplification`), and `run_lyapunov_spectrum` + `fig_lyapunov_spectrum` give the spectrum's shape per regime, noise on and off, at K = 50/200/300 by mode.
- **The transient-gain stage measures amplification with adaptation FROZEN vs ACTIVE** (TR, 2026-09-13). `run_transient_gain` + `fig_transient_gain` + `fig_transient_gain_excursions`, registered after `lyapunov_spectrum`. The measure is the x-in / x-out gain G(t) = ‖P_x Φ(t) P_xᵀ‖₂ of the tangent flow (perturb only dendritic states, measure only dendritic states: invariant to how a, b, g are scaled, no stability assumption), from `SRNNCellTypePairs.transient_gain`, which propagates the n dendritic unit vectors with `lyapunov_topk`'s Heun step and **no re-orthonormalisation**. Three propagators per sampled state: `frozen_x` (dense J_xx fixed at the state, the conventional rate-network picture), `frozen_full` (the full J fixed, via `jacobian_times` with a constant state) and `active` (J(S(t)) along the stored trajectory); the first gap is adaptation's dynamic feedback, the second nonstationarity. From the same n × n block it also reads the noise-average gain ‖·‖_F/√n, the gain along the E/I difference and sum modes and along the leading Lyapunov direction (`leading_direction_at`, a K = 1 propagation to the sample), and the peak's optimal input direction. Two sampling rules: regular states, and excursion onsets / quiet midpoints of the leading local rate (`excursion_samples`), for the intermittency question. Do not expect the frozen propagators to bound the active one: on small nets the active gain came out **larger** (state drift through regions of stronger local expansion); see the 2026-09-13 commit messages and `docs/notes/Non_normal_amplification.md` §6.
- **The tau sweep moves both cell types** (2026-09-14). `tau_a_EI` is a Dependent alias on `SRNNCellTypePairs` whose setter writes one ladder into every `tau_a{q}` and whose getter asserts the ladders are equal (`TauAMismatch`); `tau_a_E` still moves type 1 only. `run_tau_sensitivity_analysis` picks the axis from the condition -- `tau_a_EI` when >= 2 types carry identical non-empty ladders, else `tau_a_E` -- and writes `tau_levels.md` / `tau_levels.mat` (the resolved E and I ladders per level) as the manifest that both types were swept. `fig_sfa_EOC_allStd` reads whichever axis the run used. `test_tau_a_EI_alias`.
- **The numerics stage is a gate, not a report** (2026-09-14). Five checks per condition: A noise-free reshoot order, B noisy strong order, L Benettin ode45 vs SRA1, C Benettin vs QR vs top-K on the reduced network, J analytic Jacobian vs central finite differences (`SRNNCellTypePairs.finite_difference_jacobian`, kink rows excluded). The acceptance thresholds were fixed in code on 2026-09-14 before any run and are saved in `settings.acceptance`; the `verdict` (value / threshold / pass per check) is saved in the .mat and written to `numerics_verdict.md` with a PASS/FAIL line per manuscript claim. Fast windows fail L and C by design; judge on medium or production.
- **`run_eig_heatmap` samples imbalance examples** (2026-09-14). `cfg.examples` (default `mu_EE_relative` x 0.5 / 1 / 1.5, all conditions on the same seeds) stores per example and condition the pooled eigenvalues, top-K lambda_1, **mean rate** and the realised E:I weight balance B_E; the legacy top-level variables are the reference example, so `fig_eig_heatmap` and `fig_transient_amplification` read as before. `fig_eig_heatmap_imbalance` is the rows-by-columns sheet. `test_eig_heatmap_stage`.

- **The Ritz overlay is opt-in, and its points are not eigenvalues** (FD-033, 2026-11-19). `lyapunov_topk` with `opts.H_idx` returns, at chosen stored states, the Jacobian projected on the tracked subspace, `H_t` = Q'JQ (Gram-Schmidt column order, not the sorted order of the exponents) and `H_gram_t` = (JQ)'(JQ); every other output is identical with the option on or off. `SRNNCellTypePairs.projected_jacobian` is the stages' door to it (a pass of its own; `opts.state_scale` measures the tangent space in other units by wrapping the `jacobian_times` handle, and `state_type_scales` gives one scale per kind of variable). `run_eig_heatmap('ritz_K', K)` makes the pass at the sampled states, raw and `type_sd`, and is off by default (the .mat is then what it was); `fig_eig_heatmap('ritz_overlay', true)` draws the eigenvalues of H over the density (`ritz_style` 'density' by default, `ritz_inset`, `ritz_k`, `ritz_scaling`), under its own tag with a `_table.md` that carries the counts, the diagnostics and a caption paragraph, and nothing but the drawing on the panels; `fig_main3_stability` / `fig_grouped_main` pass it to the composite Figure 3; `fig_ritz_by_state` is the per-state diagnostic. No bundle turns it on: `with_ritz_overlay(cfg)` does for one config. **How to read it** (`ritz_diagnostics`): the tracked subspace is carried by the dynamics and is far from invariant under the instantaneous Jacobian (residual 0.5 to 0.9 on the 500-neuron networks), so a Ritz value is an instantaneous rate of the tracked directions, a point of the numerical range, not an approximate eigenvalue; points right of zero are not instabilities and depend on the norm (on the chained MTS network 11.5% of raw points, 0.4% of `type_sd` points); in a stable adapting network the top-K subspace lies in the slow adaptation band and its edge is not fixed by any affordable warm-up, so the distribution is reproducible and single points are not. `test_lyapunov_topk_ritz` (linear systems with known answers, including a rotating non-normal one) and `test_eig_heatmap_stage`.

- **Both Lyapunov methods honour `lya_T_interval`**: they accumulate over `[max(0, lya_T_interval(1)), lya_T_interval(2)]`. (Before the `SDE` branch, `SRNNModel2`'s Benettin and both QR paths ignored `lya_T_interval(1)` and accumulated from `t = 0`.) `lya_warmup` (default 5 s) is how long they iterate *before* that window without accumulating, so the perturbation or QR basis can align first; a warmup reaching before `T_range(1)` is clamped to the available data with a warning. **Too little warmup silently biases the exponent** — on the `test_benettin_vs_qr` network, 2 s puts Benettin 5% and QR 120% off their plateau, and both need ~10 s. QR needs more warmup than Benettin because convergence tracks physical time, not renormalisation count. `lya_dt` is likewise a property now; empty means the per-method default (0.02 Benettin, 0.1 QR).
- The nonlinearity is chosen **by name**, not by passing handles: `activation` is `'logistic'` (default) | `'piecewise'` | `'tanh'`, parameterised by `S_a` (piecewise only) and `S_c` (piecewise and logistic; `'tanh'` uses neither). `activation_function` / `activation_function_derivative` are **Dependent, read-only** — read them freely (the QR Lyapunov method needs the derivative), but set `activation`. Assigning a handle raises `SRNNModel:RenamedProperty`. For a nonlinearity outside the three, set `activation_custom = {fn, dfn}`, which overrides the name. Keeping this as data is what stops `S_a`/`S_c` from silently disagreeing with the function actually in use, and lets a preset express the nonlinearity without handles.
- **The setpoint `S_c` can be per-neuron.** Set a mean and/or a standard deviation per population and `build()` draws `S_c_i = mu + sigma·randn` into the read-only `S_c_vec` (`n x 1`); leave them alone and every neuron shares the scalar `S_c`, which is the bit-identical default. The knobs follow each class's own convention: `mu_S_c_E` / `sigma_S_c_E` / `mu_S_c_I` / `sigma_S_c_I` (scalars, hence usable as PSA grid axes) on `SRNNModel2`, and `1 x C` `mu_S_c` / `sigma_S_c` rows on `SRNNCellTypePairs`. An empty `mu` falls back to `S_c`, so `sigma` alone means "spread around the shared centre". `S_c_seed` pins the draw; left empty it is derived from `rng_seeds(1)` (offset well away from the stream that builds `W`), so a reps sweep varies the setpoints too. The draw saves and restores the RNG state, so `W`, the stimulus and `x0` are unaffected either way. Two consequences: `'tanh'` and `activation_custom` have no centre to vary and **error** rather than silently ignoring the request, and in heterogeneous mode the `activation_function` handle is **only valid for length-`n` input** (`c` lines up with `x` elementwise) — evaluate φ on a plotting grid only for a homogeneous model.
- **The SFA ladder can be per-neuron too** (`SRNNCellTypePairs` only). `tau_a_spread` (`1 x C`, dimensionless, default zeros) is a log-normal spread applied to the two **ends** of each type's `tau_a` ladder, with the interior rungs following in log space at the nominal's own position — for a `log_ladder` nominal that is "jitter the endpoints and re-run logspace". `build()` draws it (seed `tau_a_seed`, default derived from `rng_seeds(1)`, twister-pinned, RNG state restored so `W`, setpoints, stimulus and `x0` are untouched) into the read-only `tau_a_matrix`, a `1 x C` cell of `n_q x n_a(q)` matrices (one **row per neuron**; empty when no spread). `get_params` always emits `params.tau_a_matrix{q}` at that size, so `dynamics_fast`, `compute_Jacobian_fast` and `jacobian_times` have one code path and a zero spread is bit-identical to before (`test_SRNNCellTypePairs_tau_a_spread` pins that against a saved reference). Ordering is kept by a **minimum log-separation floor** (2026-09-14): a neuron whose two end draws fall closer than a quarter of the nominal log-span is pushed apart symmetrically about its log-midpoint, the count is recorded in `tau_a_clipped`, and any spread builds (the old `validate` error refused spread 0.25 on the tau sweep's short [0.25 1] s ladder); so `tau_a_E(end)` still means "the slowest" for every neuron. Why it exists and what it does to the Lyapunov spectrum: the property header and `docs/notes/Lyapunov_estimation_methods.md`. `c_eff = c / K` is unaffected.
- The `c_E` / `c_I` adaptation scaling is conventionally `0.15/3 ≈ 0.05` in current scripts (one-third of a "total" adaptation budget split over three timescales).
- `level_of_chaos` is a multiplicative scale on the W matrix; values >1 push the network past the edge of chaos. The `R` dependent property reports the theoretical spectral radius.
- The five RMT connectivity parameters are set as **multipliers of** `F = default_val = 1/sqrt(n·α(2−α))`: `mu_E_tilde_relative` (default 3), `mu_I_tilde_relative` (−4), `sigma_E_tilde_relative` (1), `sigma_I_tilde_relative` (1), `E_W_relative` (0). The absolute `mu_E_tilde` / `sigma_E_tilde` / `E_W` are **Dependent, read-only** — read them freely, but set the `_relative` ones. (Setting an absolute name raises `SRNNModel:RenamedProperty` naming the replacement.) Storing the multiplier is what lets these be swept — `F` depends on `n` and `indegree`, so no constant absolute value is right at more than one grid point — and frozen into `resolved_defaults`. Note `_relative` ≠ `_rel`: `tau_b_E_rel` / `tau_b_I_rel` are the STD **release** constants.
- `F_tracks_network` (default `true`) computes `F` from the current `n`/`indegree`, which makes `R` *exactly* independent of `n` (the `n·α` cancels in `get.R`). Set it `false` to pin `F` to `(F_ref_n, F_ref_indegree)` — the weight distribution then stays fixed while `R` varies with network size. Freezing `F` does **not** freeze the network: `build()` still passes the real `alpha` to `RMTBlocks`, so connectivity tracks the grid point. The choice is recorded in `resolved_defaults`, and `same_config` refuses to pool runs that used different conventions.
- Time vectors typically start negative (e.g. `T_range = [-10, 20]`) to allow transient settling before the analysis window.

## Workspace

This repo is one folder of a multi-folder VS Code workspace (`FractionalReservoir.code-workspace`,
gitignored and machine-local). Access to the sibling folders is already persisted in
`.claude/settings.local.json`; run `/add-workspace` to re-sync after the workspace file changes.

| Directory | What it holds |
|---|---|
| `../StochasticPlasticDynamicalSystemPaper` | The manuscript this code supports (`Manuscript5.md`, pandoc markdown with Zotero citations). Its `figs/` and `figs_stim/` links point at figure runs under this repo's `figs/`. |
| `../PDF2md` | Private reading corpus: scientific papers OCR'd from PDF to markdown, the literature behind the manuscript. |
| `../Kreiss` | Study repo on computing the Kreiss constant (Mitchell 2020, 2021) for systems identified from SEEG data; related transient-amplification theory. |
| `../claude-plugins` | The `tom-tools` plugin marketplace: `md2doc`, `md2pdf`, `mistralocr`, `zoteus`, `matlab-mcp` and the skills used to build the manuscript. |
| `../../gitlab_repos/cscs_stim_stability` | Clinical EEG pipeline for chronic subthreshold cortical stimulation stability (MATLAB + Python); `manuscript_stim/` produces the clinical stimulation figure. |
| `../Stim-Analysis-Figs` | Copies of the clinical stimulation figures (`Fig_Tica_Main`, supplementary PSD) exported from `cscs_stim_stability`. It is a separate GitHub repo because the manuscript is also written on machines without access to the Mayo GitLab, so only the figures, never the pipeline or data, are published there for `set_figs_stim.sh` to link. |

## Commit messages

Never add a `Co-Authored-By: Claude ...` trailer (or any other Claude/AI attribution) to commit messages in this repo. Plain commit messages only.
