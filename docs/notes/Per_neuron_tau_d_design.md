# A dendritic time constant per neuron in `SRNNCellTypePairs`: design

2026-12-09, branch `tau-d-per-neuron` (from `main` = `5d7127e`). Sections
1 to 9 were written before any change to the model, for the lead's
review, and stand as written apart from the marked decisions; section 10
is what was then built and measured. **Status: built and tested on the
branch; not merged. The real ultrarapid and stages tiers have not been
run (section 6).** Plan:
`../post-train-ephys/docs/worklog/2026-12-09-matlab-tau-d-per-neuron-plan.md`
(approved by Tom, 2026-12-09). Purpose: the MATLAB reference for the same
feature in the Rust generator. Line numbers are those of `5d7127e`.

## 1. The equations

With `tau_i` the dendritic time constant of neuron `i`, `u_i` its input,
`theta_j = F_j rho_j` the synaptic output of presynaptic neuron `j` on the
route to `i`'s cell type, and `W` the matrix the drift uses (`params.W`):

    dx_i = (-x_i + u_i + sum_j w_ij theta_j) / tau_i dt  +  (sigma_u / tau_i) dW_i
    release kick, after a step:   x_i <- x_i + (sum_j w_ij dTheta_j) / tau_i

Adaptation, depression, facilitation and the calcium trace do not contain
`tau_d`. So in the Jacobian only the `x` rows change, each row `i` scaled
by its own `1 / tau_i`:

    (x, x)   -delta_ij / tau_i  +  w_ij F_j phi'_j / tau_i
    (x, a)   -c_eff w_ij F_j phi'_j / tau_i          (every timescale of j)
    (x, s)   w_ij rho_j dF_j/ds_k / tau_i

Consequences used by the tests: the `x` rows of the per-neuron Jacobian
are the scalar Jacobian's rows times `tau_0 / tau_i`, all other rows are
identical; `trace J` contains `-sum_i 1 / tau_i`; with `W = 0` and a
constant input, `x_i(t) = u_i (1 - exp(-t / tau_i))` and the stationary
variance of `x_i` under noise is `sigma_u^2 / (2 tau_i)`.

**Arithmetic convention, for the Rust port.** Every `x` row is DIVIDED by
`tau_i` (IEEE division of the assembled row by the time constant), as the
scalar code divides today. Nothing multiplies by a stored reciprocal.

## 2. Interface (the plan's proposal; decisions 1 to 3)

| Property | Kind | Meaning |
|---|---|---|
| `tau_d` | public, scalar (unchanged) | the nominal value, one for the network |
| `tau_d_spread` | public, `1 x C`, `[]` = zeros | standard deviation of `log tau_i` per cell type; a scalar is broadcast, like `tau_a_spread` |
| `tau_d_values` | public, `n x 1`, `[]` = none | explicit vector; overrides the draw |
| `tau_d_seed` | public, `[]` = `rng_seeds(1) + 67867967` | seed of the draw (the offsets in use are the 10,000th, 1,000,000th, 2,000,000th and 3,000,000th primes; this is the 4,000,000th) |
| `tau_d_vector` | read-only (`SetAccess = protected`), `n x 1` or `[]` | the realized vector; EMPTY when the feature is off |

The draw (`build_tau_d`, called in `build_network` after
`build_synapse_spread`): one `randn(n, 1)` for ALL neurons on its own
`twister` stream, the global stream saved and restored (so `W`, the
setpoints, the SFA ladders, the synapse draws, the stimulus and `x0` are
what they were), then `tau_i = tau_d * exp(tau_d_spread(q) * z_i)` for a
neuron of type `q`, and exactly `tau_d` where the type's spread is 0. A
type's values do not depend on the other types' spreads. The feature is
ON when `tau_d_values` is non-empty or any `tau_d_spread > 0`.

`get_params` emits two fields:

- `params.tau_d`: the scalar `obj.tau_d` when the feature is off, exactly
  as today (line 1316 is kept as it is); the `n x 1` vector when on. This
  is what code outside the class reads.
- `params.tau_d_vec`: ALWAYS `n x 1`, derived from `params.tau_d` (the
  scalar replicated when off). **This is the only thing the class's
  physics reads**, so `dynamics_fast`, `release_kick`,
  `compute_Jacobian_fast` and `jacobian_times` have one code path, as
  `params.tau_a_matrix` already gives them for the SFA ladders. **With
  the feature off this is NOT the code that ran before: the arithmetic
  now divides by a column of equal values where it divided by a scalar.
  The claim is "same bits", not "same code"** (the lead's condition A).
  Dividing a row by the same number, taken from a scalar or from a
  vector, gives the same bits; the gates of section 6 check that at
  every commit that touches `src/`. Deriving it from `params.tau_d` keeps the
  existing mutation `params.tau_d = obj.tau_d .* (1 + 1e-6)`
  (`regression_tol_mutations_*`) meaningful.

A model whose `n` changed after `build()` errors from `get_params`
(`SRNNCellTypePairs:StaleTauD`), as the synapse draws do.

Noise (decision 3): `sigma_x_raw` and `x_noise_std` stay Dependent. Off,
or before `build()`: the scalars they are today. On, after `build()`:
`n x 1`, `sigma_u_noise ./ tau_d_vector` and
`sigma_u_noise ./ sqrt(2 tau_d_vector)`.

"Saved with results": the vector is on the object (`tau_d_vector`) and in
`cached_params` (`tau_d`, `tau_d_vec`). The class itself writes no files,
and `ParamSpaceAnalysis2`'s per-job results do not carry `S_c_vec` or
`tau_a_matrix` either; that class is out of scope, so its results are not
extended. The reference dataset of step 6 writes the vector explicitly.
*(Decided by the lead, 2026-12-09: this is enough; `ParamSpaceAnalysis2`
is not touched.)*

## 3. Every line to change

`src/model/SRNNCellTypePairs.m`:

| Line | Now | Change |
|---|---|---|
| 290 | `tau_d = 0.1` | add `tau_d_spread`, `tau_d_values`, `tau_d_seed` beside it, with the header text |
| 498-499 | property comments | say scalar or `n x 1` |
| 508 block | read-only realized values | add `tau_d_vector = []` |
| 881, 886 | `sigma_u_noise / tau_d`, `/ sqrt(2 * tau_d)` | scalar branch unchanged; `./ tau_d_vector` when it is non-empty |
| 1041 | `'sigma', obj.sigma_x_raw` | no text change: it becomes `n x 1` when on (needs the integrator change below) |
| 1316 | `params.tau_d = obj.tau_d;` | kept; then the vector when on, the stale check, and `params.tau_d_vec` |
| 1586-1600 (`complete_type_defaults`) | broadcasting of the spreads | `tau_d_spread`: `[]` to zeros, scalar broadcast, reshaped to a row |
| 1741-1757 (`validate`) | checks of `tau_a_spread`, `tau_a_seed` | the same for `tau_d_spread`, `tau_d_seed`; `tau_d_values` numeric, real, `n` values, finite, positive (reshaped to a column); `tau_d` a finite positive real scalar (today only `tau_d <= 0` is refused, line 1832, so a vector `tau_d` with positive entries would pass `validate` and fail later; the new check makes that a clear error that names `tau_d_values`) |
| 2083-2084 (`build_network`) | the three draws | call `build_tau_d()` after them |
| new method `build_tau_d` | | the draw and the short-time-constant rule (section 4) |
| 2991 (drift) | `(-x + recurrent + u) ./ params.tau_d` | `./ params.tau_d_vec` |
| 3046 (kick) | `to_x(type_indices{post}, post) ./ params.tau_d` | `./ params.tau_d_vec(params.type_indices{post})` |
| 3338 (J, diagonal) | `-ones(n, 1) ./ params.tau_d` | `./ params.tau_d_vec` |
| 3405 (J, `(x, s)`) | `(W_block * D) ./ params.tau_d` | `./ params.tau_d_vec(post_idx)` |
| 3411 (J, `(x, x)`) | `rate_block ./ params.tau_d` | `./ params.tau_d_vec(post_idx)` |
| 3417 (J, `(x, a)`) | `(block * replicate) ./ params.tau_d` | `./ params.tau_d_vec(post_idx)` |
| 3507 (`jacobian_times`) | `-Yx ./ params.tau_d` | `./ params.tau_d_vec` |
| 3539 (`jacobian_times`) | `(W(post_idx, pre_idx) * dtheta) ./ params.tau_d` | `./ params.tau_d_vec(post_idx)` |
| 2600 (`plot_W_spectrum`) | `A / obj.tau_d` | guard error when the feature is on (decision 4) |
| comments at 374, 384, 3008, 3066, 3309-3311, 3459, 4023 | `/ tau_d` | `/ tau_d,i`, text only |

The three sparse sites (3405, 3411, 3417) divide a sparse block by a
dense column. Checked in R2026b on a random 50 x 70 sparse block: the
result is sparse, and dividing by a column of equal values gives the
pattern and the bits of dividing by the scalar.

`src/model/integrators/sde_fixed_step.m` (**the plan's table missed this
file**; it is shared with `SRNNModel2` and `SRNN_ESN_reservoir`):

| Line | Now | Change |
|---|---|---|
| 103 | `noise.sigma ~= 0` | `any(noise.sigma ~= 0)` |
| 136-137 | `(s * rh) * noise.xi1(:, j)` (and `xi2`) | `(s * rh) .* ...`: the same bits for a scalar, row `i` times `s_i` for a column |
| `sde_fixed_step_check_noise` | | `sigma` must be a scalar or one value per row of `idx` |
| header | "a constant scalar" | scalar or one coefficient per noise-driven state |

Guards (decision 4), one static helper
`SRNNCellTypePairs.require_scalar_tau_d(tau_d, caller)`, error id
`SRNNCellTypePairs:PerNeuronTauDUnsupported`, used in: `plot_W_spectrum`;
`SRNN_ESN_reservoir.build_stimulus` (so a reservoir with a per-neuron
`tau_d` fails at `build()`, before its input filter at lines 236 and 505,
its `f_cut` and `T_hold` defaults at 1107 and 1162 and its own noise
struct at 1244 are reached); `src/model/jacobian/compute_J_eff.m` line 55;
`src/analysis/frozen_gain_disk_at_states.m` line 27.

## 4. Decision 5: a time constant too short for the step

Proposed rule, applied in `build_tau_d` to the realized vector, with
`dt = 1 / fs`:

- **Error** (`SRNNCellTypePairs:TauDTooShort`) if any `tau_i <= dt`. The
  message gives the count, the smallest value and `dt`.
- **Warning** (`SRNNCellTypePairs:TauDShort`) if any `tau_i < 5 dt`, with
  the same numbers.
- Nothing is clipped or redrawn: the realized values stay the stated
  log-normal, and a spread too wide for the step is refused.

Why these numbers. The linear part of an `x` row is `-x_i / tau_i`.
Euler, Heun and SRA1 are stable for it while `dt / tau_i < 2`, RK4 while
`dt / tau_i < 2.79`; so `tau_i <= dt` is within a factor of two of
instability on every fixed-step scheme, and at `tau_i = 5 dt` the
per-step decay factor `exp(-0.2)` is resolved to about 1e-3 by the
second-order schemes (an estimate, to be measured in test 14's notes).
**The rule is applied whatever `ode_solver` is**, because the top-K
Lyapunov propagator (`lyapunov_topk`) is a fixed-step Heun on the stored
grid of step `dt` even when the trajectory came from `ode45`.

At the defaults (`fs = 400`, `tau_d = 0.1`) the error is at 2.5 ms and the
warning at 12.5 ms, which a log-normal spread of 0.5 reaches at 4.2
standard deviations.

The scalar `tau_d` with the feature off gets no such check, as today, so
that no existing run changes behavior. *(Decided by the lead, 2026-12-09:
the rule as above, on the realized per-neuron vector only; no check on
the scalar path.)*

## 5. The Lyapunov paths (read, not assumed)

- **Benettin** (`benettin_algorithm_internal`, line 4746) re-integrates a
  perturbed copy with the trajectory's solver closure and `dynamics_fast`.
  It contains no `tau_d`. The noise struct in the closure carries the
  coefficient, so the vector reaches it through `sde_fixed_step`; the
  release kick through `release_kick`. No change.
- **QR** (`lyapunov_spectrum_qr_internal`, `variational_equations`, lines
  4888, 4978): `compute_Jacobian_fast` under `ode45`. No change.
- **Top-K** (`src/model/lyapunov/lyapunov_topk.m`): `jacobian_times`
  through `opts.jac_times`, and `compute_Jacobian_fast` as the fallback.
  The file contains no `tau_d`. No change.
- `transient_gain`, `projected_jacobian`, `leading_direction_at` and
  `frozen_gain` take their blocks from the two Jacobian functions or from
  the route models and contain no `tau_d` arithmetic.

## 6. Gates on this machine, and a stated limit

This MacBook's MATLAB (R2026b) has no Java virtual machine
(`usejava('jvm')` is 0), and `regression_digest` needs one, so the
byte-exact tiers cannot run here: on the untouched branch
`test_regression_rapid`, `_rapid_chain` and `_rapid_release` ran their
simulations and then errored in `regression_digest` before comparing
anything. The five tolerance-tier tests passed (38 s).

By the lead's decision (2026-12-09) Java is not installed and
`regression_digest` is not edited. Standing in for plan test A.1 on this
machine: `scripts/tests/regression/regression_local_baseline.m` (commit
`0ac9e91`) runs the same three run functions and compares every saved
variable, bit for bit, with outputs kept from the untouched code in
`/Volumes/Data/local_data/FractionalReservoir/tau_d_reference/baseline_5d7127e/`
(captured at `0ac9e91`, whose `src/` is `5d7127e`'s; a second run of the
untouched code against it: 3,950 leaves identical). It is rerun after
every implementation commit, with
`run_all_tests('test_regression_tolerance')` (5 tests).

**The real ultrarapid and stages tiers have NOT been run on this branch.
They must be run on a machine with Java and a parallel pool (the
workstation) before any merge.** The local check shows that nothing moved
relative to `5d7127e` on this machine; it does not compare with the
committed reference digests.

Other files that call Java, found while looking and left alone:
`scripts/tests/test_mu7chain_bundle.m`, `scripts/tests/test_psa_sample_seed.m`,
`src/figures/fig_main2_dynamics.m` and `src/figures/helpers/ei_weight_fraction.m`.

## 7. What the plan's table missed or got wrong

1. `sde_fixed_step.m` multiplies by a scalar with `*` and tests
   `noise.sigma ~= 0` inside `&&`; both need the change above.
2. **Three new public properties appear in
   `ParamSpaceAnalysis2.resolved_defaults`**, which lists every settable
   property of the model. The committed digests of the ultrarapid, chain,
   release and stages tiers hold no `resolved_defaults` key (checked in
   the fixtures: 0 of 994, 1,791, 1,057 and 1,246 keys), so those tiers
   are unaffected; the full tier's digest holds 589 and will report the
   new fields. That tier is deferred and its reference is already stale
   for the same reason (`CLAUDE.md`, the spread fields).
3. The "frozen-gain helpers near line 4023" of the class hold no `tau_d`
   arithmetic (`frozen_gain` returns the gains only; the line is a
   comment). The division is in `src/analysis/frozen_gain_disk_at_states.m`.
4. `SRNN_ESN_reservoir` builds its own noise struct (line 1244) and
   `SRNNNumericsProbe` (line 118) copies `sigma_x_raw`; the first is
   behind the guard, the second inherits the vector and works through the
   changed integrator.
5. About 60 files under `src/analysis/` and `src/figures/` read
   `params.tau_d` or `model.tau_d` (list: `grep -rln 'tau_d\b' src`).
   They are stages and figures, out of scope, and are NOT audited or
   guarded beyond the four named in section 3. One that reads
   `model.tau_d` would silently get the nominal value on a network with a
   spread. Before any stage is run on such a network they need an audit.
   *(Decided by the lead, 2026-12-09: the four guards of section 3 and no
   more. In plain words: the stage and figure files are NOT audited, and
   one that reads `model.tau_d` on a network with a spread silently gets
   the nominal value.)*
6. `verify_shared_build` compares every property of two reservoirs; the
   reservoir refuses the feature, so `tau_d_vector` is always empty there
   and nothing is added to its skip list.

## 8. How each test is built

New file `scripts/tests/test_SRNNCellTypePairs_tau_d.m` (groups B, C, D,
F; target under 30 s) and `scripts/tests/test_tau_d_lyapunov.m` (tests 7,
9's Lyapunov part and 12; on the slow list if it measures 30 s or more).
Both are `test_*.m`, which is how `run_all_tests` finds them, and print
PASS / FAIL per check like `test_std_spread`. No pool.

Test access. `SRNNPairsTestAccess` (the existing test-only subclass)
gains: `set_W_for_test(W)` (sets `W`, rebuilds `cached_params`),
`set_S0_for_test(S0)`, and a property `noise_override` (fields `xi1`,
`xi2`, optionally `dRc`) honored by an overridden `build_noise`, which
calls the class's own and then replaces the increments (and rebuilds the
kick handle from `dRc` with `release_kick`). The class is not otherwise
changed for the tests.

- **A1** `regression_local_baseline('check', ...)` and the tolerance
  tier, at every commit (section 6). **A2** the existing tests named in
  the plan, run unchanged through `run_all_tests`.
- **B3** On the regression networks (`regression_pairs_*` presets, the
  three conditions, and the three-cell-type options network of
  `regression_tol_run`): `tau_d_values = tau_d * ones(n, 1)` against the
  default, and `tau_d_spread = 0` against `[]`. `isequal` on
  `dynamics_fast`, `release_kick`, the Jacobian, `jacobian_times`, a
  noise-free and a noisy trajectory, and the results of the three
  estimators (they should be identical, since the arithmetic is; any
  difference is reported with its size and held to rounding).
- **C4** `compute_Jacobian_fast` against `finite_difference_jacobian`
  (`h = 1e-6`, relative to the largest entry, kink rows excluded as
  `run_numerics_verification` does) at states sampled along a short run
  and at random states, with `tau_d_values` log-uniform over a factor of
  four, for: no SFA; one and three SFA timescales; product depression
  with one and two pools; chain depression; facilitation (product and
  release-coupled, with a calcium trace); a spontaneous release rate; one,
  two and three cell types. Reported: the largest error per case.
- **C5** `jacobian_times(S, Y)` against `J * Y` on the same cases, random
  `Y` with `K = 7`, relative 1e-12.
- **C6** At one state, `J_vec(x rows) - diag(tau_0 ./ tau_i) * J_scalar(x rows)`
  to rounding, and every other row `isequal`.
- **C7** Small networks (`N` about 60 states), `lya_method = 'qr'` and
  top-K at `K = N`: sum of the spectrum against the time average of
  `trace(J)` over the accumulation window, as `test_lyapunov_topk`'s
  Liouville check does (relative 1e-3), and the trace's own `-sum 1/tau_i`
  term checked by subtracting it from the scalar network's trace identity.
- **D8** `level_of_chaos = 0` (so `W = 0`), `x0_std = 0`, a constant
  `intrinsic_drive`, `rk4`: `x_i(t)` against `u_i (1 - exp(-t / tau_i))`,
  tolerance from the scheme's order. Then `sigma_u_noise > 0`, `sra1`, no
  drive, 200 neurons and a long run: sample variance of each `x_i` against
  `sigma_u^2 / (2 tau_i)` within five standard errors (from the effective
  number of samples `T / (2 tau_i)`), and the fitted slope of
  `log var` on `log tau` against -1.
- **D9, two disconnected halves.** Halves A and B are ordinary models
  (two cell types, SFA and depression on, different seeds, `n = 20`
  each), built on the scalar path with `tau_d = a` and `tau_d = b`. The
  whole (`n = 40`, the same `f`) has neuron order
  `[E_A; E_B; I_A; I_B]`, since the class orders neurons by type. With
  `pA`, `pB` those index lists: `W(pA, pA) = W_A`, `W(pB, pB) = W_B`,
  zero elsewhere (`set_W_for_test`); `tau_d_values(pA) = a`,
  `(pB) = b`; `S0` mapped block by block through the two state layouts
  (the `x` block by neuron; an SFA block is neurons by timescales and a
  route block presynaptic neurons by components, so a half's states keep
  their relative order in the whole); the input rows likewise;
  `xi1(pA, :) = xi1_A`, `xi1(pB, :) = xi1_B` and the same for `xi2`
  (`noise_override`). Per-neuron setpoints and the other spreads are off
  in this test, because their draws are indexed by neuron position.
  Compared: the trajectory of the whole against the two halves' through
  the same map, without noise (`rk4`) and with noise (`sra1`), reporting
  the largest difference (expected at rounding, growing along a chaotic
  run, so the comparison window is stated); the full QR spectrum of the
  whole against the union of the halves' spectra, column by column
  through the map before sorting (both start from the identity basis and
  a half's columns keep their order, so the per-interval `diag(R)` agree
  up to `ode45`'s step control); the leading exponent from Benettin and
  top-K against the larger of the halves', at the 0.05 the existing
  `test_benettin_vs_qr` uses. If time allows, the same with release noise
  through `dRc`.
- **D10** `release_kick` called directly on a state with given `dRc`,
  release noise on, a spread of `tau_d`: the change of `x` against
  `(params.W * dTheta) ./ tau_i`, `dTheta` recovered independently with
  `released_by_kick`; and the same kick with the scalar gives the row
  identity of C6.
- **D11** `W = 0`, no drive, `euler`: every stored step satisfies
  `x_{k+1,i} - x_{k,i} (1 - dt / tau_i) = (sigma_u / tau_i) sqrt(dt) xi1(i, k)`
  with `xi1` read from `noise_increments` (rebuilt by
  `build_noise_for_test`), to rounding.
- **E12** Networks of 20 to 40 neurons with a spread of 0.3, one chaotic
  and one stable: QR against top-K at `K = N` (leading exponents and the
  sum), Benettin's leading exponent against both, at the tolerances of
  `test_benettin_vs_qr` (0.05 absolute) and `test_lyapunov_topk`; on the
  stable network only `lambda_1` and the sum, since individual exponents
  of its slow band depend on the initial basis (`CLAUDE.md`).
- **F13** `n = 4000` neurons, two types with spreads 0.2 and 0.5: mean and
  standard deviation of `log(tau_i / tau_d)` per type within four standard
  errors, and a type with spread 0 exactly nominal; same seed, same
  vector; another seed, another; `W`, `tau_a_matrix`, `S_c_vec`,
  `std_draws`, `S0` and `u_ex` `isequal` with the spread on and off; a
  type's values unchanged when the other type's spread changes;
  `tau_d_values` overrides a spread; wrong length, zero, negative, NaN,
  Inf and complex refused with `SRNNCellTypePairs:InvalidParams`.
- **F14** `tau_d_values` with one entry at `dt` errors `TauDTooShort`, one
  at `3 dt` warns `TauDShort` and builds, all at `5 dt` or more are silent.
- **Guards** each of the four guarded functions errors
  `PerNeuronTauDUnsupported` with a spread and runs without.
- **G15** A mutation list `regression_tol_mutations_tau_d.m` for
  `regression_tol_mutate` (10 to 15, one per kind of site, per
  `CLAUDE.md`): the division dropped at each of the eight sites; the
  whole vector used where the postsynaptic rows belong (wrong rows); the
  nominal scalar used in place of the vector at the drift, the diagonal
  and the kick; `sigma` left scalar in `build_noise`; `*` in place of
  `.*` reversed in the integrator; the draw without the type's spread.
  Each run against the new tests; a survivor gets a test. **G16** MATLAB's
  coverage plugin over the class under the new and existing class tests,
  reporting any line that mentions `tau_d` and was not executed.

## 9. Open questions for the lead (all four answered on 2026-12-09: yes as proposed)

1. Decision 5's rule as in section 4 (error at `tau_i <= dt`, warning
   below `5 dt`, any solver, per-neuron vector only)?
2. "Saved with results" as in section 2 (object and `cached_params`, no
   change to `ParamSpaceAnalysis2`)?
3. The extent of the guards (section 3), given item 5 of section 7.
4. `params.tau_d_vec` as the one field the physics reads, with
   `params.tau_d` scalar when off and the vector when on.

## 10. What was built and measured (2026-12-09)

Commits on the branch: `ea000aa` the feature; `e1b8917`, `ab6f872` the
tests; `b136903` mutation checks and coverage; `b0a1c42` the reference
dataset. Their messages hold the reasoning and the wrong turns.

**Differences from the design above.**
- Tests: `test_tau_d_two_halves` holds all of D9 (trajectories and the
  Lyapunov part) and `test_tau_d_lyapunov` holds C7 and E12. The halves'
  construction is in `tau_d_two_halves_build` and `tau_d_two_halves_noise`.
- D9 uses two kinds of halves. 'Rich' (12 neurons, SFA, product and chain
  depression, facilitation) for the trajectories and one QR comparison;
  it is stable, because no small logistic network with those mechanisms
  was chaotic. 'Chaotic' (40 neurons of the mu8p25 network without
  adaptation) for a second QR comparison and for Benettin and top-K.
- Benettin on the whole is compared exactly by starting it on half A's
  states with A's start vector (`SRNNPairsTestAccess.start_vector_override`).
- E12 uses the logistic nonlinearity on its two networks without
  adaptation and 8 s of warmup: with 'piecewise' the three estimators
  disagree at these sizes with or without a spread, and 4 s of warmup
  left a nearly degenerate band unaligned (the test's header has the
  numbers). Neither is about `tau_d`.
- G15 is run with `tau_d_mutation_check`, not `regression_tol_mutate`:
  that harness runs the tolerance tier against a stored reference, and no
  stored reference has a per-neuron `tau_d`. The list is in its format
  (`regression_tol_mutations_tau_d`, 20 entries).
- The existing lists `regression_tol_mutations_*.m` name the old text of
  the `tau_d` lines; those entries no longer match. The lists are kept as
  they are (`CLAUDE.md`).
- `validate` also refuses a non-scalar `tau_d`.

**Gates on the final code** (`b0a1c42`; `src/` unchanged since `ea000aa`):
`regression_local_baseline('check', ...)` PASS, 3,950 leaves identical to
the outputs of `5d7127e`; the five tolerance-tier tests pass;
`release_noise_off_run`'s outputs `isequal` to those of the untouched
code.

**Tests on the final code.**

| Test | Checks | Time | Result |
|---|---|---|---|
| `test_SRNNCellTypePairs_tau_d` | 108 | 20 s | pass |
| `test_tau_d_two_halves` (slow list) | 17 | 107 s | pass |
| `test_tau_d_lyapunov` (slow list) | 17 | 64 s | pass |

Numbers from those runs:
- Jacobian against central differences (twelve networks, three states
  each, `tau_i` over a factor of four): largest error 4.3e-10 of the
  largest entry. `jacobian_times` against `J * Y`: 4.0e-16.
- Uncoupled neurons: `x_i(t)` against `u_i (1 - exp(-t / tau_i))`, 1.5e-8
  (rk4, fs = 400). Stationary variance against `sigma_u^2 / (2 tau_i)`:
  pooled ratio 1.0000 with standard error 0.0047, worst neuron 2.2
  standard errors, log-log slope -0.989.
- Two halves, trajectories over 10 s: difference exactly 0 without
  noise, with Wiener noise and with release noise. QR spectrum, column
  by column: 2.1e-8 (rich), 2.3e-7 (chaotic; `lambda_1` +0.3700 and
  -2.2144). Benettin on the whole started on A's states: A's exponent
  exactly; started on both halves +0.36972 against A's +0.36970 and QR's
  +0.37002. Top-K: the whole's `lambda_1` +0.3948, the larger half's
  +0.3948.
- Estimators with a spread of 0.3: top-K against QR on the five largest
  0.016 (chaotic, `lambda_1` +0.79) and 0.030 (stable); Benettin against
  QR 0.0008, 0.0020, 0.0029 (adapting); the sum of the spectrum against
  the mean trace of `J`, QR 4e-6 or better, top-K 2e-4 or better.

**Existing tests on the final code.** 39 existing tests of the model, the
integrators, the routes and the reservoir pass; `test_lyapunov_topk` and
`test_benettin_vs_qr` pass. `test_release_noise_model` fails on this
machine on six lines, and failed on the same six on `5d7127e` before any
change: its fixture's Benettin exponent differs here by 1e-13 to 1e-15 in
three conditions (the fixture was made on another machine). Not caused by
this work and not changed by it.

**Mutations** (20; results under
`/Volumes/Data/local_data/FractionalReservoir/tau_d_reference/mutations/`).
Every one is caught by at least one test. `test_SRNNCellTypePairs_tau_d`
caught 18 on its first run; the two survivors were `integrator_dZ_one_value`
(caught by `test_tau_d_two_halves`) and `draw_stream_not_restored` (a test
was added for it and now catches it). `test_tau_d_two_halves` caught 7 of
the 8 it was run on (not `kick_no_division`, which is wrong in the halves
and the whole alike); `test_tau_d_lyapunov` 5 of the 7 Jacobian mutations
(not the two in the `(x, s)` and `(x, a)` blocks). The feature-off anchor
tier catches 4 of the 20.

**Coverage** (`tau_d_coverage`, MATLAB's CodeCoveragePlugin on the class,
under the three new tests and 14 existing class tests): 1,782 of 2,142
statements (83.2%), 132 of 158 functions. All 61 statement lines that
mention `tau_d` are executed (three of the 61 name `tau_dec`, a substring
match). None of the 26 unexecuted functions reads `tau_d`.

**Reference dataset**:
`/Volumes/Data/local_data/FractionalReservoir/tau_d_reference/dataset_v1/`
(`spread_network.mat` 32 MB, `two_halves.mat` 84 MB, `README.md`), made by
`make_tau_d_reference` at `b0a1c42` from a clean tree. A second
generation was identical in every field.

**Not verified.**
- The byte-exact ultrarapid, chain, release and stages tiers (no JVM on
  this machine; section 6).
- The rest of the quick suite on the final code. Part way through the
  session MATLAB's settings service failed in this session: any call to
  `settings`, `addpath`, `path`, `rmpath` or `datetime` aborts the whole
  evaluation with the message "vector", on the untouched code too, and
  cannot be caught. Tests that reach one of those (the stage, bundle and
  figure tests, and a few others) could not be run after that. Before
  it, on `5d7127e`, the quick suite stood at 30 of 30, 38 of 40 (two
  Java errors) and 15 of 19 (three Java errors and
  `test_release_noise_model`) on the 89 tests that were run.
- The stages, figures and analyses with a per-neuron `tau_d` (out of
  scope, and not audited).
- A parallel pool: everything ran with `pool_set(0)`.

