% test_switch_boundary_stage.m - the opt-in stage switch_boundary (Plan 4,
% package F3): the predicted edge of the eigenvalue bulk at the sampled
% states of the local_lyapunov stage's switching run.
%
% A 40-neuron network, 10 s, two input steps, 5 sampled states, a coarse
% grid, no pool.
%
% Checks:
%   1. The plan: the run's settings are read from the bundle's
%      local_lyapunov fields; the state times are those of
%      run_local_lyapunov; a bundle without spectra_n_samples, an unknown
%      setting and a grid that does not start at the real axis error
%      :BadConfig.
%   2. The stage after the local_lyapunov stage in one run directory: the
%      rebuilt run is that stage's run (frozen gains at the sampled states
%      equal bit for bit, match.checked), for every condition.
%   3. The saved result: sizes; without slow variables R(z) is the frozen
%      radius everywhere and the edge is the circle's; with them R(z) tends
%      to the frozen radius far from the origin and is smaller at z = 0;
%      R_median is the median of R_states; the frozen radius equals the
%      class's radius times the rms frozen gain within 15 % (two estimates
%      of one quantity: realized block variances against the ensemble's).
%   4. switch_boundary_load and switch_boundary_height: the conditions in
%      the order asked for, the per-state planes left in the file, the
%      height mirrored about the real axis.
%   5. A plan for another run (another simulation start) is refused with
%      :TrajectoryMismatch; without the spectra file the stage runs and
%      says the check was skipped.
%
% ~1 min. Prints PASS/FAIL per check and a final banner. Assumes setup_paths.
%
% See also: switch_boundary_stage_plan, run_switch_boundary_stage,
%           switch_boundary_load, switch_boundary_height

fprintf('=== Testing the switch_boundary stage (Plan 4, F3) ===\n\n');
all_passed = true;

P = 'celltype_pairs_sfaEI_Sc0p2sig0p1_tauSpread0p25_stdSpread0p25_steps5s_noise0p025_chainStd_4cond_mu7chain';
C = {'no_adaptation', 'sfa1_std1', 'sfa3_stdc2'};
n_s = 5;
base = fullfile(tempdir, 'switch_boundary_stage_test');
if exist(base, 'dir'); rmdir(base, 's'); end
run_dir = fullfile(base, 'run');
sigma = [-30 -10 -4 -2 -1 -0.5 0 0.5 1 2 4 1e6];
w = [0 0.5 1 2 5 10];
cfg = struct('preset_name', P, 'run_mode', 'essential', 'run_conditions', {C}, 'verbose', 'near-none', ...
    'local_lyapunov_preset', P, 'local_lyapunov_K', 6, 'local_lyapunov_T', 10, 'local_lyapunov_step_duration_s', 5, ...
    'local_lyapunov_accumulation_start_s', 1, 'local_lyapunov_warmup_s', 3, 'local_lyapunov_simulation_start_s', -3, ...
    'local_lyapunov_n_override', 40, 'local_lyapunov_spectra_n_samples', n_s, ...
    'switch_boundary', struct('sigma', sigma, 'w', w, 'use_parallel', false));

% 1. The plan.
plan = switch_boundary_stage_plan(cfg);
bad = rmfield(cfg, 'local_lyapunov_spectra_n_samples'); e1 = caught(@() switch_boundary_stage_plan(bad));
bad = cfg; bad.switch_boundary.grid = 1;                 e2 = caught(@() switch_boundary_stage_plan(bad));
bad = cfg; bad.switch_boundary.w = [1 2 3];              e3 = caught(@() switch_boundary_stage_plan(bad));
ok = isequal(plan.conditions, C) && isequal(plan.state_times, linspace(1, 10, n_s)) && plan.run.T == 10 && ...
    plan.run.n_override == 40 && plan.run.simulation_start_s == -3 && isequal(plan.sigma, sigma) && ...
    strcmp(plan.folder, 'switch_boundary') && ~plan.use_parallel && ...
    all(strcmp({e1, e2, e3}, 'switch_boundary_stage_plan:BadConfig'));
all_passed = check('plan: the local_lyapunov run''s settings, the state times, bad settings refused', ok) && all_passed;

% 2. After the local_lyapunov stage, in one run directory.
ll_args = {'preset_name', P, 'run_mode', 'essential', 'K', 6, 'T', 10, 'step_duration_s', 5, ...
    'accumulation_start_s', 1, 'warmup_s', 3, 'simulation_start_s', -3, 'n_override', 40, 'conditions', C, ...
    'spectra_n_samples', n_s, 'use_parallel', false, 'out_dir', fullfile(run_dir, 'local_lyapunov')};
evalc('run_local_lyapunov(ll_args{:});');
evalc('detail = run_switch_boundary_stage(cfg, run_dir, plan);');
f = fullfile(run_dir, 'switch_boundary', 'switch_boundary_data.mat');
D = load(f);
m = [D.results.match];
all_passed = check('the rebuilt run is the local_lyapunov stage''s: frozen gains at the states equal bit for bit', ...
    isfile(f) && contains(detail, f) && all([m.checked]) && all([m.max_rel_diff] == 0)) && all_passed;

% 3. The saved result.
r0 = D.results(1); r1 = D.results(2); r2 = D.results(3);
far = numel(sigma);
ok_size = isequal(size(r1.R_states), [n_s numel(sigma) numel(w)]) && isequal(size(r1.R_median), [numel(sigma) numel(w)]) && ...
    isequal({D.results.name}, C) && isequal(D.settings.state_times, plan.state_times) && isequal(D.cond_names, C);
ok_none = ~r0.has_slow && max(abs(double(r0.R_states(:, :, :)) - r0.R_frozen(:)), [], 'all') < 1e-6 * max(r0.R_frozen) && ...
    abs(r0.edge_median - (r0.R_frozen_median - 1) / r0.tau_d) < 1e-12;
ok_slow = true;
for r = [r1 r2]
    R_far = double(squeeze(r.R_states(:, far, 1)))';
    R_zero = double(squeeze(r.R_states(:, sigma == 0, 1)))';
    ok_slow = ok_slow && r.has_slow && max(abs(R_far ./ r.R_frozen - 1)) < 1e-3 && all(R_zero < r.R_frozen) && ...
        max(abs(r.R_median - squeeze(median(double(r.R_states), 1))), [], 'all') == 0;
end
mdl = build_from_preset(P, 'sfa1_std1', 'n', 40, 'indegree', 8, 'F_tracks_network', true, 'rng_seeds', [1 2], 'verbose', 'near-none');
ok_disk = max(abs(r1.R_frozen ./ (mdl.R * r1.rms_gain) - 1)) < 0.15;
all_passed = check('saved result: sizes, R = R_frozen without slow variables, R -> R_frozen far away and smaller at 0 with them', ...
    ok_size && ok_none && ok_slow && ok_disk) && all_passed;

% 4. Reading it back.
B = switch_boundary_load(run_dir, C([3 1]));
[h, sg, wf] = switch_boundary_height(B.results(1), B.settings);
ok = isequal({B.results.name}, C([3 1])) && ~isfield(B.results, 'R_states') && strcmp(B.file, f) && ...
    isequal(size(h), [numel(sigma), 2 * numel(w) - 1]) && isequal(wf, [-fliplr(w(2:end)), w]) && isequal(sg, sigma) && ...
    isequal(h, fliplr(h)) && ...
    abs(h(sigma == 0, wf == 0) - (r2.R_median(sigma == 0, 1) - 1)) < 1e-12;
all_passed = check('switch_boundary_load and switch_boundary_height: order, mirrored about the real axis', ok) && all_passed;

% 5. Another run is refused; no spectra file, no check.
other = plan; other.run.simulation_start_s = -4;
e5 = caught(@() run_switch_boundary_stage(cfg, run_dir, other));
alone = fullfile(base, 'alone');
evalc('run_switch_boundary_stage(cfg, alone, plan);');
A = load(fullfile(alone, 'switch_boundary', 'switch_boundary_data.mat'));
ma = [A.results.match];
all_passed = check('another run is refused (:TrajectoryMismatch); without the spectra file the check is skipped and said so', ...
    strcmp(e5, 'run_switch_boundary_stage:TrajectoryMismatch') && ~any([ma.checked]) && ...
    isequal(A.results(2).R_median, D.results(2).R_median)) && all_passed;
rmdir(base, 's');

fprintf('\n');
if all_passed
    fprintf('=== ALL TESTS PASSED ===\n');
else
    fprintf('=== SOME TESTS FAILED ===\n');
end

function ok = check(name, ok)
if ok; fprintf('PASS: %s\n', name); else; fprintf('FAIL: %s\n', name); end
end

function id = caught(fn)
id = '';
try
    fn();
catch err
    id = err.identifier;
end
end
