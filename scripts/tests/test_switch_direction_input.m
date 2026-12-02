% test_switch_direction_input.m - run_local_lyapunov's 'input_directions'
% (Plan 4, package F3): the directional switches of the switching run, and
% the one definition of the push-pull and shared directions.
%
% A 40-neuron network, 10 s, four input steps of 2.5 s.
%
% Checks:
%   1. ei_direction_vectors: equal bit for bit to the
%      expressions run_transient_gain had inline.
%   2. The generator with every step 'random' returns the class's own input
%      bit for bit, and leaves the global random stream where the class's
%      generator leaves it.
%   3. Directional steps: 'push_pull', 'shared' and 'worst_case' columns are
%      the unit directions times one norm, the root mean square of the
%      random patterns' L2 norms; the 'random' steps are untouched; a given
%      direction_norm is used instead; a 'worst_case' step without a vector,
%      an unknown name and a wrong count error.
%   4. local_lyapunov_run_setup: without input_directions the arguments hold
%      no generator (the run as it always was); a step count that does not
%      match errors :InputDirections.
%   5. run_local_lyapunov with the option (one condition): the saved input
%      has the directional columns, the labels and the norms are saved per
%      condition and in settings; a run without the option saves none of
%      those fields and its input equals the class's own.
%
% ~20 s. Prints PASS/FAIL per check and a final banner. Assumes setup_paths.
%
% See also: switch_direction_input, ei_direction_vectors,
%           local_lyapunov_run_setup, run_local_lyapunov

fprintf('=== Testing run_local_lyapunov input_directions (Plan 4, F3) ===\n\n');
all_passed = true;

P = 'celltype_pairs_sfaEI_Sc0p2sig0p1_tauSpread0p25_stdSpread0p25_steps5s_noise0p025_chainStd_4cond_mu7chain';
n = 40;

% 1. The directions.
nE = 32;
d = ei_direction_vectors(n, nE);
inline = struct('ei_diff', [ones(nE, 1) / sqrt(nE); -ones(n - nE, 1) / sqrt(n - nE)], 'ei_sum', ones(n, 1) / sqrt(n));
all_passed = check('ei_direction_vectors equals the inline expressions of run_transient_gain (norms sqrt(2) and 1)', ...
    isequal(d, inline) && abs(norm(d.ei_diff) - sqrt(2)) < 1e-12 && abs(norm(d.ei_sum) - 1) < 1e-12 && ...
    abs(d.ei_diff' * d.ei_sum - (sqrt(nE) - sqrt(n - nE)) / sqrt(n)) < 1e-12) && all_passed;

% A built model to take parameters and the input config from.
o = struct('preset_name', P, 'T', 10, 'step_duration_s', 2.5, 'accumulation_start_s', 1, 'warmup_s', 3, ...
    'simulation_start_s', -3, 'n_override', n, 'conditions', {{'sfa1_std1'}}, 'fs', 0, 'ode_solver', '', ...
    'verbose', 'near-none');
S0 = local_lyapunov_run_setup(o);
a0 = S0.args_for('sfa1_std1');
m = build_from_preset(P, 'sfa1_std1', a0{:}, 'lya_method', 'none');
params = m.get_params();
config = m.input_config;
nE = numel(params.type_indices{1});
d = ei_direction_vectors(n, nE);

% 2. All random: the class's own input.
[u_ref, t_ref] = SRNNCellTypePairs.generate_external_input(params, 10, m.fs, 2, config);
state_ref = rng;
gen = config; gen.generator = @switch_direction_input; gen.directions = repmat({'random'}, 1, 4);
[u_rand, t_rand, info] = switch_direction_input(params, 10, m.fs, 2, gen);
state_gen = rng;
all_passed = check('every step random: the class''s input bit for bit, same stream afterwards', ...
    isequal(u_rand, u_ref) && isequal(t_rand, t_ref) && isequal(state_gen, state_ref) && isnan(info.target_norm) && ...
    isequal(info.step_norm, info.random_norm)) && all_passed;

% 3. Directional steps.
w = randn(n, 1);
gen.directions = {'random', 'push_pull', 'shared', 'worst_case'}; gen.worst_case = 3 * w;
[u_dir, ~, info] = switch_direction_input(params, 10, m.fs, 2, gen);
mid = arrayfun(@(k) find(t_ref >= 2.5 * (k - 0.5), 1), 1:4);
target = sqrt(mean(info.random_norm .^ 2));
cols = u_dir(:, mid);
ok = isequal(cols(:, 1), u_ref(:, mid(1))) && ...
    max(abs(cols(:, 2) - target * d.ei_diff / sqrt(2))) < 1e-12 && max(abs(cols(:, 3) - target * d.ei_sum)) < 1e-12 && ...
    max(abs(cols(:, 4) - target * w / norm(w))) < 1e-12 && ...
    max(abs(info.step_norm(2:4) - target)) < 1e-12 && abs(info.target_norm - target) < 1e-15 && ...
    all(u_dir(:, t_ref < 2.5 - 1e-9) == u_ref(:, t_ref < 2.5 - 1e-9), 'all');
all_passed = check(sprintf('directional steps: unit directions at the random patterns'' rms norm (%.3f), random step untouched', target), ok) && all_passed;

gen.direction_norm = 2;
[~, ~, info2] = switch_direction_input(params, 10, m.fs, 2, gen);
all_passed = check('direction_norm is used when given', max(abs(info2.step_norm(2:4) - 2)) < 1e-12) && all_passed;

bad = gen; bad = rmfield(bad, 'worst_case');
e1 = caught(@() switch_direction_input(params, 10, m.fs, 2, bad));
bad = gen; bad.directions{2} = 'sideways';
e2 = caught(@() switch_direction_input(params, 10, m.fs, 2, bad));
bad = gen; bad.directions = bad.directions(1:3);
e3 = caught(@() switch_direction_input(params, 10, m.fs, 2, bad));
all_passed = check('worst_case without a vector, an unknown name and a wrong count error', ...
    strcmp(e1, 'switch_direction_input:WorstCase') && strcmp(e2, 'switch_direction_input:Directions') && ...
    strcmp(e3, 'switch_direction_input:Directions')) && all_passed;

% 4. The setup.
k = find(strcmp(a0, 'input_config'));
od = o; od.input_directions = {'random', 'push_pull'};
e4 = caught(@() local_lyapunov_run_setup(od));
all_passed = check('setup: no generator without the option; a wrong step count errors', ...
    isscalar(k) && ~isfield(a0{k + 1}, 'generator') && isempty(S0.input_directions) && isempty(S0.direction_info) && ...
    strcmp(e4, 'run_local_lyapunov:InputDirections')) && all_passed;

% 5. The stage.
base = fullfile(tempdir, 'switch_direction_input_test');
if exist(base, 'dir'); rmdir(base, 's'); end
args = {'preset_name', P, 'run_mode', 'essential', 'K', 6, 'T', 10, 'step_duration_s', 2.5, ...
    'accumulation_start_s', 1, 'warmup_s', 3, 'simulation_start_s', -3, 'n_override', n, ...
    'conditions', {'sfa1_std1'}, 'use_parallel', false};
dirs = {'random', 'push_pull', 'shared', 'worst_case'};
evalc('f_off = run_local_lyapunov(args{:}, ''out_dir'', fullfile(base, ''off''));');
evalc('f_on = run_local_lyapunov(args{:}, ''out_dir'', fullfile(base, ''on''), ''input_directions'', dirs, ''input_worst_case'', w);');
A = load(f_off); B = load(f_on);
keep = A.results(1).t_ex >= 0;
ok_off = ~isfield(A.results, 'input_directions') && ~isfield(A.settings, 'input_directions') && ...
    isequal(A.results(1).u_ex(:, keep), u_ref);
all_passed = check('without the option: no direction fields, the class''s own input', ok_off) && all_passed;
r = B.results(1);
mid_run = arrayfun(@(k) find(r.t_ex >= 2.5 * (k - 0.5), 1), 1:4);
ok_on = isequal(r.input_directions, dirs) && isequal(B.settings.input_directions, dirs) && ...
    max(abs(r.input_step_norm(2:4) - target)) < 1e-12 && abs(B.settings.input_direction_norm - target) < 1e-12 && ...
    isequal(r.input_random_norm, info.random_norm) && ...
    isequal(r.u_ex(:, mid_run(1)), A.results(1).u_ex(:, mid_run(1))) && ...
    max(abs(r.u_ex(:, mid_run(2)) - target * d.ei_diff / sqrt(2))) < 1e-12 && ...
    max(abs(r.u_ex(:, mid_run(4)) - target * w / norm(w))) < 1e-12 && ...
    isfinite(r.topk.LE_spectrum(1));
all_passed = check('with the option: directional input run, labels and norms saved', ok_on) && all_passed;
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
