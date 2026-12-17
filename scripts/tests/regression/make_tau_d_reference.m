function out_dir = make_tau_d_reference(out_dir)
% MAKE_TAU_D_REFERENCE Write a small reference dataset of networks with a per-neuron dendritic time constant.
%
%   make_tau_d_reference(out_dir)
%
% The first reference for the same feature in the Rust generator
% (docs/notes/Per_neuron_tau_d_design.md, step 6 of the plan). Everything
% is made by SRNNCellTypePairs as it stands at the commit recorded in the
% files; nothing here is a regression gate of this repository. OUT_DIR is
% outside git; the function refuses to write into a folder that already
% holds a dataset.
%
% FILES
%   spread_network.mat   the regression network (regression_pairs_noStim_
%       noise0p025_dualStd_3cond: 100 neurons, E and I, the manuscript
%       network at one fifth the size) with tau_d_spread = [0.3 0.3], in
%       its three conditions, each integrated twice over 6 s at fs = 200:
%       rk4 without noise and sra1 with the preset's Wiener noise. Top-K
%       Lyapunov spectrum (K = 10) of each. And at n = 20, conditions 1
%       and 3: Benettin (sra1, noise on) and the full QR spectrum (rk4).
%   two_halves.mat       the block-diagonal network of test_tau_d_two_halves
%       and its two halves (tau_d = 0.05 and 0.2), 'rich' (12 neurons a
%       half, SFA, depression, facilitation) and 'chaotic' (40 neurons a
%       half, no adaptation): without noise, with Wiener noise, and (rich)
%       with release noise as well; QR spectra, Benettin and top-K.
%   README.md            what the fields are.
%
% EVERY RUN is one struct ("record") with what is needed to reproduce it
% and to compare with it:
%   args             the constructor's name-value arguments as given (for
%                    spread_network: after the preset and the condition)
%   class_name, n, N, cell_type_names, type_indices, state_layout
%   tau_d            the nominal scalar
%   tau_d_vector     the realized n x 1 vector ([] for a half, which has
%                    the scalar)
%   tau_d_spread, tau_d_seed_used
%   W                the drawn matrix (level_of_chaos in it)
%   W_dynamics       params.W, what the dynamics multiply by (route scale
%                    and self-feedback folded in; equal to W here)
%   S0, t_out, S_out the initial state and the stored trajectory, one row
%                    per time
%   u_ex             the external input, n x numel(t_out)
%   S_c_vec, tau_a_matrix, c_eff   the other per-neuron parameters
%   activation, S_a, S_c, fs, ode_solver, rng_seeds, sigma_u_noise
%   noise            [] without noise; else seed, xi1, xi2 (the unit
%                    normals of every step, n x n_steps), sigma (the
%                    coefficient per neuron, sigma_u_noise ./ tau_i), and
%                    dRc with release noise
%   dS_end, J_end, JY_end   the drift, the Jacobian and jacobian_times
%                    (with Y = cos((1:N)' * (1:4)) / sqrt(N)) at the last
%                    stored state
%   lya_method, lya_results, lya_summary   as the class returns them,
%                    without wall-clock fields
%
% No pool. About two minutes.
%
% See also: tau_d_two_halves_build, test_tau_d_two_halves, regression_local_baseline
arguments
    out_dir (1,:) char
end
if isfile(fullfile(out_dir, 'spread_network.mat')) || isfile(fullfile(out_dir, 'two_halves.mat'))
    error('make_tau_d_reference:Exists', ...
        'A reference dataset already exists in %s. It is not overwritten; name another folder.', out_dir);
end
if ~isfolder(out_dir); mkdir(out_dir); end
root = fileparts(which('setup_paths'));
[~, commit] = system(sprintf('git -C "%s" rev-parse HEAD', root));
[~, dirty] = system(sprintf('git -C "%s" status --porcelain -- src scripts', root));
meta = struct('commit', strtrim(commit), 'dirty', ~isempty(strtrim(dirty)), ...
    'made_on', datestr(now, 'yyyy-mm-dd HH:MM:SS'), 'matlab_version', version, ...
    'threads', maxNumCompThreads, 'made_by', 'make_tau_d_reference'); %#ok<TNOW1,DATST>
rng_at_entry = rng;
restore_rng = onCleanup(@() rng(rng_at_entry));

%% 1. A network with a spread
P = 'regression_pairs_noStim_noise0p025_dualStd_3cond';
[~, ~, conditions] = srnn_param_preset(P);
cond_names = cellfun(@(c) c.name, conditions, 'UniformOutput', false);
spread = {'tau_d_spread', [0.3 0.3]};
run_args = {'rng_seeds', [5 6], 'T_range', [0 6], 'fs', 200, 'store_full_state', true, ...
    'lya_method', 'topk', 'lya_K', 10, 'lya_K_auto', false, 'lya_dt', 0.05, ...
    'lya_T_interval', [2 6], 'lya_warmup', 2, 'verbose', 'near-none'};
integrators = struct('name', {'rk4_noise_off', 'sra1_noise_on'}, ...
    'args', {{'sigma_u_noise', 0, 'ode_solver', 'rk4'}, {'ode_solver', 'sra1'}});
network = struct();
for i = 1:numel(cond_names)
    for s = 1:numel(integrators)
        extra = [run_args, integrators(s).args, spread];
        m = build_from_preset(P, cond_names{i}, extra{:});
        network.(cond_names{i}).(integrators(s).name) = ...
            run_and_record(m, struct('preset', P, 'condition', cond_names{i}, 'then', {extra}));
    end
end
small = {'n', 20, 'indegree', 5, 'F_tracks_network', true, 'rng_seeds', [5 6], ...
    'T_range', [0 3], 'fs', 200, 'lya_T_interval', [1.5 3], 'lya_warmup', 1, ...
    'store_full_state', true, 'verbose', 'near-none'};
estimators = struct();
for i = [1, numel(cond_names)]
    extra = [small, {'ode_solver', 'sra1', 'lya_method', 'benettin'}, spread];
    m = build_from_preset(P, cond_names{i}, extra{:});
    rng(1, 'twister');                     % Benettin's start vector comes from the global stream
    estimators.(cond_names{i}).benettin = ...
        run_and_record(m, struct('preset', P, 'condition', cond_names{i}, 'then', {extra}, 'global_rng_before_run', 'rng(1, ''twister'')'));
    extra = [small, {'sigma_u_noise', 0, 'ode_solver', 'rk4', 'lya_method', 'qr'}, spread];
    m = build_from_preset(P, cond_names{i}, extra{:});
    estimators.(cond_names{i}).qr = ...
        run_and_record(m, struct('preset', P, 'condition', cond_names{i}, 'then', {extra}));
end
save(fullfile(out_dir, 'spread_network.mat'), 'meta', 'network', 'estimators', '-v7');

%% 2. Two disconnected halves
tau_A = 0.05; tau_B = 0.2;
halves = struct();
kinds = struct('name', {'rich', 'chaotic'}, 'n_half', {12, 40});
lya = {'ode_solver', 'rk4', 'T_range', [0 12], 'lya_T_interval', [4 12], 'lya_warmup', 4, 'lya_dt', 0.1};
for k = 1:numel(kinds)
    kd = kinds(k);
    cases = struct('name', {'rk4_noise_off', 'sra1_wiener'}, ...
        'args', {{'ode_solver', 'rk4', 'T_range', [0 10], 'lya_method', 'none'}, ...
                 {'ode_solver', 'sra1', 'sigma_u_noise', 0.05, 'T_range', [0 10], 'lya_method', 'none'}});
    if strcmp(kd.name, 'rich')
        cases(end + 1) = struct('name', 'sra1_wiener_release', 'args', {{'ode_solver', 'sra1', ...
            'sigma_u_noise', 0.05, 'T_range', [0 10], 'lya_method', 'none', ...
            'release_rate', [0.02 0.01], 'release_sigma', [0.015 0.008]}}); %#ok<AGROW>
    end
    cases(end + 1) = struct('name', 'qr', 'args', {[lya, {'lya_method', 'qr'}]}); %#ok<AGROW>
    cases(end + 1) = struct('name', 'topk', 'args', {[lya, {'lya_method', 'topk', 'lya_K', 6, 'lya_K_auto', false}]}); %#ok<AGROW>
    cases(end + 1) = struct('name', 'benettin', 'args', {[lya, {'lya_method', 'benettin'}]}); %#ok<AGROW>
    for c = 1:numel(cases)
        [A, B, Wh, maps] = tau_d_two_halves_build(kd.name, kd.n_half, tau_A, tau_B, cases(c).args);
        how = struct('builder', 'tau_d_two_halves_build', 'kind', kd.name, 'n_half', kd.n_half, ...
            'tau_A', tau_A, 'tau_B', tau_B, 'args', {cases(c).args});
        if any(strcmp(cases(c).args, 'sigma_u_noise'))
            tau_d_two_halves_noise(A, B, Wh, maps);
            how.noise = 'tau_d_two_halves_noise: the whole integrates the halves'' increments';
        end
        if strcmp(cases(c).name, 'benettin')
            % One start vector on both halves' states, as the test does.
            rng(8, 'twister');
            vA = randn(numel(maps.state_A), 1); vB = randn(numel(maps.state_B), 1);
            v = zeros(numel(vA) + numel(vB), 1); v(maps.state_A) = vA; v(maps.state_B) = vB;
            A.start_vector_override = vA; B.start_vector_override = vB; Wh.start_vector_override = v;
            how.start_vectors = struct('A', vA, 'B', vB, 'whole', v);
        end
        rec = struct();
        rec.maps = maps;
        rec.half_A = run_and_record(A, how);
        rec.half_B = run_and_record(B, how);
        rec.whole = run_and_record(Wh, how);
        rec.max_abs_difference = max( ...
            max(abs(rec.whole.S_out(:, maps.state_A) - rec.half_A.S_out), [], 'all'), ...
            max(abs(rec.whole.S_out(:, maps.state_B) - rec.half_B.S_out), [], 'all'));
        halves.(kd.name).(cases(c).name) = rec;
    end
end
save(fullfile(out_dir, 'two_halves.mat'), 'meta', 'halves', '-v7');

write_readme(out_dir, meta);
fprintf('make_tau_d_reference: wrote spread_network.mat, two_halves.mat and README.md to %s\n', out_dir);
end

%% ------------------------------------------------------------------------
function r = run_and_record(m, how)
% Run a built model and keep what reproduces and checks the run.
if isprop(m, 'noise_override')
    m.build_noise_for_test();              % the increments run() will use (run() rebuilds the same)
else
    m.build_noise();
end
nz = m.noise_increments;
m.run();
p = m.cached_params;
p.u_interpolant = m.u_interpolant;
r = struct();
r.how = how;
r.class_name = class(m);
r.n = m.n;
r.N = size(m.S_out, 2);
r.cell_type_names = m.cell_type_names;
r.type_indices = p.type_indices;
r.state_layout = p.state_layout;
r.tau_d = m.tau_d;
r.tau_d_vector = m.tau_d_vector;
r.tau_d_spread = m.tau_d_spread;
r.tau_d_seed_used = [];
if ~isempty(m.tau_d_vector) && isempty(m.tau_d_values)
    r.tau_d_seed_used = m.rng_seeds(1) + 67867967;
    if ~isempty(m.tau_d_seed); r.tau_d_seed_used = m.tau_d_seed; end
end
r.W = m.W;
r.W_dynamics = p.W;
r.S0 = m.S0;
r.t_out = m.t_out;
r.S_out = m.S_out;
r.u_ex = m.u_ex;
r.S_c_vec = m.S_c_vec;
r.tau_a = m.tau_a;
r.tau_a_matrix = p.tau_a_matrix;
r.c = m.c;
r.c_eff = p.c_eff;
r.synapse_config = m.synapse_config;
r.activation = m.activation; r.S_a = m.S_a; r.S_c = m.S_c;
r.level_of_chaos = m.level_of_chaos;
r.fs = m.fs; r.ode_solver = m.ode_solver; r.rng_seeds = m.rng_seeds;
r.sigma_u_noise = m.sigma_u_noise;
r.release_rate = m.release_rate; r.release_sigma = m.release_sigma;
r.noise = [];
if ~isempty(nz)
    r.noise = struct('seed', m.noise_base_seed(), 'xi1', nz.xi1, 'xi2', nz.xi2, 'sigma', nz.sigma, ...
        't0', nz.t0, 'fs', nz.fs, 'dRc', []);
    if isfield(nz, 'release'); r.noise.dRc = nz.release.dRc; end
end
S_end = m.S_out(end, :)';
Y = cos((1:r.N)' * (1:4)) / sqrt(r.N);
r.dS_end = SRNNCellTypePairs.dynamics_fast(m.t_out(end), S_end, p);
r.J_end = SRNNCellTypePairs.compute_Jacobian_fast(S_end, p);
r.JY_end = SRNNCellTypePairs.jacobian_times(S_end, Y, p);
r.lya_method = m.lya_method;
r.lya_T_interval = m.lya_T_interval; r.lya_warmup = m.lya_warmup; r.lya_dt = m.lya_dt;
r.lya_results = drop_timing(m.lya_results);
r.lya_summary = drop_timing(m.lya_summary());
end

function s = drop_timing(s)
if ~isstruct(s); return; end
s = rmfield(s, intersect(fieldnames(s), {'seconds', 'run_duration', 'elapsed', 'wall_time'}));
end

function write_readme(out_dir, meta)
lines = { ...
    '# Reference dataset: a per-neuron dendritic time constant in SRNNCellTypePairs', ...
    '', ...
    sprintf('Made %s by `make_tau_d_reference` (scripts/tests/regression) of the', meta.made_on), ...
    sprintf('FractionalReservoir repository at commit `%s`%s,', meta.commit, ternary(meta.dirty, ' (with uncommitted changes)', '')), ...
    sprintf('branch `tau-d-per-neuron`, MATLAB %s, %d threads, no parallel pool.', meta.matlab_version, meta.threads), ...
    '', ...
    'The model: `tau_i dx_i = (-x_i + u_i + sum_j w_ij theta_j) dt + sigma_u dW_i`.', ...
    'Row i of the x block of the drift, of the release kick, of the Jacobian and', ...
    'of the noise is DIVIDED by its own `tau_i` (IEEE division, no stored', ...
    'reciprocal). Design: docs/notes/Per_neuron_tau_d_design.md in that repository.', ...
    '', ...
    '## Files', ...
    '', ...
    '- `spread_network.mat`: `network.<condition>.<rk4_noise_off|sra1_noise_on>` and', ...
    '  `estimators.<condition>.<benettin|qr>`. The regression network (100 neurons;', ...
    '  20 for the estimators) with `tau_d_spread = [0.3 0.3]`, nominal `tau_d = 0.1`.', ...
    '- `two_halves.mat`: `halves.<rich|chaotic>.<case>` with `half_A`, `half_B`,', ...
    '  `whole`, `maps` and `max_abs_difference` (the whole against the halves through', ...
    '  the map; 0 where the three were integrated without an adaptive solver).', ...
    '  Half A has the scalar `tau_d = 0.05`, half B `0.2`; the whole has', ...
    '  `tau_d_values` equal to those on the matching neurons and a block-diagonal W.', ...
    '  `maps.pA`, `maps.pB`: the halves'' neurons in the whole; `maps.state_A`,', ...
    '  `maps.state_B`: their states in the whole''s state vector.', ...
    '', ...
    '## A record', ...
    '', ...
    'Each run is a struct: `how` (the preset, condition and arguments, or the', ...
    'builder call), `tau_d` (nominal), `tau_d_vector` (realized, n x 1; empty for a', ...
    'half), `tau_d_seed_used`, `W`, `W_dynamics`, `S0`, `t_out`, `S_out` (one row per', ...
    'time), `u_ex`, `state_layout`, `type_indices`, `S_c_vec`, `tau_a_matrix`, `c_eff`,', ...
    '`synapse_config`, the nonlinearity, `fs`, `ode_solver`, `rng_seeds`, `noise`', ...
    '(seed, the unit normals `xi1`, `xi2` of every step, the per-neuron coefficient', ...
    '`sigma`, and `dRc` with release noise), `dS_end`, `J_end`, `JY_end` (the drift,', ...
    'the Jacobian and `jacobian_times` with `Y = cos((1:N)'' * (1:4)) / sqrt(N)` at the', ...
    'last state), and `lya_results`, `lya_summary`.', ...
    '', ...
    'The draw: `z = randn(n, 1)` from `rng(tau_d_seed_used, ''twister'')`, then', ...
    '`tau_i = tau_d * exp(tau_d_spread(q) * z_i)` for a neuron of type q.', ...
    '', ...
    'To reproduce: check out the commit, `setup_paths`, `pool_set(0)`, and call', ...
    '`make_tau_d_reference(<a new folder>)`.'};
fid = fopen(fullfile(out_dir, 'README.md'), 'w');
fprintf(fid, '%s\n', lines{:});
fclose(fid);
end

function out = ternary(cond, a, b)
if cond; out = a; else; out = b; end
end
