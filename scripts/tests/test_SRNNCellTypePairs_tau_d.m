% test_SRNNCellTypePairs_tau_d.m
%
% The per-neuron dendritic time constant of SRNNCellTypePairs
% (tau_d_spread, tau_d_values, tau_d_seed, tau_d_vector; 2026-12-09,
% docs/notes/Per_neuron_tau_d_design.md):
%
%   tau_i dx_i = (-x_i + u_i + sum_j w_ij theta_j) dt + sigma_u dW_i
%
% Sections (the letters are the groups of the plan):
%   B. A uniform vector is the scalar: tau_d_values = tau_d * ones(n, 1)
%      and tau_d_spread = 0 against the default, on the regression
%      networks. Trajectories, the Jacobian, jacobian_times, the drift,
%      the kick and all three Lyapunov estimators, bit for bit.
%   C. The Jacobian. Analytic against central finite differences and
%      jacobian_times against the assembled matrix, with time constants
%      spread over a factor of four, for every kind of synapse and one,
%      two and three cell types. The row identity: the x rows are the
%      scalar model's rows times tau_0 / tau_i and every other row is
%      identical (the drift and the Jacobian).
%   D. The dynamics. Uncoupled neurons relax as 1 - exp(-t / tau_i) and
%      have the stationary variance sigma_u^2 / (2 tau_i). The release
%      kick moves x_i by (W dTheta)_i / tau_i. Each Euler step's noise
%      increment is (sigma_u / tau_i) sqrt(dt) xi_i.
%   F. The draw: log-normal about the nominal, seeded, leaving every other
%      draw alone; the explicit vector; refusals; a time constant too
%      short for the step.
%   Guards. Code that assumes one time constant refuses a vector.
%
% The two-disconnected-halves network and the Lyapunov estimators on
% networks with a spread are in test_tau_d_two_halves and
% test_tau_d_lyapunov.
%
% Prints PASS/FAIL per check and a final banner. Assumes setup_paths has
% run. No pool.
%
% See also: SRNNCellTypePairs, SRNNPairsTestAccess, test_tau_d_two_halves,
%           test_tau_d_lyapunov, test_SRNNCellTypePairs_tau_a_spread

fprintf('=== Testing the per-neuron dendritic time constant of SRNNCellTypePairs ===\n\n');
all_passed = true;
rng_at_entry = rng;
restore_rng = onCleanup(@() rng(rng_at_entry));
warn_at_entry = warning;
restore_warn = onCleanup(@() warning(warn_at_entry));

%% B. A uniform vector is the scalar
fprintf('--- B. A uniform vector is the scalar (regression networks) ---\n');
P = 'regression_pairs_noStim_noise0p025_dualStd_3cond';
[~, ~, conditions] = srnn_param_preset(P);
cond_names = cellfun(@(c) c.name, conditions, 'UniformOutput', false);
run_args = {'rng_seeds', [5 6], 'T_range', [0 3], 'fs', 200, 'store_full_state', true, ...
    'lya_method', 'topk', 'lya_K', 6, 'lya_K_auto', false, 'lya_dt', 0.05, ...
    'lya_T_interval', [1.5 3], 'lya_warmup', 1, 'verbose', 'near-none'};
integrators = struct('name', {'rk4, noise off', 'sra1, noise on', 'sra1, release noise'}, ...
    'args', {{'sigma_u_noise', 0, 'ode_solver', 'rk4'}, {'ode_solver', 'sra1'}, ...
             {'ode_solver', 'sra1', 'release_rate', 0.01, 'release_sigma', 0.007}});
probe = build_from_preset(P, cond_names{1}, run_args{:});    % for n and the nominal tau_d
d = struct('n', probe.n, 'tau_d', probe.tau_d);
variants = struct('name', {'tau_d_values = tau_d * ones(n, 1)', 'tau_d_spread = 0'}, ...
    'args', {{'tau_d_values', d.tau_d * ones(d.n, 1)}, {'tau_d_spread', 0}});
for i = 1:numel(cond_names)
    for s = 1:numel(integrators)
        ref = fingerprint(build_from_preset(P, cond_names{i}, run_args{:}, integrators(s).args{:}));
        for v = 1:numel(variants)
            m = build_from_preset(P, cond_names{i}, run_args{:}, integrators(s).args{:}, variants(v).args{:});
            is_vector = v == 1;
            ok_shape = isequal(isempty(m.tau_d_vector), ~is_vector) && ...
                isequal(size(m.cached_params.tau_d), [1 + is_vector * (d.n - 1), 1]);
            got = fingerprint(m);
            [same, where] = same_fingerprint(ref, got);
            all_passed = check(sprintf('%-13s %-20s %s: identical to the scalar%s', cond_names{i}, ...
                integrators(s).name, variants(v).name, where), same && ok_shape) && all_passed;
        end
    end
end
% Benettin and QR, on the reduced network the ultrarapid tier uses for them.
small = {'n', 20, 'indegree', 5, 'F_tracks_network', true, 'rng_seeds', [5 6], ...
    'T_range', [0 3], 'fs', 200, 'lya_T_interval', [1.5 3], 'lya_warmup', 1, 'verbose', 'near-none'};
methods_ = struct('name', {'benettin', 'qr'}, 'args', {{'ode_solver', 'sra1', 'lya_method', 'benettin'}, ...
    {'sigma_u_noise', 0, 'ode_solver', 'rk4', 'lya_method', 'qr'}});
for i = [1, numel(cond_names)]
    for k = 1:numel(methods_)
        a = build_from_preset(P, cond_names{i}, small{:}, methods_(k).args{:}); a.run();
        b = build_from_preset(P, cond_names{i}, small{:}, methods_(k).args{:}, ...
            'tau_d_values', d.tau_d * ones(20, 1)); b.run();
        all_passed = check(sprintf('%-13s %-8s on n = 20: lya_results identical to the scalar', ...
            cond_names{i}, methods_(k).name), isequaln(a.lya_results, b.lya_results)) && all_passed;
    end
end

%% C. The Jacobian
fprintf('\n--- C. The Jacobian with time constants spread over a factor of four ---\n');
cases = jacobian_cases();
worst_fd = 0; worst_jt = 0;
for k = 1:size(cases, 1)
    make = cases{k, 2};
    m0 = make({});                                  % the scalar model, for n and the row identity
    n = m0.n;
    rng(100 + k, 'twister');
    tau = 0.05 .* 4 .^ rand(n, 1);                  % 0.05 to 0.2 s, 10 to 40 steps at fs = 200
    m = make({'tau_d_values', tau});
    m.build(); m.run();
    m0.build(); m0.run();
    p = m.cached_params;   p.u_interpolant = m.u_interpolant;
    p0 = m0.cached_params; p0.u_interpolant = m0.u_interpolant;
    N = size(m.S_out, 2);
    x_rows = p.state_layout.x;
    other = setdiff(1:N, x_rows);
    scale_rows = m0.tau_d ./ tau;
    e_fd = 0; e_jt = 0; e_row = 0; e_drift = 0; other_same = true;
    for idx = round(size(m.S_out, 1) * [0.3 0.65 1.0])
        S = m.S_out(idx, :)';
        J = SRNNCellTypePairs.compute_Jacobian_fast(S, p);
        Jfd = SRNNCellTypePairs.finite_difference_jacobian(S, p, 1e-6);
        e_fd = max(e_fd, full(max(abs(J - Jfd), [], 'all')) / full(max(abs(J), [], 'all')));
        Y = randn(N, 7);
        JY = J * Y;
        e_jt = max(e_jt, max(abs(SRNNCellTypePairs.jacobian_times(S, Y, p) - JY), [], 'all') / max(abs(JY), [], 'all'));
        % The row identity against the scalar model at the same state.
        J0 = SRNNCellTypePairs.compute_Jacobian_fast(S, p0);
        e_row = max(e_row, full(max(abs(J(x_rows, :) - scale_rows .* J0(x_rows, :)), [], 'all')) / ...
            full(max(abs(J(x_rows, :)), [], 'all')));
        f = SRNNCellTypePairs.dynamics_fast(0, S, p);
        f0 = SRNNCellTypePairs.dynamics_fast(0, S, p0);
        e_drift = max(e_drift, max(abs(f(x_rows) - scale_rows .* f0(x_rows))) / max(abs(f(x_rows))));
        other_same = other_same && isequal(J(other, :), J0(other, :)) && isequal(f(other), f0(other));
    end
    worst_fd = max(worst_fd, e_fd); worst_jt = max(worst_jt, e_jt);
    all_passed = check(sprintf('%-34s N = %3d: analytic vs finite differences (rel %.1e)', cases{k, 1}, N, e_fd), ...
        e_fd < 1e-7) && all_passed;
    all_passed = check(sprintf('%-34s          jacobian_times vs J * Y (rel %.1e)', '', e_jt), e_jt < 1e-12) && all_passed;
    all_passed = check(sprintf(['%-34s          x rows = scalar rows x tau_0 / tau_i (J rel %.1e, drift rel %.1e); ' ...
        'other rows identical'], '', e_row, e_drift), e_row < 1e-13 && e_drift < 1e-13 && other_same) && all_passed;
end
fprintf('  (largest analytic-vs-finite-difference error %.2e, largest jacobian_times error %.2e, relative)\n', ...
    worst_fd, worst_jt);

% The diagonal: trace(J) contains -sum_i 1 / tau_i.
m = cases{1, 2}({'tau_d_values', 0.05 .* 4 .^ linspace(0, 1, 24)'});
m.build();
p = m.cached_params; p.u_interpolant = m.u_interpolant;
p_w0 = p; p_w0.W = sparse(m.n, m.n);
J = SRNNCellTypePairs.compute_Jacobian_fast(m.S0, p_w0);
x_rows = p.state_layout.x;
e = abs(full(sum(diag(J(x_rows, x_rows)))) + sum(1 ./ m.tau_d_vector)) / sum(1 ./ m.tau_d_vector);
all_passed = check(sprintf('with W = 0 the x block is diagonal and its trace is -sum 1/tau_i (rel %.1e)', e), ...
    e < 1e-14 && isdiag(J(x_rows, x_rows))) && all_passed;

%% D. The dynamics
fprintf('\n--- D. The dynamics ---\n');
% D8a. Uncoupled neurons, a constant input from rest.
n = 30;
tau = 0.05 .* 4 .^ linspace(0, 1, n)';
tau = tau(randperm_fixed(n));
u = linspace(0.2, 1, n)';
m = plain_net(n, 'tau_d_values', tau, 'x0_std', 0, 'ode_solver', 'rk4', 'T_range', [0 1], 'fs', 400);
m.set_input_for_test(repmat(u, 1, numel(m.t_ex)));
m.run();
x = m.S_out(:, m.cached_params.state_layout.x)';
x_exact = u .* (1 - exp(-m.t_out(:)' ./ tau));
e = max(abs(x - x_exact), [], 'all') / max(u);
all_passed = check(sprintf('uncoupled, constant input, rk4: x_i(t) = u_i (1 - exp(-t / tau_i)) (max error %.1e of the largest input)', e), ...
    e < 1e-7) && all_passed;
% The same with every neuron given the nominal must NOT match (the test can fail).
m_nom = plain_net(n, 'x0_std', 0, 'ode_solver', 'rk4', 'T_range', [0 1], 'fs', 400);
m_nom.set_input_for_test(repmat(u, 1, numel(m_nom.t_ex))); m_nom.run();
e_nom = max(abs(m_nom.S_out(:, m_nom.cached_params.state_layout.x)' - x_exact), [], 'all') / max(u);
all_passed = check(sprintf('...and the scalar model does not satisfy it (max error %.2f)', e_nom), e_nom > 0.1) && all_passed;

% D8b. The stationary variance under noise.
n = 200;
rng(7, 'twister');
tau = 0.05 .* 4 .^ rand(n, 1);
sigma_u = 0.1;
T_end = 100;
m = plain_net(n, 'tau_d_values', tau, 'x0_std', 0, 'ode_solver', 'sra1', 'sigma_u_noise', sigma_u, ...
    'T_range', [0 T_end], 'fs', 400);
m.run();
keep = m.t_out >= 2;
v = var(m.S_out(keep, m.cached_params.state_layout.x), 0, 1)';
v_expected = sigma_u ^ 2 ./ (2 .* tau);
n_eff = (T_end - 2) ./ (2 .* tau);                         % independent samples of an OU process
z = (v ./ v_expected - 1) ./ sqrt(2 ./ n_eff);
coef = polyfit(log(tau), log(v), 1);
pooled = mean(v ./ v_expected);
pooled_se = sqrt(mean(2 ./ n_eff) / n);
fprintf('  (variance: slope of log var on log tau %.4f; pooled ratio to sigma_u^2/(2 tau_i) %.4f, se %.4f; worst neuron %.1f se)\n', ...
    coef(1), pooled, pooled_se, max(abs(z)));
all_passed = check('stationary variance of x_i is sigma_u^2 / (2 tau_i): every neuron within 5 standard errors', ...
    max(abs(z)) < 5) && all_passed;
all_passed = check('...the pooled ratio is 1 within 4 standard errors and the log-log slope is -1 within 0.05', ...
    abs(pooled - 1) < 4 * pooled_se && abs(coef(1) + 1) < 0.05) && all_passed;
all_passed = check('sigma_x_raw and x_noise_std are n x 1: sigma_u / tau_i and sigma_u / sqrt(2 tau_i)', ...
    isequal(m.sigma_x_raw, sigma_u ./ tau) && isequal(m.x_noise_std, sigma_u ./ sqrt(2 .* tau))) && all_passed;

% D11. The noise increment of each Euler step.
n = 24;
tau = 0.05 .* 4 .^ linspace(0, 1, n)';
m = plain_net(n, 'tau_d_values', tau, 'x0_std', 0.1, 'ode_solver', 'euler', 'sigma_u_noise', 0.2, ...
    'T_range', [0 0.5], 'fs', 400);
m.run();
m.build_noise_for_test();
xi1 = m.noise_increments.xi1;
dt = 1 / m.fs;
x = m.S_out(:, m.cached_params.state_layout.x)';
increment = x(:, 2:end) - (x(:, 1:end - 1) + dt .* (-x(:, 1:end - 1) ./ tau));
expected = (0.2 ./ tau) .* sqrt(dt) .* xi1;
e = max(abs(increment - expected), [], 'all') / max(abs(expected), [], 'all');
all_passed = check(sprintf('Euler: each step''s noise increment is (sigma_u / tau_i) sqrt(dt) xi_i (rel %.1e)', e), ...
    e < 1e-12) && all_passed;
e_nom = max(abs(increment - (0.2 / m.tau_d) .* sqrt(dt) .* xi1), [], 'all') / max(abs(expected), [], 'all');
all_passed = check(sprintf('...and not the nominal coefficient (rel %.2f)', e_nom), e_nom > 0.1) && all_passed;

% D10. The release kick.
sc = struct();
sc.E.E.std = struct('model', 'chain', 'tau_rec', [2 5], 'tau_rel', 0.25, 'n2', 2);
sc.E.I.std = struct('tau_rec', 1, 'tau_rel', 0.3);
sc.I.E.std = struct('tau_rec', [0.5 2], 'tau_rel', 0.4);
kick_args = {'synapse_config', sc, 'release_rate', [0.02 0.01], 'release_sigma', [0.01 0.005], ...
    'ode_solver', 'sra1', 'T_range', [0 1], 'fs', 200, 'tau_a', {[0.25 2], 1}, 'c', [0.2 0.1], ...
    'self_feedback', [0.1 0]};
n = 24;
rng(11, 'twister');
tau = 0.05 .* 4 .^ rand(n, 1);
m = pair_net(n, kick_args{:}, 'tau_d_values', tau); m.build(); m.run();
m0 = pair_net(n, kick_args{:}); m0.build();
p = m.cached_params; p0 = m0.cached_params;
S = m.S_out(end, :)';
rng(12, 'twister');
dRc = 0.02 .* (rand(n, 1) - 0.3);
S1 = SRNNCellTypePairs.release_kick(S, dRc, p);
S1_0 = SRNNCellTypePairs.release_kick(S, dRc, p0);
x_rows = p.state_layout.x;
other = setdiff(1:numel(S), x_rows);
dx = S1(x_rows) - S(x_rows);
dx0 = S1_0(x_rows) - S(x_rows);
kicked = SRNNCellTypePairs.released_by_kick(S1', dRc, p);
to_x = zeros(n, 1);
for pre = 1:2
    for post = 1:2
        to_x(p.type_indices{post}) = to_x(p.type_indices{post}) + ...
            p.W(p.type_indices{post}, p.type_indices{pre}) * ...
            kicked.(p.cell_type_names{pre}).(p.cell_type_names{post});
    end
end
e_kick = max(abs(dx - to_x ./ tau)) / max(abs(dx));
e_ratio = max(abs(dx - dx0 .* (m0.tau_d ./ tau))) / max(abs(dx));
all_passed = check(sprintf(['release kick: x_i moves by (W dTheta)_i / tau_i, dTheta recovered from the kicked state ' ...
    '(rel %.1e); it is the scalar kick x tau_0 / tau_i (rel %.1e); the pools move identically'], e_kick, e_ratio), ...
    e_kick < 1e-11 && e_ratio < 1e-11 && max(abs(dx)) > 0 && isequal(S1(other), S1_0(other))) && all_passed;

%% F. The draw
fprintf('\n--- F. The draw ---\n');
three = @(varargin) SRNNCellTypePairs('n', 1200, 'indegree', 20, 'n_cellTypes', 3, ...
    'cell_type_names', {'E', 'P', 'S'}, 'f', [1/3 1/3 1/3], 'mu_tilde_relative', [3 -4 -3], ...
    'sigma_tilde_relative', [1 1 1], 'tau_a', {[0.25 2], 1, []}, 'c', [0.1 0.05 0], ...
    'rng_seeds', [21 22], 'T_range', [0 1], 'fs', 400, 'verbose', 'near-none', varargin{:});
spread = [0.2 0.5 0];
m = three('tau_d_spread', spread); m.build();
lt = log(m.tau_d_vector ./ m.tau_d);
ok = true; parts = cell(1, 3);
for q = 1:3
    idx = m.type_indices{q}; nq = numel(idx);
    if spread(q) == 0
        ok = ok && all(m.tau_d_vector(idx) == m.tau_d);
        parts{q} = 'exactly nominal';
    else
        z_mean = mean(lt(idx)) / (spread(q) / sqrt(nq));
        z_std = (std(lt(idx)) - spread(q)) / (spread(q) / sqrt(2 * nq));
        ok = ok && abs(z_mean) < 4 && abs(z_std) < 4;
        parts{q} = sprintf('mean %+.4f (%.1f se), std %.4f (%.1f se)', mean(lt(idx)), z_mean, std(lt(idx)), z_std);
    end
end
all_passed = check(sprintf('log(tau_i / tau_d) by type, spread [0.2 0.5 0]: %s', strjoin(parts, '; ')), ok) && all_passed;
all_passed = check('tau_d_vector is n x 1, positive; params.tau_d is that vector and params.tau_d_vec equals it', ...
    isequal(size(m.tau_d_vector), [1200 1]) && all(m.tau_d_vector > 0) && ...
    isequal(m.cached_params.tau_d, m.tau_d_vector) && isequal(m.cached_params.tau_d_vec, m.tau_d_vector)) && all_passed;

m_off = three(); m_off.build();
all_passed = check('off: tau_d_vector empty, params.tau_d the scalar, params.tau_d_vec the scalar replicated', ...
    isempty(m_off.tau_d_vector) && isequal(m_off.cached_params.tau_d, 0.1) && ...
    isequal(m_off.cached_params.tau_d_vec, 0.1 * ones(1200, 1)) && isequal(m_off.tau_d_spread, [0 0 0])) && all_passed;

het = {'sigma_S_c', 0.05, 'tau_a_spread', 0.2, 'std_spread', 0.2, ...
    'synapse_config', struct('E', struct('E', struct('std', struct('tau_rec', 1, 'tau_rel', 0.5))))};
A = three(het{:}); A.build();
B = three(het{:}, 'tau_d_spread', spread); B.build();
ok = isequal(A.W, B.W) && isequal(A.S_c_vec, B.S_c_vec) && isequal(A.tau_a_matrix, B.tau_a_matrix) && ...
    isequal(A.std_draws, B.std_draws) && isequal(A.S0, B.S0) && isequal(A.u_ex, B.u_ex) && ...
    ~isempty(A.S_c_vec) && ~isempty(A.tau_a_matrix) && ~isempty(A.std_draws) && isempty(A.tau_d_vector);
all_passed = check('the spread on or off: W, the setpoints, the SFA ladders, the synapse draws, S0 and the input are identical', ok) && all_passed;
all_passed = check('...and the draw is the one the model without the other spreads makes', ...
    isequal(B.tau_d_vector, m.tau_d_vector)) && all_passed;

% The draw itself must leave the global stream where it was. Inside build()
% the stimulus reseeds the stream afterwards, so the comparison above does
% not see a draw that moved it (a mutation check found that, 2026-12-09).
mt = pair_net(24, 'tau_d_spread', 0.3);
rng(99, 'twister'); randn(3, 1);
before = rng;
mt.build_tau_d_for_test();
after = rng;
all_passed = check('the draw leaves the global random stream exactly where it was', ...
    isequal(before, after) && numel(mt.tau_d_vector) == 24) && all_passed;

m2 = three('tau_d_spread', spread); m2.build();
m3 = three('tau_d_spread', spread, 'rng_seeds', [23 22]); m3.build();
m4 = three('tau_d_spread', spread, 'rng_seeds', [23 22], 'tau_d_seed', 21 + 67867967); m4.build();
all_passed = check('the same seed gives the same vector; another network seed another; tau_d_seed pins it (default rng_seeds(1) + 67867967)', ...
    isequal(m2.tau_d_vector, m.tau_d_vector) && ~isequal(m3.tau_d_vector, m.tau_d_vector) && ...
    isequal(m4.tau_d_vector, m.tau_d_vector)) && all_passed;
m5 = three('tau_d_spread', [0.2 0 0.3]); m5.build();
all_passed = check('a type''s values do not depend on the other types'' spreads', ...
    isequal(m5.tau_d_vector(m5.type_indices{1}), m.tau_d_vector(m.type_indices{1})) && ...
    all(m5.tau_d_vector(m5.type_indices{2}) == 0.1)) && all_passed;
m6 = three('tau_d_spread', 0.25); m6.build();
all_passed = check('a scalar spread is broadcast to every type', isequal(m6.tau_d_spread, [0.25 0.25 0.25])) && all_passed;
m7 = three('tau_d_spread', spread, 'tau_d', 0.2); m7.build();
all_passed = check('the nominal is the scale: tau_d = 0.2 gives the same draw times two', ...
    max(abs(m7.tau_d_vector ./ m.tau_d_vector - 2)) < 1e-14) && all_passed;

explicit = 0.05 + 0.1 * (1:1200)' / 1200;
m8 = three('tau_d_values', explicit', 'tau_d_spread', spread); m8.build();
all_passed = check('tau_d_values overrides the draw (a row is taken as a column)', ...
    isequal(m8.tau_d_vector, explicit)) && all_passed;

small_net = @(varargin) pair_net(24, 'T_range', [0 1], 'fs', 400, varargin{:});
bad = {'a wrong length', ones(23, 1) * 0.1; 'a zero', [0; 0.1 * ones(23, 1)]; ...
    'a negative value', [-0.1; 0.1 * ones(23, 1)]; 'a NaN', [NaN; 0.1 * ones(23, 1)]; ...
    'an Inf', [Inf; 0.1 * ones(23, 1)]; 'a complex value', [0.1 + 0.1i; 0.1 * ones(23, 1)]; ...
    'a matrix', 0.1 * ones(12, 2); 'text', 'abc'};
for k = 1:size(bad, 1)
    all_passed = check(sprintf('tau_d_values with %s is refused (InvalidParams)', bad{k, 1}), ...
        throws_id(@() small_net('tau_d_values', bad{k, 2}), 'SRNNCellTypePairs:InvalidParams')) && all_passed;
end
bad = {'tau_d_spread', -0.1; 'tau_d_spread', [0.1 0.1 0.1]; 'tau_d_spread', NaN; 'tau_d_spread', Inf; ...
    'tau_d_seed', [1 2]; 'tau_d_seed', NaN; 'tau_d', [0.1 0.2]; 'tau_d', 0.1 * ones(24, 1); ...
    'tau_d', 0; 'tau_d', -0.1};
for k = 1:size(bad, 1)
    all_passed = check(sprintf('%s = %s is refused (InvalidParams)', bad{k, 1}, mat2str(bad{k, 2}(1:min(end, 3)))), ...
        throws_id(@() small_net(bad{k, 1}, bad{k, 2}), 'SRNNCellTypePairs:InvalidParams')) && all_passed;
end
m = small_net('tau_d_spread', 0.2); m.build();
m.n = 30;
stale = throws_id(@() m.get_params(), 'SRNNCellTypePairs:StaleTauD');
m.input_config.intrinsic_drive = [];
m.build();
all_passed = check('a model whose n changed after build() errors StaleTauD from get_params until it is built again', ...
    stale && numel(m.tau_d_vector) == 30) && all_passed;

% F14. A time constant too short for the step (dt = 1/400 s).
dt = 1 / 400;
base_tau = 0.1 * ones(24, 1);
at = @(value) [value; base_tau(2:end)];
all_passed = check('a tau_i equal to dt is refused (TauDTooShort)', ...
    throws_id(@() build(small_net('tau_d_values', at(dt))), 'SRNNCellTypePairs:TauDTooShort')) && all_passed;
all_passed = check('a tau_i below dt is refused (TauDTooShort)', ...
    throws_id(@() build(small_net('tau_d_values', at(0.5 * dt))), 'SRNNCellTypePairs:TauDTooShort')) && all_passed;
[warned, built] = warns_id(@() build(small_net('tau_d_values', at(3 * dt))), 'SRNNCellTypePairs:TauDShort');
all_passed = check('a tau_i of 3 dt builds with the warning TauDShort', warned && built) && all_passed;
[warned, built] = warns_id(@() build(small_net('tau_d_values', at(5 * dt))), 'SRNNCellTypePairs:TauDShort');
all_passed = check('a tau_i of exactly 5 dt builds without it', ~warned && built) && all_passed;
all_passed = check('a spread too wide for the step is refused, not clipped (spread 3 at fs = 100: the smallest draw is 4 ms)', ...
    throws_id(@() build(small_net('tau_d_spread', 3, 'fs', 100)), 'SRNNCellTypePairs:TauDTooShort')) && all_passed;
[warned, built] = warns_id(@() build(small_net('tau_d', 0.002)), 'SRNNCellTypePairs:TauDShort');
all_passed = check('the scalar tau_d alone is not checked (tau_d = 0.002 < dt builds silently, as before)', ...
    ~warned && built) && all_passed;

%% Guards
fprintf('\n--- Guards: code that assumes one time constant ---\n');
id = 'SRNNCellTypePairs:PerNeuronTauDUnsupported';
m_on = small_net('tau_d_spread', 0.2, 'T_range', [0 0.5], 'store_full_state', true, 'lya_method', 'none', ...
    'ode_solver', 'rk4'); m_on.build(); m_on.run();
m_off = small_net('T_range', [0 0.5], 'store_full_state', true, 'lya_method', 'none', 'ode_solver', 'rk4');
m_off.build(); m_off.run();
all_passed = check('plot_W_spectrum refuses a per-neuron tau_d', throws_id(@() m_on.plot_W_spectrum(), id)) && all_passed;
% Item 12 of docs/TAU_D_SPREAD_DEFINITIONS.md (Tom, 2026-12-18): the
% uniform-disk reference is at the nominal tau_d, said so; it no longer refuses.
disk_on = frozen_gain_disk_at_states(m_on, size(m_on.S_out, 1));
all_passed = check('frozen_gain_disk_at_states: the nominal tau_d with a spread (item 12, said in tau_d_nominal), and as before without', ...
    disk_on.tau_d == m_on.tau_d && isfield(disk_on, 'tau_d_nominal') && ...
    runs(@() frozen_gain_disk_at_states(m_off, size(m_off.S_out, 1)))) && all_passed;
all_passed = check('compute_J_eff refuses a params struct with a vector tau_d', ...
    throws_id(@() compute_J_eff(m_on.S_out(end, :)', m_on.cached_params), id)) && all_passed;
esn_args = {'n', 24, 'indegree', 8, 'n_cellTypes', 2, 'cell_type_names', {'E', 'I'}, 'f', [0.5 0.5], ...
    'mu_tilde_relative', [3 -4], 'sigma_tilde_relative', [1 1], 'fs', 200, 'ode_solver', 'rk4', ...
    'T_wash', 200, 'T_train', 400, 'T_test', 200, 'verbose', 'near-none'};
% Item 14 (Tom, 2026-12-18): the reservoir runs with a time constant per
% neuron (its hold, cutoff and release filter at the nominal tau_d; the
% memory stages' test is test_tau_d_spread_stages).
all_passed = check('SRNN_ESN_reservoir builds with a spread and with explicit values (item 14), and without', ...
    runs(@() build(SRNN_ESN_reservoir(esn_args{:}, 'tau_d_spread', 0.2))) && ...
    runs(@() build(SRNN_ESN_reservoir(esn_args{:}, 'tau_d_values', 0.1 * ones(24, 1)))) && ...
    runs(@() build(SRNN_ESN_reservoir(esn_args{:})))) && all_passed;
all_passed = check('require_scalar_tau_d accepts a scalar', ...
    runs(@() SRNNCellTypePairs.require_scalar_tau_d(0.1, 'test'))) && all_passed;

fprintf('\n');
if all_passed
    fprintf('ALL TESTS PASSED\n');
else
    fprintf('SOME TESTS FAILED!\n');
end

%% ------------------------------------------------------------------------
function f = fingerprint(m)
% What a run produced and the four functions at three states, for an
% exact comparison of two models.
if ~m.has_run; m.run(); end
p = m.cached_params;
p.u_interpolant = m.u_interpolant;
N = size(m.S_out, 2);
Y = cos((1:N)' * (1:4)) / sqrt(N);
f = struct();
f.W = m.W; f.S0 = m.S0; f.S_out = m.S_out;
f.lya = drop_timing(m.lya_results);
f.sigma_matches = isequal(m.sigma_x_raw(:) .* ones(m.n, 1), (m.sigma_u_noise / m.tau_d) .* ones(m.n, 1));
idx = round(size(m.S_out, 1) * [0.4 0.7 1.0]);
dRc = 0.01 .* cos((1:m.n)');
for k = 1:numel(idx)
    S = m.S_out(idx(k), :)';
    f.J{k} = SRNNCellTypePairs.compute_Jacobian_fast(S, p);
    f.JY{k} = SRNNCellTypePairs.jacobian_times(S, Y, p);
    f.dS{k} = SRNNCellTypePairs.dynamics_fast(m.t_out(idx(k)), S, p);
    if any(p.release_sigma > 0)
        f.kick{k} = SRNNCellTypePairs.release_kick(S, dRc, p);
    end
end
end

function [same, where] = same_fingerprint(a, b)
names = fieldnames(a);
differs = names(~cellfun(@(nm) isequaln(a.(nm), b.(nm)), names));
same = isempty(differs) && a.sigma_matches && b.sigma_matches;
if same
    where = '';
else
    where = sprintf(' [differs: %s]', strjoin(differs', ', '));
end
end

function s = drop_timing(s)
if ~isstruct(s); return; end
s = rmfield(s, intersect(fieldnames(s), {'seconds', 'run_duration', 'elapsed', 'wall_time'}));
end

function m = pair_net(n, varargin)
% Two cell types, test access (W, S0, input and noise can be replaced).
m = SRNNPairsTestAccess('n', n, 'indegree', 8, 'n_cellTypes', 2, 'cell_type_names', {'E', 'I'}, ...
    'f', [0.5 0.5], 'mu_tilde_relative', [3 -4], 'sigma_tilde_relative', [1 1], ...
    'level_of_chaos', 1.5, 'rng_seeds', [31 32], 'lya_method', 'none', ...
    'store_full_state', true, 'verbose', 'near-none', varargin{:});
end

function m = plain_net(n, varargin)
% Uncoupled neurons, built: two cell types, no adaptation, no synaptic
% dynamics, W = 0 and no input.
m = pair_net(n, 'tau_a', {[], []}, 'c', [0 0], varargin{:});
m.build();
m.set_W_for_test(sparse(n, n));
m.set_input_for_test(zeros(n, numel(m.t_ex)));
end

function cases = jacobian_cases()
% Every kind of synapse the class has, and one, two and three cell types.
% Each row: a label and a function of extra constructor arguments.
run = {'T_range', [0 1.5], 'fs', 200, 'ode_solver', 'rk4', 'lya_method', 'none', ...
    'store_full_state', true, 'verbose', 'near-none'};
two = @(extra, varargin) SRNNCellTypePairs('n', 24, 'indegree', 8, 'n_cellTypes', 2, ...
    'cell_type_names', {'E', 'I'}, 'f', [0.5 0.5], 'mu_tilde_relative', [3 -4], ...
    'sigma_tilde_relative', [1 1], 'level_of_chaos', 1.5, 'rng_seeds', [41 42], run{:}, varargin{:}, extra{:});
prod1 = struct('tau_rec', 1, 'tau_rel', 0.4);
prod2 = struct('tau_rec', [0.5 2], 'tau_rel', [0.3 0.6]);
chain = struct('model', 'chain', 'tau_rec', [2 5], 'tau_rel', 0.25, 'n2', 2);
fac = struct('tau_dec', 0.5, 'tau_fac', 0.25, 'G', 2);
fac_chain = struct('model', 'chain', 'tau_dec', 1.5, 'tau_fac', 0.25, 'G', 5, 'tau_h', 0.5);
on_EE = @(route) struct('E', struct('E', route, 'I', route), 'I', struct('E', route));
cases = { ...
    'two types, no adaptation',            @(x) two(x, 'tau_a', {[], []}, 'c', [0 0]); ...
    'SFA, one timescale',                  @(x) two(x, 'tau_a', {1, 0.5}, 'c', [0.3 0.2]); ...
    'SFA, three timescales (spread)',      @(x) two(x, 'tau_a', {[0.25 1.5 8], [0.5 2]}, 'c', [0.3 0.2], 'tau_a_spread', 0.2); ...
    'depression, one pool',                @(x) two(x, 'synapse_config', on_EE(struct('std', prod1))); ...
    'depression, two pools',               @(x) two(x, 'synapse_config', on_EE(struct('std', prod2)), 'tau_a', {[0.25 2], []}, 'c', [0.2 0]); ...
    'depression, chain',                   @(x) two(x, 'synapse_config', on_EE(struct('std', chain))); ...
    'facilitation',                        @(x) two(x, 'synapse_config', on_EE(struct('stf', fac))); ...
    'release-coupled facilitation, trace', @(x) two(x, 'synapse_config', on_EE(struct('std', chain, 'stf', fac_chain))); ...
    'spontaneous release rate, chain',     @(x) two(x, 'synapse_config', on_EE(struct('std', chain)), 'release_rate', [0.02 0.01]); ...
    'per-neuron setpoints and synapses',   @(x) two(x, 'synapse_config', on_EE(struct('std', prod2)), 'sigma_S_c', 0.05, 'std_spread', 0.2, 'tau_a', {[0.25 2], 1}, 'c', [0.2 0.1]); ...
    'one cell type',                       @(x) SRNNCellTypePairs('n', 16, 'indegree', 6, 'n_cellTypes', 1, ...
        'cell_type_names', {'E'}, 'f', 1, 'mu_tilde_relative', 0, 'sigma_tilde_relative', 1, ...
        'level_of_chaos', 1.5, 'tau_a', {[0.5 2]}, 'c', 0.2, 'rng_seeds', [43 44], ...
        'synapse_config', struct('E', struct('E', struct('std', prod1))), run{:}, x{:}); ...
    'three cell types, nine routes',       @(x) SRNNCellTypePairs('n', 24, 'indegree', 8, 'n_cellTypes', 3, ...
        'cell_type_names', {'E', 'P', 'S'}, 'f', [0.5 0.25 0.25], 'mu_tilde_relative', [3 -4 -3], ...
        'sigma_tilde_relative', [1 1 1], 'tau_a', {[0.25 2], 1, []}, 'c', [0.1 0.05 0], ...
        'synapse_config', nine_kinds(), 'rng_seeds', [11 12], run{:}, x{:})};
end

function sc = nine_kinds()
% Nine routes of nine kinds (as test_stf_chain_model has them).
chain_E = struct('model', 'chain', 'tau_rec', [2 5], 'tau_rel', 0.25, 'n2', 2);
chain_P = struct('model', 'chain', 'tau_rec', [1 3], 'tau_rel', 0.3, 'n2', 1.5);
fac_E = struct('model', 'chain', 'tau_dec', 1.5, 'tau_fac', 0.25, 'G', 5);
fac_P = struct('model', 'chain', 'tau_dec', 0.9, 'tau_fac', 0.4, 'G', 2.86);
with_h = @(cfg, tau_h) setfield(cfg, 'tau_h', tau_h);
sc = struct();
sc.E.E.std = chain_E;
sc.E.E.stf = with_h(fac_E, 0.5);
sc.E.P.std = struct('tau_rec', 2, 'tau_rel', 0.25);
sc.E.P.stf = fac_E;
sc.E.S.stf = with_h(fac_E, 0.5);
sc.P.E.std = chain_P;
sc.P.E.stf = fac_P;
sc.P.E.scale = 1.3;
sc.P.P.std = struct('tau_rec', 1.5, 'tau_rel', 0.3);
sc.P.P.stf = with_h(fac_P, 0.2);
sc.P.S.stf = fac_P;
sc.S.E.std = chain_E;
sc.S.P.std = struct('tau_rec', 2, 'tau_rel', 0.25);
sc.S.P.stf = struct('tau_dec', [1.5 4], 'tau_fac', [0.25 1], 'G', [3 1.5]);
end

function idx = randperm_fixed(n)
% A fixed permutation, so neuron order and time-constant order differ.
state = rng;
rng(5, 'twister');
idx = randperm(n);
rng(state);
end

function m = build(m)
m.build();
end

function tf = runs(fn)
try
    fn();
    tf = true;
catch err
    fprintf('    (unexpected error: %s)\n', err.message);
    tf = false;
end
end

function tf = throws_id(fn, id)
try
    fn();
    tf = false;
catch err
    tf = strcmp(err.identifier, id);
    if ~tf
        fprintf('    (expected %s, got %s: %s)\n', id, err.identifier, err.message);
    end
end
end

function [warned, completed] = warns_id(fn, id)
% Whether FN raised the warning ID, and whether it ran to the end.
lastwarn('', '');
completed = true;
try
    evalc('fn()');                  % evalc keeps the warning off the test's output
catch err
    completed = false;
    fprintf('    (unexpected error: %s)\n', err.message);
end
[~, last_id] = lastwarn;
warned = strcmp(last_id, id);
end

function passed = check(name, condition)
if condition
    fprintf('  %s: PASS\n', name);
    passed = true;
else
    fprintf('  %s: FAIL\n', name);
    passed = false;
end
end
