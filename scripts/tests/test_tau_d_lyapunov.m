% test_tau_d_lyapunov.m
%
% The three Lyapunov estimators on networks with a per-neuron dendritic
% time constant (tau_d_spread; docs/notes/Per_neuron_tau_d_design.md,
% tests C7 and E12). None of the three contains tau_d: Benettin
% re-integrates dynamics_fast, 'qr' integrates the variational equation
% with compute_Jacobian_fast, 'topk' propagates a basis with
% jacobian_times. So with a spread they must still agree with each other,
% and with the divergence of the flow.
%
% Networks (the weights of the paper's mu8p25 preset at small size, as
% test_lyapunov_topk uses it, with tau_d_spread = 0.3 on both cell types,
% nominal tau_d = 0.1 s):
%   chaotic   'no_adaptation', n = 40, gain 1.5, seeds [21 22], logistic
%             (measured 2026-12-09 over [8, 20] s: lambda_1 = +0.79 by all
%             three, two positive exponents)
%   stable    'no_adaptation', n = 40, seeds [1 2], logistic
%   adapting  'sfa3_std2', n = 20 (N = 160): SFA with three timescales and
%             dual depression, per-neuron setpoints, the preset's
%             piecewise nonlinearity, stable
%
% WHY THE FIRST TWO ARE LOGISTIC, AND WHY THE WARMUP IS 8 s. Two wrong
% turns, both about the estimators and neither about tau_d:
%   - With the preset's 'piecewise' nonlinearity the three estimators
%     disagree at these sizes with or without a spread (n = 40, no
%     adaptation, window [8, 16] s: top-K -0.21 against QR -0.14 with the
%     scalar tau_d; QR +0.41, top-K +0.55, Benettin +0.23 with the spread
%     at gain 1.5). The Jacobian jumps at the kinks, and the three sample
%     it differently. With 'logistic' they agree to 0.04 in every case
%     tried. This test is about the time constants, so it uses the smooth
%     nonlinearity where it compares individual exponents.
%   - With 4 s of warmup (test_lyapunov_topk's) a network whose exponents
%     2 to 6 lie 0.5 /s apart had top-K and QR 0.18 /s apart on them; with
%     8 s, 0.013. A finer step (fs = 800) did not help: it is the
%     alignment of a nearly degenerate band, as CLAUDE.md warns.
%
% Checks, with the tolerances of the existing tests:
%   1. top-K at K = N against QR: the five largest within 0.1
%      (test_lyapunov_topk). On the adapting network only lambda_1, since
%      the exponents of its slow band are nearly degenerate and their
%      finite-time values depend on the initial basis (CLAUDE.md).
%   2. Benettin's lambda_1 against QR's within 0.05 (test_benettin_vs_qr);
%      0.1 on the adapting network, for the same reason.
%   3. Liouville: the sum of the full spectrum, from QR and from top-K,
%      equals the time average of trace(J) over the accumulation window
%      (rel 1e-3).
%   4. What the trace contains. Without adaptation N = n and
%        trace(J) = sum_i (-1 + w_ii phi'_i) / tau_i ,
%      computed here from the weights, the nonlinearity's slope and the
%      realized time constants, not from the Jacobian code. The sum of the
%      spectrum must equal its time average, and must NOT equal the same
%      expression with the nominal tau_d in place of tau_i.
%
% Prints PASS/FAIL per check and a final banner. Assumes setup_paths has
% run. No pool.
%
% See also: test_lyapunov_topk, test_benettin_vs_qr, test_tau_d_two_halves,
%           test_SRNNCellTypePairs_tau_d

fprintf('=== Testing the Lyapunov estimators with a per-neuron tau_d ===\n\n');
all_passed = true;
rng_at_entry = rng;
restore_rng = onCleanup(@() rng(rng_at_entry));

P = 'celltype_pairs_sfaEI_Sc0p2sig0p1_noise0p025_dualStd_3cond_mu8p25';
base = {'indegree', 8, 'F_tracks_network', true, 'sigma_u_noise', 0, 'ode_solver', 'rk4', ...
    'lya_warmup', 8, 'lya_dt', 0.1, 'store_full_state', true, 'tau_d_spread', 0.3, 'verbose', 'near-none'};
nets = struct( ...
    'name',      {'chaotic', 'stable', 'adapting'}, ...
    'condition', {'no_adaptation', 'no_adaptation', 'sfa3_std2'}, ...
    'args',      {{'n', 40, 'rng_seeds', [21 22], 'level_of_chaos', 1.5, 'activation', 'logistic'}, ...
                  {'n', 40, 'rng_seeds', [1 2], 'activation', 'logistic'}, ...
                  {'n', 20, 'rng_seeds', [21 22]}}, ...
    'window',    {[8 20], [8 16], [8 16]}, ...
    'n_top',     {5, 5, 1}, ...
    'tol_benettin', {0.05, 0.05, 0.1});

for k = 1:numel(nets)
    net = nets(k);
    window = net.window;
    make = @(varargin) build_from_preset(P, net.condition, base{:}, net.args{:}, ...
        'T_range', [0 window(2)], 'lya_T_interval', window, varargin{:});
    mT = make('lya_method', 'topk', 'lya_K', 0);   mT.run(); rT = mT.lya_results;
    mQ = make('lya_method', 'qr');                 mQ.run(); rQ = mQ.lya_results;
    mB = make('lya_method', 'benettin');
    rng(1, 'twister');                             % Benettin's start vector is drawn from the global stream
    mB.run(); rB = mB.lya_results;
    tau = mT.tau_d_vector;
    N = mT.N_sys_eqs;
    fprintf('--- %s: %s, n = %d, N = %d, tau_i from %.3f to %.3f s (nominal %.3g) ---\n', ...
        net.name, net.condition, mT.n, N, min(tau), max(tau), mT.tau_d);
    fprintf('  (lambda_1: QR %+.4f, top-K %+.4f, Benettin %+.4f; %d positive)\n', ...
        rQ.LE_spectrum(1), rT.LE_spectrum(1), rB.LLE, rT.n_positive);
    if strcmp(net.name, 'chaotic')
        all_passed = check('the network is chaotic (lambda_1 > 0.3 by QR)', rQ.LE_spectrum(1) > 0.3) && all_passed;
    end
    all_passed = check('the three runs share one network and one trajectory', ...
        isequal(mT.tau_d_vector, mQ.tau_d_vector) && isequal(mT.S_out, mQ.S_out) && isequal(mT.S_out, mB.S_out) && ...
        ~isempty(tau) && max(tau) / min(tau) > 2) && all_passed;

    % 1. top-K against QR
    d_top = max(abs(rT.LE_spectrum(1:net.n_top) - rQ.LE_spectrum(1:net.n_top)));
    all_passed = check(sprintf('top-K (K = N) against QR, the %d largest within 0.1 (max |diff| %.4f)', net.n_top, d_top), ...
        d_top < 0.1) && all_passed;

    % 2. Benettin against QR
    d_ben = abs(rB.LLE - rQ.LE_spectrum(1));
    all_passed = check(sprintf('Benettin against QR, lambda_1 within %.2f (|diff| %.4f)', net.tol_benettin, d_ben), ...
        d_ben < net.tol_benettin) && all_passed;

    % 3. Liouville
    [tr_mean, tr_closed, tr_nominal] = mean_trace(mT, window);
    e_Q = abs(sum(rQ.LE_spectrum) - tr_mean) / abs(tr_mean);
    e_T = abs(sum(rT.LE_spectrum) - tr_mean) / abs(tr_mean);
    fprintf('  (sum of the spectrum: QR %.4f, top-K %.4f; mean trace(J) %.4f; -sum 1/tau_i = %.4f)\n', ...
        sum(rQ.LE_spectrum), sum(rT.LE_spectrum), tr_mean, -sum(1 ./ tau));
    all_passed = check(sprintf('Liouville: the sum of the spectrum equals the mean trace of J (rel: QR %.1e, top-K %.1e)', e_Q, e_T), ...
        e_Q < 1e-3 && e_T < 1e-3) && all_passed;

    % 4. What the trace contains (networks without adaptation)
    if N == mT.n
        e_closed = abs(tr_mean - tr_closed) / abs(tr_closed);
        e_sum = abs(sum(rQ.LE_spectrum) - tr_closed) / abs(tr_closed);
        e_nominal = abs(sum(rQ.LE_spectrum) - tr_nominal) / abs(tr_nominal);
        all_passed = check(sprintf(['the trace is sum_i (-1 + w_ii phi''_i) / tau_i, computed without the Jacobian ' ...
            '(rel %.1e), and QR''s sum equals its time average (rel %.1e)'], e_closed, e_sum), ...
            e_closed < 1e-12 && e_sum < 1e-3) && all_passed;
        all_passed = check(sprintf('...and not the same expression with the nominal tau_d for every neuron (rel %.3f)', e_nominal), ...
            e_nominal > 0.01) && all_passed;
    end
    fprintf('\n');
end

if all_passed
    fprintf('ALL TESTS PASSED\n');
else
    fprintf('SOME TESTS FAILED!\n');
end

%% ------------------------------------------------------------------------
function [tr_mean, tr_closed, tr_nominal] = mean_trace(m, window)
% The time average of trace(J) over the accumulation window; and, for a
% network without adaptation or synaptic states, the same from the closed
% form with the realized time constants and with the nominal one.
p = m.cached_params;
idx = find(m.t_out >= window(1) & m.t_out <= window(2));
tr = zeros(numel(idx), 1);
closed = nan(numel(idx), 1);
nominal = nan(numel(idx), 1);
plain = p.N_sys_eqs == p.n;
w_diag = full(diag(p.W));
for k = 1:numel(idx)
    S = m.S_out(idx(k), :)';
    tr(k) = full(sum(diag(SRNNCellTypePairs.compute_Jacobian_fast(S, p))));
    if plain
        slope = p.activation_function_derivative(S(p.state_layout.x));
        closed(k) = sum((-1 + w_diag .* slope) ./ m.tau_d_vector);
        nominal(k) = sum((-1 + w_diag .* slope) ./ m.tau_d);
    end
end
tr_mean = mean(tr);
tr_closed = mean(closed);
tr_nominal = mean(nominal);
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
