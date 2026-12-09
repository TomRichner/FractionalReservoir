% test_tau_d_two_halves.m
%
% TWO DISCONNECTED HALVES (Tom's test of the per-neuron dendritic time
% constant; docs/notes/Per_neuron_tau_d_design.md, test D9).
%
% A network whose W is block-diagonal, half A with tau_d = a and half B
% with tau_d = b, is two independent networks. Each half is also built as
% its own network with a SCALAR tau_d, the path that is unchanged from
% before the feature. The whole, which runs on the per-neuron path, must
% reproduce the two halves:
%
%   1. the trajectory without noise (rk4);
%   2. the trajectory with Wiener noise (sra1), the whole given the
%      Wiener increments of the two halves neuron by neuron;
%   3. the trajectory with release noise as well, the whole given the
%      halves' release increments;
%   4. the full QR Lyapunov spectrum: the whole's, column by column
%      before sorting, against the two halves' (their union);
%   5. the leading exponent from Benettin and from top-K against the
%      larger of the two halves', and against QR's.
%
% TWO KINDS OF HALVES. Parts 1 to 4 use 'rich' halves: 12 neurons with
% SFA on both types, product and chain depression and facilitation, so
% that every block of the state vector goes through the map (60 states a
% half). They are stable. Parts 4 (again) and 5 use 'chaotic' halves: 40
% neurons of the paper's mu8p25 network without adaptation, as
% test_lyapunov_topk uses it, where the three estimators agree and half A
% has a positive leading exponent (measured 2026-12-09: A, seeds [65 66],
% tau_d = 0.05, lambda_1 = +0.37 by QR and Benettin, +0.40 by top-K;
% B, seeds [61 62], tau_d = 0.2, lambda_1 = -2.2).
%
% HOW THE WHOLE IS BUILT. The class orders neurons by cell type, so the
% whole's neurons are [E_A; E_B; I_A; I_B]. With pA and pB the positions
% of the halves' neurons in the whole: W(pA, pA) = W_A, W(pB, pB) = W_B and
% zero elsewhere; tau_d_values(pA) = a, (pB) = b; S0, the input and the
% noise increments copied through the same map (tau_d_two_halves_build,
% tau_d_two_halves_noise, SRNNPairsTestAccess). The
% state map is built from the two state layouts: an SFA block is neurons
% by timescales and a route block presynaptic neurons by components, so a
% half's states keep their relative order in the whole. Per-neuron
% setpoints and the other per-neuron spreads are off: their draws are
% indexed by position in the network, which differs between a half and
% the whole.
%
% The sparse products of the whole sum the same nonzeros in the same order
% as a half's, so the trajectories are expected to agree to the last bit;
% the test asks for 1e-9 of the largest state and reports what it finds.
% The QR spectra agree only up to ode45's step control, which sees the
% whole system's error norm.
%
% Prints PASS/FAIL per check and a final banner. Assumes setup_paths has
% run. No pool.
%
% See also: tau_d_two_halves_build, test_SRNNCellTypePairs_tau_d,
%           test_tau_d_lyapunov, SRNNPairsTestAccess

fprintf('=== Testing the per-neuron tau_d on two disconnected halves ===\n\n');
all_passed = true;
rng_at_entry = rng;
restore_rng = onCleanup(@() rng(rng_at_entry));

tau_A = 0.05;
tau_B = 0.2;
n_half = 12;
n_chaotic = 40;
fprintf('  half A: tau_d = %g s; half B: tau_d = %g s\n\n', tau_A, tau_B);

%% 1. Without noise
fprintf('--- 1. Trajectories without noise (rk4) ---\n');
det = {'ode_solver', 'rk4', 'T_range', [0 10], 'lya_method', 'none'};
[A, B, Wh, maps] = tau_d_two_halves_build('rich', n_half, tau_A, tau_B, det);
A.run(); B.run(); Wh.run();
[e, scale] = trajectory_error(A, B, Wh, maps);
fprintf('  (largest difference %.3g, largest state %.3g)\n', e, scale);
all_passed = check(sprintf('the whole reproduces both halves over 10 s (max difference %.1e of the largest state)', e / scale), ...
    e / scale < 1e-9) && all_passed;
ok = isequal(Wh.tau_d_vector(maps.pA), tau_A * ones(n_half, 1)) && ...
    isequal(Wh.tau_d_vector(maps.pB), tau_B * ones(n_half, 1)) && isempty(A.tau_d_vector) && isempty(B.tau_d_vector) && ...
    nnz(Wh.W(maps.pA, maps.pB)) == 0 && nnz(Wh.W(maps.pB, maps.pA)) == 0;
all_passed = check('the halves are on the scalar path, the whole on the per-neuron path, and W has no entry between the halves', ok) && all_passed;
% The comparison can fail: the whole with one tau_d for everyone is not the halves.
[~, ~, Wrong] = tau_d_two_halves_build('rich', n_half, tau_A, tau_B, det, 'uniform');
Wrong.run();
e_wrong = trajectory_error(A, B, Wrong, maps);
all_passed = check(sprintf('...and the same whole with tau_d = %g for every neuron does not (max difference %.2f)', tau_A, e_wrong), ...
    e_wrong > 0.05) && all_passed;

%% 2. With Wiener noise
fprintf('\n--- 2. Trajectories with Wiener noise (sra1), the same increments neuron by neuron ---\n');
noisy = {'ode_solver', 'sra1', 'sigma_u_noise', 0.05, 'T_range', [0 10], 'lya_method', 'none'};
[A, B, Wh, maps] = tau_d_two_halves_build('rich', n_half, tau_A, tau_B, noisy);
tau_d_two_halves_noise(A, B, Wh, maps);
A.run(); B.run(); Wh.run();
[e, scale] = trajectory_error(A, B, Wh, maps);
fprintf('  (largest difference %.3g, largest state %.3g)\n', e, scale);
all_passed = check(sprintf('the whole reproduces both halves over 10 s (max difference %.1e of the largest state)', e / scale), ...
    e / scale < 1e-9) && all_passed;
% With its own draw instead of the halves' increments the whole differs.
[~, ~, Own] = tau_d_two_halves_build('rich', n_half, tau_A, tau_B, noisy);
Own.run();
e_own = trajectory_error(A, B, Own, maps);
all_passed = check(sprintf('...and with its own noise draw it does not (max difference %.2f)', e_own), e_own > 0.05) && all_passed;

%% 3. With release noise as well
fprintf('\n--- 3. Trajectories with Wiener and release noise (sra1) ---\n');
release = [noisy, {'release_rate', [0.02 0.01], 'release_sigma', [0.015 0.008]}];
[A, B, Wh, maps] = tau_d_two_halves_build('rich', n_half, tau_A, tau_B, release);
tau_d_two_halves_noise(A, B, Wh, maps);
A.run(); B.run(); Wh.run();
[e, scale] = trajectory_error(A, B, Wh, maps);
fprintf('  (largest difference %.3g, largest state %.3g)\n', e, scale);
all_passed = check(sprintf('the whole reproduces both halves over 10 s (max difference %.1e of the largest state)', e / scale), ...
    e / scale < 1e-9) && all_passed;

%% 4. The QR spectrum
fprintf('\n--- 4. The full QR spectrum of the whole against the union of the halves'' ---\n');
lya = {'ode_solver', 'rk4', 'T_range', [0 12], 'lya_T_interval', [4 12], 'lya_warmup', 4, 'lya_dt', 0.1};
kinds = {'rich', n_half; 'chaotic', n_chaotic};
for k = 1:size(kinds, 1)
    [A, B, Wh, maps] = tau_d_two_halves_build(kinds{k, 1}, kinds{k, 2}, tau_A, tau_B, [lya, {'lya_method', 'qr'}]);
    A.run(); B.run(); Wh.run();
    sA = unsorted(A.lya_results); sB = unsorted(B.lya_results); sW = unsorted(Wh.lya_results);
    e_A = max(abs(sW(maps.state_A) - sA));
    e_B = max(abs(sW(maps.state_B) - sB));
    union_sorted = sort([sA; sB], 'descend');
    e_sorted = max(abs(Wh.lya_results.LE_spectrum(:) - union_sorted));
    fprintf('  (%s halves, N = %d + %d; lambda_1: half A %+.4f, half B %+.4f, whole %+.4f; sums %.4f + %.4f, whole %.4f)\n', ...
        kinds{k, 1}, numel(sA), numel(sB), max(sA), max(sB), Wh.lya_results.LE_spectrum(1), sum(sA), sum(sB), sum(sW));
    all_passed = check(sprintf(['%s: every exponent of the whole equals its half''s, column by column before sorting ' ...
        '(max |diff| %.1e on A''s columns, %.1e on B''s; spectrum spans %.1f to %.1f /s)'], kinds{k, 1}, e_A, e_B, min(sW), max(sW)), ...
        max(e_A, e_B) < 1e-4) && all_passed;
    all_passed = check(sprintf('%s: the sorted spectrum of the whole is the sorted union (max |diff| %.1e)', kinds{k, 1}, e_sorted), ...
        e_sorted < 1e-4) && all_passed;
end
% (left from the loop: the chaotic halves' QR spectra)
lam1_qr = max(max(sA), max(sB));
all_passed = check(sprintf('chaotic halves: half A is chaotic (lambda_1 %+.3f) and half B stable (%+.3f), so "the larger" is a real choice', ...
    max(sA), max(sB)), max(sA) > 0.1 && max(sB) < -0.5) && all_passed;

%% 5. Benettin and top-K
fprintf('\n--- 5. The leading exponent from Benettin and top-K against the larger half''s (chaotic halves) ---\n');
% Benettin re-integrates a perturbed copy with the trajectory's solver. Given
% half A's start vector, placed on A's states, the whole's perturbation
% never leaves half A, so its exponent is half A's.
rng(8, 'twister');
vA = randn(numel(sA), 1); vB = randn(numel(sB), 1);
[A, B, Wh, maps] = tau_d_two_halves_build('chaotic', n_chaotic, tau_A, tau_B, [lya, {'lya_method', 'benettin'}]);
v = zeros(numel(sW), 1); v(maps.state_A) = vA;
A.start_vector_override = vA; B.start_vector_override = vB; Wh.start_vector_override = v;
A.run(); B.run(); Wh.run();
ben_A = A.lya_results.LLE; ben_B = B.lya_results.LLE;
d = abs(Wh.lya_results.LLE - ben_A);
fprintf('  (Benettin: half A %+.5f, half B %+.5f, whole started on A''s states %+.5f; QR''s larger %+.5f)\n', ...
    ben_A, ben_B, Wh.lya_results.LLE, lam1_qr);
all_passed = check(sprintf('Benettin, the whole started on half A''s states with A''s start vector: half A''s exponent (|diff| %.1e)', d), ...
    d < 1e-6 && ben_A > ben_B) && all_passed;
% Started on both halves, it must still find the larger exponent.
[~, ~, Wh] = tau_d_two_halves_build('chaotic', n_chaotic, tau_A, tau_B, [lya, {'lya_method', 'benettin'}]);
v(maps.state_B) = vB;
Wh.start_vector_override = v;
Wh.run();
d = abs(Wh.lya_results.LLE - max(ben_A, ben_B));
d_qr = abs(Wh.lya_results.LLE - lam1_qr);
fprintf('  (Benettin: whole started on both halves %+.5f)\n', Wh.lya_results.LLE);
all_passed = check(sprintf('Benettin, the whole started on both halves: the larger half''s exponent (|diff| %.4f < 0.05)', d), ...
    d < 0.05) && all_passed;
all_passed = check(sprintf('...and QR''s larger (|diff| %.4f < 0.05)', d_qr), d_qr < 0.05) && all_passed;

topk = [lya, {'lya_method', 'topk', 'lya_K', 6, 'lya_K_auto', false}];
[A, B, Wh] = tau_d_two_halves_build('chaotic', n_chaotic, tau_A, tau_B, topk);
A.run(); B.run(); Wh.run();
larger = max(A.lya_results.LLE, B.lya_results.LLE);
d = abs(Wh.lya_results.LLE - larger);
d_qr = abs(Wh.lya_results.LLE - lam1_qr);
fprintf('  (top-K: half A %+.4f, half B %+.4f, whole %+.4f)\n', A.lya_results.LLE, B.lya_results.LLE, Wh.lya_results.LLE);
all_passed = check(sprintf('top-K (K = 6, each with its own random basis): the whole''s lambda_1 is the larger half''s (|diff| %.4f < 0.05)', d), ...
    d < 0.05) && all_passed;
all_passed = check(sprintf('...and QR''s larger (|diff| %.4f < 0.1, the tolerance of test_lyapunov_topk)', d_qr), d_qr < 0.1) && all_passed;
% At K = N the whole's spectrum is the union, as for QR.
full_k = [lya, {'lya_method', 'topk', 'lya_K', 0}];
[A, B, Wh] = tau_d_two_halves_build('chaotic', n_chaotic, tau_A, tau_B, full_k);
A.run(); B.run(); Wh.run();
union_k = sort([A.lya_results.LE_spectrum(:); B.lya_results.LE_spectrum(:)], 'descend');
d_sum = abs(sum(Wh.lya_results.LE_spectrum) - sum(union_k)) / abs(sum(union_k));
d_top = max(abs(Wh.lya_results.LE_spectrum(1:5) - union_k(1:5)));
all_passed = check(sprintf(['top-K at K = N: the sum of the whole''s spectrum is the sum of the halves'' (rel %.1e) ' ...
    'and its five largest are the union''s (max |diff| %.3f < 0.1)'], d_sum, d_top), d_sum < 1e-6 && d_top < 0.1) && all_passed;

fprintf('\n');
if all_passed
    fprintf('ALL TESTS PASSED\n');
else
    fprintf('SOME TESTS FAILED!\n');
end

%% ------------------------------------------------------------------------
function [e, scale] = trajectory_error(A, B, Wh, maps)
e = max(max(abs(Wh.S_out(:, maps.state_A) - A.S_out), [], 'all'), ...
    max(abs(Wh.S_out(:, maps.state_B) - B.S_out), [], 'all'));
scale = max(abs(Wh.S_out), [], 'all');
end

function s = unsorted(r)
% The QR spectrum in the order of the basis columns (the state order).
s = zeros(numel(r.LE_spectrum), 1);
s(r.sort_idx) = r.LE_spectrum(:);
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
