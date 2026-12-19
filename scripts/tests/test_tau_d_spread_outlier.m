% test_tau_d_spread_outlier.m - The definitions Tom accepted on 2026-12-18 for a dendritic time
% constant per neuron, in the outlier, density, frequency-response and switch-boundary stages.
%
% docs/TAU_D_SPREAD_DEFINITIONS.md of FractionalReservoirRust (items 2 to
% 11; "Accept all proposals"). With T = diag(tau_i) the frozen-gain Jacobian
% is J_eff = T^-1 (M - I), M = W D: its eigenvalues are the rates, saved
% through the rate matrix M_tau = I + tau_0 J_eff (ospec_effective_matrix);
% the bulk is where R~(z) >= 1, R~ the radius of the dendrite-filtered
% gains d_j / (1 + z tau_j) (taud_filtered_gains, taud_real_edge,
% taud_plane); the frequency response's condition is that 1 is an
% eigenvalue of M(z) (I + z T)^-1 (fresp_exactness, fresp_outlier_root).
%
% Checks:
%   A. EQUAL VALUES: a network whose n time constants are all the nominal
%      0.1 s (tau_d_values) takes every new code path and gives the old
%      numbers: the rate matrix is M to the bit, and so are the rate
%      spectra of the snapshot, the null and the dense pass; the edge of the
%      bulk by halvings is (kappa R_eff - 1) / tau_d to rounding; the loop
%      gain is R / |1 + i omega tau_d|, the threshold-referred plane R(z),
%      the exactness checks and the outlier root those of one tau_d, to
%      rounding.
%   B. THE DEFINITIONS against independent computations, on a network of the
%      bundle's preset with a spread of 0.3 (large, so that a wrong tau shows):
%        1. the saved rate spectrum (M_tau's eigenvalues, (mu - 1) / tau_0)
%           against eig(diag(1 ./ tau) (W .* d - I)) built from the weights,
%           the gains and the time constants alone; the nominal map
%           (lambda(M) - 1) / tau_0 is not it
%        2. a neuron with zero gain has the exact eigenvalue -1 / tau_j
%        3. the edge by halvings: R~(edge) = 1 to rounding, and the
%           threshold-referred plane on the real axis crosses |1 + tau_0 x|
%           there
%        4. the frequency response: the exactness check (the smallest
%           singular value of (I + z_k T) - M(z_k) over the full Jacobian's
%           eigenvalues z_k) reads rounding; the eigenvalues where 1 is not
%           an eigenvalue of M(z_k)(I + z_k T)^-1 are the -1/tau_j of
%           zero-gain neurons, the roots of det(I + z T)
%        5. the threshold-referred plane over |1 + tau_0 z| is R~(z)
%        6. the document's first-order edge (section 2.2): at a spread of
%           0.1 with 30 % pinned and R_eff = 3, the edge minus
%           (R_eff - 1) / tau_w is (3/2) q cv_w^2 x to within 15 %
%   C. THE STAGE: ospec_run without the option, with 0 and with 0.1 (a
%      tiny run): absent and 0 save the same; 0.1 saves the rate twins, the
%      edge and the realized values, the same values for two conditions of
%      one seed; the five plan functions take the setting.
%
% About half a minute. Prints PASS/FAIL per check and a final banner.
% Assumes setup_paths. No pool.
%
% See also: test_tau_d_spread_stages, ospec_effective_matrix, taud_real_edge,
%           taud_plane, fresp_exactness

fprintf('=== Testing the tau_d spread definitions of the outlier and frequency stages ===\n\n');
all_passed = true;
cfg0 = mu7chain_AC_config('essential', '3cond');
P = cfg0.preset_name;
n = 40;
size_args = {'n', n, 'indegree', 8, 'F_ref_n', n, 'F_ref_indegree', 8};
common = [size_args, {'rng_seeds', [7 8], 'fs', 500, 'T_range', [0 4], 'lya_method', 'none', ...
    'store_full_state', true, 'verbose', 'near-none'}];

%% A. Equal values: the new paths give the old numbers
rng(0, 'twister');
m0 = build_from_preset(P, 'sfa3_stdc2', common{:});
m0.run();
rng(0, 'twister');
m1 = build_from_preset(P, 'sfa3_stdc2', common{:}, 'tau_d_values', repmat(m0.tau_d, n, 1));
m1.run();
p0 = m0.get_params(); p1 = m1.get_params();
all_passed = check('tau_d_values all at the nominal value: params.tau_d is n x 1 and the run is the scalar one', ...
    numel(p1.tau_d) == n && isscalar(p0.tau_d) && isequal(m0.S_out, m1.S_out)) && all_passed;
ws0 = ospec_weight_stats(p0);
[ws1, tau1] = ospec_with_tau(ospec_weight_stats(p0), p1, m1.tau_d);
all_passed = check('ospec_with_tau: one time constant leaves ws alone; n equal ones add tau and tau_d0', ...
    isequal(ospec_with_tau(ws0, p0, m0.tau_d), ws0) && isfield(ws1, 'tau_d0') && tau1 == m0.tau_d && ...
    isequal(ws1.tau, p1.tau_d)) && all_passed;
ref = ospec_mode_reference(ws0, 'blockmean');
ks = round(linspace(0.5, 1, 3) * size(m0.S_out, 1));
ok_M = true; ok_snap = true; ok_null = true; ok_dense = true; edge_err = 0;
for k = ks
    S = m0.S_out(k, :)';
    [Mf, d] = ospec_effective_matrix(S, p0, ws0);
    [Mf1, ~, ~, ~, ~, Mt] = ospec_effective_matrix(S, p1, ws1);
    ok_M = ok_M && isequal(Mt, Mf) && isequal(Mf1, Mf);
    s0 = ospec_snapshot(S, p0, ws0, 3, 8, ref);
    s1 = ospec_snapshot(S, p1, ws1, 3, 8, ref);
    ok_snap = ok_snap && isequal(s1.ev_top_tau, s0.ev_top) && s1.n_unstable == s0.n_unstable && ...
        abs(s1.mode.lam_tau - s0.mode.lam) < 1e-12 && max(abs(s1.ev_top - s0.ev_top)) < 1e-12;
    rng(5, 'twister'); c0 = ospec_null(S, p0, ws0, 4, 2);
    rng(5, 'twister'); c1 = ospec_null(S, p1, ws1, 4, 2);
    % The gains are fitted from M, whose diagonal is formed apart: the null draws to rounding.
    ok_null = ok_null && isequal(c1.ev_M_tau, c0.ev_M) && isequal(c1.ev_null_tau, c1.ev_null) && ...
        set_distance(c1.ev_null(:), c0.ev_null(:)) < 1e-12 && abs(c1.q95_re - c0.q95_re) < 1e-12;
    f0 = ospec_dense_spectrum(S, p0, ws0, ref);
    f1 = ospec_dense_spectrum(S, p1, ws1, ref);
    ok_dense = ok_dense && isequal(f1.lam1_M_tau, f0.lam1_M) && f1.rate1_M == f0.rate1_M && ...
        abs(f1.mode_lam_M_tau - f0.mode_lam_M) < 1e-12 && isequal(f1.cont, f0.cont) && abs(f1.mode_cont - f0.mode_cont) < 1e-9;
    kappa = 1.1;
    e1 = taud_real_edge(d, ws1, ws1.tau, kappa);
    e0 = (kappa * s0.R_eff - 1) / m0.tau_d;
    edge_err = max(edge_err, abs(e1 - e0) / max(1, abs(e0)));
end
all_passed = check('the rate matrix and M are the scalar run''s M to the bit', ok_M) && all_passed;
all_passed = check('snapshot: the rate twins are the old fields (to the bit; the mode, chosen in M, to rounding)', ok_snap) && all_passed;
all_passed = check('null: M_tau''s spectrum is the old M''s to the bit; the null draws to rounding, and their rate spectra are themselves', ok_null) && all_passed;
all_passed = check('dense pass: the rate twins and both continuations are the old ones', ok_dense) && all_passed;
all_passed = check(sprintf('the edge by halvings is (kappa R_eff - 1) / tau_d (relative %.1e)', edge_err), edge_err < 1e-13) && all_passed;

% The frequency response at one state, by the stage's functions.
wf0 = fresp_weight_stats(p0);
[wf1, ~] = ospec_with_tau(fresp_weight_stats(p0), p1, m1.tau_d);
S = m0.S_out(ks(end), :)';
f = logspace(-2, 1.5, 9); z = 2i * pi * f;
d = fresp_gain(S, p0, z);
Rl = fresp_radius(taud_filtered_gains(d, z, wf1.tau), wf1);
R = fresp_radius(d, wf0);
loop_err = max(abs(Rl - R ./ abs(1 + z * m0.tau_d)) ./ Rl);
sg = -9.5:2.5:6; w = 0:3:15;                         % not through -1/tau_d, where |1 + tau_d z| = 0
Rp1 = taud_plane(S, p1, wf1, sg, w, true, m1.tau_d);
[SG, WW] = ndgrid(sg, w);
zz = complex(SG(:), WW(:)).';
Rp0 = reshape(single(fresp_radius(fresp_gain(S, p0, zz), wf0)), numel(sg), numel(w));
plane_err = max(abs(double(Rp1(:)) - double(Rp0(:))) ./ double(Rp0(:)));
E0 = fresp_exactness(S, p0, wf0, struct('n_lead', 8, 'n_sample', 10));
E1 = fresp_exactness(S, p1, wf1, struct('n_lead', 8, 'n_sample', 10));
root = E0.eigd < 1e-6;                                 % eigenvalues that are roots of the condition (not -1/tau_d of a zero-gain neuron)
exact_err = max([abs(E1.sigma - E0.sigma); abs(E1.eigd(root) - E0.eigd(root))]);
z0 = complex(-1, 4);
[r0, res0] = fresp_outlier_root(S, p0, wf0, z0);
[r1, res1] = fresp_outlier_root(S, p1, wf1, z0);
all_passed = check(sprintf(['frequency response: loop gain R~ = R/|1 + i w tau_d| (%.1e), the threshold-referred plane = R(z) ' ...
    '(%.1e, single), exactness (%.1e), the outlier root (%.1e; residuals %.1e, %.1e)'], loop_err, plane_err, exact_err, ...
    abs(r1 - r0), res0, res1), loop_err < 1e-13 && plane_err < 1e-6 && exact_err < 1e-12 && ...
    (abs(r1 - r0) < 1e-8 * max(1, abs(r0)) || (isnan(r0) && isnan(r1)))) && all_passed;
[~, d_inf] = fresp_gain(S, p0, 0);
e_sb = taud_real_edge(real(d_inf), wf1, wf1.tau);
e_old = (fresp_radius(d_inf, wf0) - 1) / m0.tau_d;
all_passed = check(sprintf('switch_boundary''s frozen edge is (R_frozen - 1) / tau_d (%.1e)', abs(e_sb - e_old)), ...
    abs(e_sb - e_old) < 1e-12 * max(1, abs(e_old))) && all_passed;

%% B. The definitions against independent computations (spread 0.3)
rng(0, 'twister');
m = build_from_preset(P, 'sfa3_stdc2', common{:}, 'tau_d_spread', 0.3);
m.run();
p = m.get_params();
tau = m.tau_d_vector; tau0 = m.tau_d;
[ws, ~] = ospec_with_tau(ospec_weight_stats(p), p, tau0);
type_of = ws.type_of(:);
ok1 = true; err1 = 0; nominal_off = 0; ok2 = true; n_pinned = 0; err3 = 0;
for k = ks
    S = m.S_out(k, :)';
    [~, d, ~, pred, ~, Mt] = ospec_effective_matrix(S, p, ws);
    Mind = ws.Wf .* d(type_of, :);                     % W with column j times neuron j's gain on the row's route
    Jeff = (Mind - eye(n)) ./ tau;
    z_ind = eig(Jeff);
    z_saved = (eig(Mt) - 1) ./ tau0;
    e = set_distance(z_saved, z_ind);
    err1 = max(err1, e / max(abs(z_ind)));
    nominal_off = max(nominal_off, set_distance((eig(Mind) - 1) ./ tau0, z_ind));
    pinned = find(all(d == 0, 1));
    n_pinned = n_pinned + numel(pinned);
    for j = pinned
        ok2 = ok2 && min(abs(z_saved + 1 / tau(j))) < 1e-9 * (1 / tau(j));
    end
    x = taud_real_edge(d, ws, tau);
    err3 = max(err3, abs(fresp_radius(taud_filtered_gains(d, x, tau), ws) - 1));
    ok1 = ok1 && pred.R_eff > 0;
end
all_passed = check(sprintf(['the rates are the eigenvalues of T^-1 (W D - I) built independently (relative %.1e); the ' ...
    'nominal map is off by up to %.3g 1/s'], err1, nominal_off), ok1 && err1 < 1e-11 && nominal_off > 1e-3) && all_passed;
all_passed = check(sprintf('a neuron with zero gain has the eigenvalue -1/tau_j (%d of them)', n_pinned), ok2 && n_pinned > 0) && all_passed;
all_passed = check(sprintf('the edge by halvings is a root of R~(x) = 1 (%.1e)', err3), err3 < 1e-12) && all_passed;

% The frequency response with the spread: exactness, the poles, the plane.
wf = ospec_with_tau(fresp_weight_stats(p), p, tau0);
S = m.S_out(ks(end), :)';
E = fresp_exactness(S, p, wf, struct('n_lead', 12, 'n_sample', 40));
use = E.dslow > 1e-6;
[~, d_inf] = fresp_gain(S, p, 0);
zero_gain = find(all(d_inf == 0, 1));
pole = arrayfun(@(zq) ~isempty(zero_gain) && min(abs(zq + 1 ./ tau(zero_gain))) < 1e-8 * max(1, abs(zq)), E.z);
all_passed = check(sprintf(['exactness with the diagonal I + z T: sigma up to %.1e over %d eigenvalues; 1 is an eigenvalue of ' ...
    'M(z)(I + zT)^-1 to %.1e at the others, and eigd is NaN at the %d that are -1/tau_j of zero-gain neurons ' ...
    '(roots of det(I + z T))'], max(E.sigma(use)), nnz(use), max(E.eigd(use & ~pole)), nnz(pole & use)), ...
    max(E.sigma(use)) < 1e-10 && max(E.eigd(use & ~pole)) < 1e-8 && all(isnan(E.eigd(pole & use))) && ...
    isequal(isnan(E.eigd(use)), pole(use))) && all_passed;
sg = -8:2:6; w = 0:4:16;
Rp = taud_plane(S, p, wf, sg, w, true, tau0);
[SG, WW] = ndgrid(sg, w); zz = complex(SG(:), WW(:)).';
Rt = reshape(fresp_radius(taud_filtered_gains(fresp_gain(S, p, zz), zz, tau), wf), numel(sg), numel(w));
plane_err = max(abs(double(Rp(:)) ./ abs(1 + tau0 * zz(:)) - Rt(:)) ./ Rt(:));
all_passed = check(sprintf('the threshold-referred plane over |1 + tau_0 z| is R~(z) (%.1e, single)', plane_err), plane_err < 1e-6) && all_passed;
x = taud_real_edge(real(d_inf), wf, tau);
xs = x + [-1e-3, 1e-3];
Rf = taud_plane(S, p, wf, xs, 0, false, tau0);
all_passed = check('the frozen threshold-referred plane crosses |1 + tau_0 x| at the frozen edge', ...
    Rf(1) >= abs(1 + tau0 * xs(1)) && Rf(2) < abs(1 + tau0 * xs(2))) && all_passed;

% Section 2.2: the edge to second order in the spread.
rs = RandStream('twister', 'Seed', 11);
N2 = 2000;
dd = rand(rs, 1, N2); dd(1:round(0.3 * N2)) = 0;
ws2 = struct('ti', {{1:N2}}, 's2', 1);
dd = dd * 3 / sqrt(sum(dd.^2));                       % R_eff = 3
t2 = 0.1 * exp(0.1 * randn(rs, N2, 1));
x2 = taud_real_edge(dd, ws2, t2);
wj = dd(:).^2; tw = sum(wj .* t2) / sum(wj);
cv2 = sum(wj .* (t2 - tw).^2) / sum(wj) / tw^2;
R2 = 3; q = (R2 - 1) / R2;
pred2 = 1.5 * q * cv2 * x2;
meas2 = x2 - (R2 - 1) / tw;
all_passed = check(sprintf('the first-order edge (R_eff - 1)/tau_w and its second-order term: %.4f measured, %.4f predicted', ...
    meas2, pred2), abs(meas2 - pred2) < 0.15 * abs(pred2)) && all_passed;

%% C. The stage
args = {'n', 30, 'T_settle', 2, 'T_measure', 0.4, 'dt_sample', 0.1, 'n_cal', 2, 'n_null', 3, 'n_shuffle', 2, ...
    'n_keep', 6, 'k_full', 4, 'lya_K', 0, 'verbose', false};
[~, Ra] = ospec_run('EEx1p5', 'sfa1_std1', [7 8], args{:});
[~, Rz] = ospec_run('EEx1p5', 'sfa1_std1', [7 8], args{:}, 'tau_d_spread', 0);
[~, Rs] = ospec_run('EEx1p5', 'sfa1_std1', [7 8], args{:}, 'tau_d_spread', 0.1);
[~, Rs2] = ospec_run('EEx1p5', 'no_adaptation', [7 8], args{:}, 'tau_d_spread', 0.1);
added = {'ev_top_tau', 'rate_edge', 'tau_d_vector'};
all_passed = check('ospec_run: no option and a spread of 0 save the same, with no field of the option', ...
    isequaln(no_seconds(Ra), no_seconds(Rz)) && ~any(isfield(Ra, added)) && ...
    ~isfield(Ra.opts, 'tau_d_spread') && ~isfield(Ra.build, 'tau_d_args')) && all_passed;
m_s = ospec_measures(Rs);
all_passed = check('ospec_run with 0.1: the rate twins, the edge and the realized values, shared by the conditions', ...
    all(isfield(Rs, added)) && isfield(Rs.cal, 'ev_M_tau') && isfield(Rs.ref, 'ev_W_tau') && isfield(Rs.mode, 'lam_tau') && ...
    isfield(Rs.dense, 'mode_lam_M_tau') && Rs.tau_d == 0.1 && numel(unique(Rs.tau_d_vector)) == 30 && ...
    isequal(Rs.tau_d_vector, Rs2.tau_d_vector) && all(isfinite(Rs.rate_edge)) && ...
    isequal(m_s.rate_top, Rs.rate_top) && isequal(m_s.rate_edge, Rs.rate_edge) && ...
    isequal(Rs.rate_top, (real(Rs.ev_top_tau(1, :)) - 1) / 0.1)) && all_passed;
on = cfg0; on.tau_d_spread = 0.1;
plans = {@outlier_spectra_stage_plan, @outlier_structures_stage_plan, @eigenvalue_density_stage_plan, ...
    @frequency_response_stage_plan, @switch_boundary_stage_plan};
ok = true;
for k = 1:numel(plans)
    try
        c = on;
        pl = plans{k}(c);
        if k <= 2; ok = ok && isequal(pl.tau_d_spread, 0.1); end
        if k == 5; ok = ok && isequal(pl.run.tau_d_spread, 0.1); end
    catch err
        fprintf('    %s: %s\n', func2str(plans{k}), err.message);
        ok = false;
    end
end
all_passed = check('the five plan functions take the setting (and hand it to the run where they make one)', ok) && all_passed;

fprintf('\n');
if all_passed
    fprintf('=== ALL TESTS PASSED ===\n');
else
    fprintf('=== SOME TESTS FAILED ===\n');
    error('test_tau_d_spread_outlier:Failed', 'Some tests failed.');
end

%% ------------------------------------------------------------------------
function ok = check(name, cond)
if cond
    fprintf('  PASS: %s\n', name);
else
    fprintf('  FAIL: %s\n', name);
end
ok = logical(cond);
end

function R = no_seconds(R)
% A run without its wall times (R.seconds, and those of the full and dense passes).
R = rmfield(R, 'seconds');
if ~isempty(R.full); R.full = rmfield(R.full, 'seconds'); end
if ~isempty(R.dense); R.dense = rmfield(R.dense, 'seconds'); end
end

function e = set_distance(a, b)
% The largest distance from an element of a to its nearest in b, and back.
a = a(:); b = b(:);
e = max([max(min(abs(a - b.'), [], 2)), max(min(abs(b - a.'), [], 2))]);
end
