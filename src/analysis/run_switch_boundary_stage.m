function detail = run_switch_boundary_stage(cfg, run_dir, plan)
% RUN_SWITCH_BOUNDARY_STAGE The predicted edge of the eigenvalue bulk at the sampled states of the switching run.
%
%   detail = RUN_SWITCH_BOUNDARY_STAGE(cfg, run_dir, plan)
%
% The run half of the opt-in stage 'switch_boundary' (Plan 4, package F3);
% plan = switch_boundary_stage_plan(cfg). Writes
% <run_dir>/switch_boundary/switch_boundary_data.mat and returns one line
% about it. switch_boundary_load reads it back; fig_main_transients draws
% it over the pooled eigenvalue density of the same states.
%
% PER CONDITION
%   1. The switching run of the local_lyapunov stage is made again: the
%      model arguments of local_lyapunov_run_setup (the function that
%      stage builds its models from), the same seeding call before the
%      build, no Lyapunov pass, the trajectory kept. Integrated in the
%      client, as that stage does.
%   2. The states at plan.state_times are taken by the rule of
%      run_local_lyapunov's spectra_along_run (the first stored row at or
%      after each time).
%   3. THE CHECK THAT THIS IS THE SAME RUN. When the run directory holds
%      the local_lyapunov stage's spectra file, the state times and the
%      root-mean-square frozen gain at every state
%      (frozen_gain_disk_at_states, what that stage saved in disk_by_cond)
%      are compared with it; a relative difference above plan.match_rtol is
%      the error :TrajectoryMismatch, because the boundary would then not
%      belong to the eigenvalues it is drawn over. The largest difference
%      is saved (results(i).match). Without that file the check is skipped
%      and match.checked is false.
%   4. At every state: the frozen radius R_frozen (fresp_radius of the
%      frozen gains) and, when the condition has slow variables, the
%      radius R(z) on the grid plan.sigma + i plan.w (fresp_gain,
%      fresp_radius; without slow variables R(z) = R_frozen everywhere),
%      and the predicted abscissa of that state (fresp_plane_edge).
%
% HOW THE STATES ARE POOLED, and why. The heat map pools the eigenvalues
% of all sampled states, so one curve has to stand for them. Saved for it:
% the MEDIAN over the states of R(z) at every grid point (R_median) and
% the median frozen radius (R_frozen_median). The curve R_median(z) =
% |1 + tau_d z| has a plain reading, since at a fixed z the threshold
% |1 + tau_d z| is the same for every state: inside it, at least half of
% the sampled states are predicted to hold bulk eigenvalues at z. A mean
% of R would be pulled by the few states just after a switch; the outer
% envelope (any state) by one state alone. The per-state planes are saved
% too (R_states, single), so another pooling can be drawn without a rerun.
%
% Saved: results(i) per condition (name, tau_d, has_slow, t, rms_gain,
% R_frozen (1 x states), R_frozen_median, R_states (states x n_sigma x n_w,
% single), R_median (n_sigma x n_w), edge_states (1 x states), edge_median
% (fresp_plane_edge of R_median), match, seconds) and settings (the run,
% the grid, the pooling in words, the input directions when the run has
% them).
%
% A DENDRITIC TIME CONSTANT PER NEURON (plan.run.tau_d_spread, as the
% local_lyapunov stage's run has it; item 10 of
% docs/TAU_D_SPREAD_DEFINITIONS.md, FractionalReservoirRust, accepted by
% Tom 2026-12-18). The bulk is {z : R~(z) >= 1}, R~ the radius of the
% dendrite-filtered gains, and there is no scalar threshold. Saved with
% tau_d the NOMINAL value:
%   R_states, R_median   the threshold-referred planes R~(z) |1 + tau_d z|
%            (taud_plane) under their names, so that their region
%            >= |1 + tau_d z| is exactly R~ >= 1 and fresp_plane_edge,
%            switch_boundary_height and the figure read them unchanged; a
%            condition without slow variables has a plane too (its gains
%            are frozen, but the dendrites still filter)
%   edge_states, edge_median   fresp_plane_edge of them, as now; without
%            slow variables the exact real root of R~_frozen(x) = 1
%            (taud_real_edge) at each state, and for the median the root of
%            the median over states of R~_frozen(x) = 1 (frozen_median_edge)
%   R_frozen, R_frozen_median   the frozen radius of M, units of W, as now
%   (added) R_frozen_plane      n_sigma x n_w: the median over the states of
%            the frozen threshold-referred plane; its contour against
%            |1 + tau_d z| is the frozen-gain boundary, an almost-circle,
%            which the figure draws in place of the circle
%   (added) edge_frozen_states, edge_frozen_median   the frozen edge on the
%            real axis (taud_real_edge per state; the root of the median)
%   (added) tau_d_vector        the n values; settings.tau_d_spread
% The check against the local_lyapunov stage reads the rms frozen gain,
% which holds no time constant (frozen_gain_disk_at_states 'nan').
%
% See also: switch_boundary_stage_plan, switch_boundary_load,
%           local_lyapunov_run_setup, fresp_gain, fresp_radius, fresp_plane_edge

arguments
    cfg     (1,1) struct
    run_dir (1,:) char
    plan    (1,1) struct
end

verbose = plan.verbose;
out_dir = fullfile(run_dir, plan.folder);
if ~isfolder(out_dir); mkdir(out_dir); end
data_file = fullfile(out_dir, 'switch_boundary_data.mat');
if isfile(data_file); delete(data_file); end   % never leave a file of an earlier run beside a failed one

run = plan.run;
if any(strcmp(run.input_directions, 'worst_case')) && isempty(run.input_worst_case)
    run.input_worst_case = fullfile(run_dir, 'transient_gain', 'transient_gain_data.mat');   % the same run's stage
end
setup = local_lyapunov_run_setup(run);
saved = saved_spectra(run_dir, plan);
n_states = numel(plan.state_times);
sigma = plan.sigma; w = plan.w;
vprintf(verbose, 'minimal', '  switch_boundary: %d condition(s), %d states each, grid %d x %d\n', ...
    numel(plan.conditions), n_states, numel(sigma), numel(w));

n_workers = 0;
if plan.use_parallel
    pool = pool_ensure();
    if ~isempty(pool); n_workers = pool.NumWorkers; end
end

t_stage = tic;
results = struct('name', plan.conditions, 'tau_d', [], 'has_slow', [], 't', [], 'rms_gain', [], ...
    'R_frozen', [], 'R_frozen_median', [], 'R_states', [], 'R_median', [], ...
    'edge_states', [], 'edge_median', [], 'match', [], 'seconds', []);
for i = 1:numel(plan.conditions)
    t0 = tic;
    name = plan.conditions{i};
    rng(0, 'twister');                                   % as run_local_lyapunov seeds before its build
    args = setup.args_for(name);
    m = build_from_preset(setup.preset_name, name, args{:}, 'lya_method', 'none', 'store_full_state', true);
    m.run();
    half_step = 0.5 / m.fs;
    idx = arrayfun(@(tt) find(m.t_out >= tt - half_step, 1, 'first'), plan.state_times);
    assert(numel(unique(idx)) == n_states, 'run_switch_boundary_stage:States', ...
        'The run stores fewer than %d distinct states over [%g, %g] s.', n_states, plan.state_times([1 end]));
    per_neuron = ~isempty(m.tau_d_vector);
    if per_neuron
        % The disk's tau_d is not defined with one per neuron (item 12, not
        % this stage's); its rms gain, which the check reads, is.
        disk = frozen_gain_disk_at_states(m, idx, 'nan');
    else
        disk = frozen_gain_disk_at_states(m, idx);
    end
    match = check_same_run(saved, name, disk, plan.match_rtol);

    params = m.get_params();
    S = m.S_out(idx, :)';                                % one state per column
    tau_nominal = m.tau_d; tau_d_vector = m.tau_d_vector;
    clear m
    ws = fresp_weight_stats(params);
    [ws, tau_d] = ospec_with_tau(ws, params, tau_nominal);
    has_slow = params.state_layout.N > params.n;
    R_frozen = zeros(1, n_states);
    R_states = zeros(n_states, numel(sigma), numel(w), 'single');
    edge_states = nan(1, n_states);
    if per_neuron
        R_frozen_states = zeros(n_states, numel(sigma), numel(w), 'single');
        edge_frozen_states = nan(1, n_states);
        d_frozen = cell(1, n_states);
        parfor (k = 1:n_states, n_workers)
            [~, d_inf] = fresp_gain(S(:, k), params, 0);
            d_frozen{k} = real(d_inf);
            R_frozen(k) = fresp_radius(d_inf, ws);
            Rf = taud_plane(S(:, k), params, ws, sigma, w, false, tau_d);
            R_frozen_states(k, :, :) = Rf;
            ef = taud_real_edge(real(d_inf), ws, ws.tau);
            edge_frozen_states(k) = ef;
            if has_slow
                Rp = taud_plane(S(:, k), params, ws, sigma, w, true, tau_d);
                R_states(k, :, :) = Rp;
                edge_states(k) = fresp_plane_edge(Rp, sigma, w, tau_d);
            else
                R_states(k, :, :) = Rf;
                edge_states(k) = ef;                      % exact, not read off the grid
            end
        end
    else
        parfor (k = 1:n_states, n_workers)
            [Rp, R_frozen(k)] = plane_radius(S(:, k), params, ws, sigma, w, has_slow);
            R_states(k, :, :) = Rp;
            if has_slow
                edge_states(k) = fresp_plane_edge(Rp, sigma, w, tau_d);
            else
                edge_states(k) = (R_frozen(k) - 1) / tau_d;   % the frozen circle is the boundary: exact, not read off the grid
            end
        end
    end
    R_median = squeeze(median(double(R_states), 1));
    results(i).tau_d = tau_d;
    results(i).has_slow = has_slow;
    results(i).t = disk.t(:)';
    results(i).rms_gain = disk.rms_gain(:)';
    results(i).R_frozen = R_frozen;
    results(i).R_frozen_median = median(R_frozen);
    results(i).R_states = R_states;
    results(i).R_median = R_median;
    results(i).edge_states = edge_states;
    if per_neuron
        edge_frozen_median = frozen_median_edge(d_frozen, ws);
        if has_slow
            results(i).edge_median = fresp_plane_edge(R_median, sigma, w, tau_d);
        else
            results(i).edge_median = edge_frozen_median;
        end
    elseif has_slow
        results(i).edge_median = fresp_plane_edge(R_median, sigma, w, tau_d);
    else
        results(i).edge_median = (results(i).R_frozen_median - 1) / tau_d;
    end
    results(i).match = match;
    results(i).seconds = toc(t0);
    frozen_edge = (results(i).R_frozen_median - 1) / tau_d;
    if per_neuron
        results(i).R_frozen_plane = squeeze(median(double(R_frozen_states), 1));
        results(i).edge_frozen_states = edge_frozen_states;
        results(i).edge_frozen_median = edge_frozen_median;
        results(i).tau_d_vector = tau_d_vector;
        frozen_edge = edge_frozen_median;
    end
    vprintf(verbose, 'minimal', ['    %-14s frozen edge %+.2f 1/s, edge of the median boundary %+.2f 1/s ' ...
        '(per state %+.2f to %+.2f); same run as local_lyapunov: %s; %.0f s\n'], name, ...
        frozen_edge, results(i).edge_median, min(edge_states), max(edge_states), ...
        match.text, results(i).seconds);
end

settings = struct('preset_name', setup.preset_name, 'run_mode', cfg_mode(cfg), 'seeds', setup.seeds, ...
    'T', setup.T, 'fs', setup.fs, 'ode_solver', setup.solver, 'lya_T_interval', [setup.acc_start setup.T], ...
    'simulation_start_s', setup.simulation_start_s, 'step_duration_s', setup.step_duration_s, ...
    'n_override', setup.n_override, 'n_samples', plan.n_samples, 'state_times', plan.state_times, ...
    'sigma', sigma, 'w', w, 'input_directions', {setup.input_directions}, 'match_rtol', plan.match_rtol, ...
    'n_workers', n_workers, 'minutes', toc(t_stage) / 60, ...
    'trajectory', 'the switching-input run of the local_lyapunov stage, made again (local_lyapunov_run_setup)', ...
    'pooling', ['R_median is the median over the sampled states of the predicted bulk radius R(z) at each grid point; ' ...
        'inside the curve R_median(z) = |1 + tau_d z| at least half of the states are predicted to hold bulk ' ...
        'eigenvalues at z. R_frozen_median is the median frozen radius: the circle |1 + tau_d z| = R_frozen_median.']);
if isfield(plan.run, 'tau_d_spread') && ~isempty(plan.run.tau_d_spread)
    settings.tau_d_spread = plan.run.tau_d_spread;          % only with the option
    settings.pooling = ['With a dendritic time constant per neuron (tau_d the nominal value): R_states and R_median ' ...
        'are the threshold-referred radius R~(z) |1 + tau_d z|, R~ the radius of the gains d_j / (1 + z tau_j), so ' ...
        'that inside the curve R_median(z) = |1 + tau_d z| at least half of the states are predicted to hold bulk ' ...
        'eigenvalues at z. R_frozen_plane is the median frozen threshold-referred radius: its curve against ' ...
        '|1 + tau_d z| is the frozen-gain boundary. R_frozen_median stays the median frozen radius of M (units of W).'];
end
cond_names = plan.conditions;
save(data_file, 'results', 'cond_names', 'settings', '-v7.3');
detail = sprintf('%s (%d conditions x %d states, grid %d x %d)', data_file, numel(plan.conditions), ...
    n_states, numel(sigma), numel(w));
end

%% ------------------------------------------------------------------------
function [Rp, R_frozen] = plane_radius(S, params, ws, sigma, w, has_slow)
% The predicted radius on the grid sigma + i w (n_sigma x n_w, single) and
% the frozen radius, at one state.
[~, d_inf] = fresp_gain(S, params, 0);
R_frozen = fresp_radius(d_inf, ws);
n_sigma = numel(sigma); n_w = numel(w);
if ~has_slow
    Rp = repmat(single(R_frozen), n_sigma, n_w);
    return;
end
[SG, WW] = ndgrid(sigma, w);
zz = complex(SG(:), WW(:)).';
Rp = zeros(1, numel(zz), 'single');
chunk = 2000;                               % C x n x chunk complex gains at a time
for c0 = 1:chunk:numel(zz)
    sel = c0:min(c0 + chunk - 1, numel(zz));
    Rp(sel) = single(fresp_radius(fresp_gain(S, params, zz(sel)), ws));
end
Rp = reshape(Rp, n_sigma, n_w);
end

function x = frozen_median_edge(d_frozen, ws)
% The real root of median_k R~_k(x) = 1 over the states: the frozen edge of
% the pooled boundary. Right of every pole each R~_k falls strictly, and so
% does their median, which crosses 1 between the smallest and the largest
% of the states' own roots (taud_real_edge). The halvings of taud_real_edge,
% on the median.
K = numel(d_frozen);
roots = zeros(1, K);
for k = 1:K
    roots(k) = taud_real_edge(d_frozen{k}, ws, ws.tau);
end
a = min(roots); b = max(roots);
if a >= b; x = a; return; end
for it = 1:400
    m = a + (b - a) / 2;
    if m <= a || m >= b; break; end
    R = zeros(1, K);
    for k = 1:K
        R(k) = taud_radius_at(d_frozen{k}, ws, m);
    end
    if median(R) >= 1
        a = m;
    else
        b = m;
    end
end
x = a + (b - a) / 2;
end

function R = taud_radius_at(d, ws, x)
% R~(x) of real gains d at a real rate x (taud_real_edge's radius).
C = size(d, 1);
f = 1 + x .* reshape(ws.tau, 1, []);
V = zeros(C);
for p = 1:C
    for q = 1:C
        g = d(p, ws.ti{q}) ./ f(ws.ti{q});
        V(p, q) = ws.s2(p, q) * sum(abs(g).^2);
    end
end
R = sqrt(max(0, max(real(eig(V)))));
end

function saved = saved_spectra(run_dir, plan)
% What the local_lyapunov stage saved about its sampled states, when it is
% in this run directory: the state times and the frozen gains per condition.
saved = [];
f = fullfile(run_dir, 'local_lyapunov', 'local_lyapunov_spectra.mat');
if ~isfile(f); return; end
D = load(f, 'cond_names', 'disk_by_cond', 'state_times');
if ~all(isfield(D, {'cond_names', 'disk_by_cond', 'state_times'})); return; end   % a file from before the gains were saved
saved = struct('file', f, 'cond_names', {D.cond_names}, 'disk', {D.disk_by_cond}, 'state_times', D.state_times(:)');
if numel(saved.state_times) ~= numel(plan.state_times) || ...
        max(abs(saved.state_times - plan.state_times)) > 0.5 / max(1, plan.run.fs) + 1e-9
    error('run_switch_boundary_stage:TrajectoryMismatch', ...
        ['%s holds %d states over [%g, %g] s; this stage was asked for %d over [%g, %g] s. The boundary must be ' ...
         'computed at the states of the heat map: run both stages from one config.'], f, numel(saved.state_times), ...
        saved.state_times([1 end]), numel(plan.state_times), plan.state_times([1 end]));
end
end

function match = check_same_run(saved, name, disk, rtol)
match = struct('checked', false, 'max_rel_diff', NaN, 'file', '', 'text', 'not checked (no spectra file in the run directory)');
if isempty(saved); return; end
k = find(strcmp(saved.cond_names, name));
if ~isscalar(k)
    match.text = 'not checked (the spectra file lacks this condition)';
    return;
end
ref = saved.disk{k}.rms_gain(:);
rel = max(abs(disk.rms_gain(:) - ref) ./ max(abs(ref), realmin));
match.checked = true; match.max_rel_diff = rel; match.file = saved.file;
match.text = sprintf('frozen gains at the %d states agree to %.3g (relative)', numel(ref), rel);
if ~(rel <= rtol)
    error('run_switch_boundary_stage:TrajectoryMismatch', ...
        ['The rebuilt run of ''%s'' is not the run of %s: the root-mean-square frozen gain at the sampled states ' ...
         'differs by up to %.3g (relative; allowed %.3g). The boundary would not belong to the saved eigenvalues.'], ...
        name, saved.file, rel, rtol);
end
end

function mode = cfg_mode(cfg)
mode = '';
if isfield(cfg, 'run_mode'); mode = cfg.run_mode; end
end
