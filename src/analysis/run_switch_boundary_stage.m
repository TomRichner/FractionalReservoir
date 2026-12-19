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
    % The threshold |1 + tau_d z| and the frozen edge need ONE time constant
    % (tau_d_spread_stage_table); asked before the disk, whose own refusal
    % does not name the definition this stage waits for.
    require_one_tau_d(m.tau_d_vector, 'switch_boundary', 'run_switch_boundary_stage');
    disk = frozen_gain_disk_at_states(m, idx);
    match = check_same_run(saved, name, disk, plan.match_rtol);

    params = m.get_params();
    S = m.S_out(idx, :)';                                % one state per column
    clear m
    ws = fresp_weight_stats(params);
    tau_d = params.tau_d;
    has_slow = params.state_layout.N > params.n;
    R_frozen = zeros(1, n_states);
    R_states = zeros(n_states, numel(sigma), numel(w), 'single');
    edge_states = nan(1, n_states);
    parfor (k = 1:n_states, n_workers)
        [Rp, R_frozen(k)] = plane_radius(S(:, k), params, ws, sigma, w, has_slow);
        R_states(k, :, :) = Rp;
        if has_slow
            edge_states(k) = fresp_plane_edge(Rp, sigma, w, tau_d);
        else
            edge_states(k) = (R_frozen(k) - 1) / tau_d;   % the frozen circle is the boundary: exact, not read off the grid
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
    if has_slow
        results(i).edge_median = fresp_plane_edge(R_median, sigma, w, tau_d);
    else
        results(i).edge_median = (results(i).R_frozen_median - 1) / tau_d;
    end
    results(i).match = match;
    results(i).seconds = toc(t0);
    vprintf(verbose, 'minimal', ['    %-14s frozen edge %+.2f 1/s, edge of the median boundary %+.2f 1/s ' ...
        '(per state %+.2f to %+.2f); same run as local_lyapunov: %s; %.0f s\n'], name, ...
        (results(i).R_frozen_median - 1) / tau_d, results(i).edge_median, min(edge_states), max(edge_states), ...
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
