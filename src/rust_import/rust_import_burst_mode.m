function files = rust_import_burst_mode(run_dir, h5_files)
%RUST_IMPORT_BURST_MODE The crate's burst_mode stage as the files MATLAB's run_burst_mode_stage writes.
%
%   files = rust_import_burst_mode(run_dir, h5_files)
%
%   run_dir    the run folder (of the stimulation bundle, where MATLAB's
%              ied_stim_run runs the stage: <run_dir>/burst_mode)
%   h5_files   the crate's file, absolute: <run_dir>/burst_mode/burst_mode.h5
%   files      what was written, relative to run_dir
%
% Writes what run_burst_mode_stage leaves in <run_dir>/burst_mode, so that
% bm_load_runs and through it Figure 7's bursting panels (bm_fig8_panels,
% fig_burst_mode) and S10 B to D read an imported run as MATLAB's own:
%   burst_mode_s<a>-<b>.mat   one per network, the variable R (-v7.3, as
%                      there), the struct bm_run_network returns, its
%                      fields in that function's order
%   burst_mode_index.mat   runs, a table with one row per network in the
%                      plan's order (the summary row's 29 columns, then
%                      file, keep_ev, ok, message), and settings, the plan
%                      as resolved with n_workers and minutes
%
% NOTHING IS COMPUTED HERE. Of what is not a copy of a dataset:
%   - complex numbers are the crate's pairs (<name>_re, <name>_im) put
%     together. The series bm_run_network fills into complex arrays (z1,
%     net, ev) are complex whatever their values; eig's results (ev_W,
%     K_struct_eig) are real when every imaginary part is zero, as eig
%     returns them. ev is single, as MATLAB keeps it (the crate rounds it
%     to single precision before it writes it).
%   - what the crate leaves out because it is empty (no burst, no
%     crossing, no lead) is MATLAB's empty row (1 x 0); ev of an arm that
%     does not keep it is MATLAB's [] (0 x 0).
%   - the crate's extra series (z1_multiplicity, multiplicity, the
%     continuation's is_coarse; ISSUES FR-052 of the crate) are not
%     written: MATLAB's R has no such field.
%   - runs.file is the name the plan gives the network's file; runs.ok is
%     true and message empty for every row (the crate writes a stage file
%     only when every network finished); settings.folder is 'burst_mode',
%     settings.verbose 'minimal' (the stimulation bundle's), run_mode the
%     mode the crate stamped its file with; n_workers and minutes are the
%     crate's threads and wall time, which the figures' sidecars print.
%
% See also: import_rust_run, bm_load_runs, run_burst_mode_stage, bm_run_network

arguments
    run_dir (1,:) char
    h5_files (1,:) cell
end
FOLDER = 'burst_mode';
file = h5_files{1};
A = h5_group_attrs(file, '/');
names = rust_import_text_list(A.networks);
columns = rust_import_text_list(A.summary_columns);
out_dir = fullfile(run_dir, FOLDER);
if ~isfolder(out_dir); mkdir(out_dir); end
D = h5_group_datasets(file, '/');
summary_all = D.summary;                                  % [network, column]
seconds_all = D.seconds;
seeds = reshape(A.seeds, 2, []).';
n = numel(names);
rows = cell(n, 1);
files = cell(1, n);
run_files = cell(n, 1);
keep_ev = false(n, 1);
ROW = {'(^|/)(u|t_on|t_off|duration|peak_t|peak|cross_on|cross_off|lead|window)$'};
for k = 1:n
    G = h5_tree_read(file, ['/' names{k}], 'row', ROW);
    R = struct();
    R.seed = reshape(G.seed, 1, []);
    R.preset_name = A.preset_name;
    R.condition = A.condition;
    R.tau_d = G.tau_d;
    R.n = G.n;
    R.n_per_type = reshape(G.n_per_type, 1, []);
    R.cell_type_names = rust_import_text_list(A.cell_type_names);
    R.t_step = G.t_step;
    R.dc_level = G.dc_level;
    R.ode_solver = A.ode_solver;
    R.fs = A.fs;
    R.windows = struct('before', reshape(A.window_before, 1, []), 'during', reshape(A.window_during, 1, []));
    R.structure = struct('ev_W', eig_values(G.structure.ev_W_re, G.structure.ev_W_im), ...
        'R_struct', G.structure.R_struct, ...
        'K_struct_eig', eig_values(G.structure.K_struct_eig_re, G.structure.K_struct_eig_im));
    R.intact = series(G.intact);
    R.intact.u = G.intact.u;
    R.bursts = bursts(G.bursts);
    R.full = full_series(G.full);
    R.full.is_coarse = logical(G.full.is_coarse);
    C = G.check;
    R.check = struct('t_freeze', C.t_freeze, 'restart_mismatch', C.restart_mismatch, 'held_drift', C.held_drift, ...
        'nostim_pre_step_mismatch', C.nostim_pre_step_mismatch, 'M_vs_I_plus_tau_Jxx', C.M_vs_I_plus_tau_Jxx, ...
        'M_vs_W_diag_d', C.M_vs_W_diag_d);
    R.frozen = series(G.frozen);
    R.frozen.t_freeze = G.frozen.t_freeze;
    R.frozen.bursts = bursts(G.frozen.bursts);
    R.nostim = series(G.nostim);
    R.nostim.u = G.nostim.u;
    R.nostim.bursts = bursts(G.nostim.bursts);
    R.nostim.full = full_series(G.nostim.full);
    R.meas = struct('frozen_gain', crossings(G.meas.frozen_gain, {'before', 'during'}), ...
        'full', crossings(G.meas.full, {'before', 'during'}), ...
        'frozen_arm', crossings(G.meas.frozen_arm, {'during'}));
    S = G.sync;
    R.sync = struct('chi2_before', S.chi2_before, 'rho_before', S.rho_before, 'chi2_during', S.chi2_during, ...
        'rho_during', S.rho_during, 'rho_during_frozen', S.rho_during_frozen);
    R.seconds = G.seconds;
    row = array2table(summary_all(k, :), 'VariableNames', columns);
    row.seconds = seconds_all(k);
    R.summary = row;
    keep_ev(k) = logical(G.keep_ev);
    run_files{k} = sprintf('burst_mode_s%d-%d.mat', R.seed(1), R.seed(2));
    save(fullfile(out_dir, run_files{k}), 'R', '-v7.3');
    files{k} = [FOLDER '/' run_files{k}];
    rows{k} = row;
end
runs = vertcat(rows{:});
runs.file = run_files;
runs.keep_ev = keep_ev;
runs.ok = true(n, 1);
runs.message = repmat({''}, n, 1);
settings = struct('n_seeds', n, 'dc_level', A.dc_level, 'hold_dur', A.hold_dur, ...
    'noise_intensity', A.noise_intensity, 'transient_s', A.transient_s, 'dt_sample', A.dt_sample, ...
    'dt_full', A.dt_full, 'x_thr', A.x_thr, ...
    'burst', struct('thresh', A.burst_thresh, 'min_dur', A.burst_min_dur, 'merge', A.burst_merge), ...
    'tol_pre', A.tol_pre, 'tol_post', A.tol_post, 'frozen_pre_s', A.frozen_pre_s, 'keep_ev', A.keep_ev, ...
    'fs', A.fs, 'seeds', seeds, 'folder', FOLDER, 'preset_name', A.preset_name, 'condition', A.condition, ...
    'run_mode', A.fracres_mode, 'ode_solver', A.ode_solver, 'verbose', 'minimal', 'n_workers', A.n_workers, ...
    'minutes', A.minutes); %#ok<NASGU>
save(fullfile(out_dir, 'burst_mode_index.mat'), 'runs', 'settings');
files = [{[FOLDER '/burst_mode_index.mat']}, files];
end

%% ------------------------------------------------------------------------
function Q = series(G)
% An arm's series, in bm_run_network's order (series(): t, z1, coh1,
% R_eff, dbar, rate, ev, adapt, dep, dep_names).
Q = struct();
Q.t = G.t;
Q.z1 = complex(G.z1_re, G.z1_im);
Q.coh1 = G.coh1;
Q.R_eff = G.R_eff;
Q.dbar = G.dbar;
Q.rate = G.rate;
Q.ev = [];
if isfield(G, 'ev_re'); Q.ev = complex(single(G.ev_re), single(G.ev_im)); end
Q.adapt = G.adapt;
Q.dep = zeros(numel(G.t), 0);
if isfield(G, 'dep'); Q.dep = G.dep; end
Q.dep_names = rust_import_text_list(G.dep_names);
end

function F = full_series(G)
F = struct('t', G.t, 'net', complex(G.net_re, G.net_im), 'net_coh', G.net_coh, 'net_xfrac', G.net_xfrac, ...
    'abscissa', G.abscissa, 'n_net_unstable', G.n_net_unstable);
end

function B = bursts(G)
B = struct('n', G.n);
for f = {'t_on', 't_off', 'duration', 'peak_t', 'peak'}
    B.(f{1}) = zeros(1, 0);
    if isfield(G, f{1}); B.(f{1}) = G.(f{1}); end
end
end

function M = crossings(G, windows)
M = struct('cross_on', zeros(1, 0), 'cross_off', zeros(1, 0));
for f = {'cross_on', 'cross_off'}
    if isfield(G, f{1}); M.(f{1}) = G.(f{1}); end
end
for w = 1:numel(windows)
    W = G.(windows{w});
    r = struct('window', W.window, 'frac_beyond', W.frac_beyond, 'mean_re', W.mean_re, 'max_re', W.max_re, ...
        'min_re', W.min_re, 'n_bursts', W.n_bursts, 'n_cross', W.n_cross, 'n_bursts_with_cross', W.n_bursts_with_cross, ...
        'n_cross_in_burst', W.n_cross_in_burst, 'lead', zeros(1, 0), 'median_lead', W.median_lead);
    if isfield(W, 'lead'); r.lead = W.lead; end
    M.(windows{w}) = r;
end
end

function z = eig_values(re, im)
% eig's result: real when every imaginary part is zero.
z = complex(re(:), im(:));
if all(im(:) == 0); z = re(:); end
end

