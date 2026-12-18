function files = rust_import_mc_gain_sweep(run_dir, h5_files)
%RUST_IMPORT_MC_GAIN_SWEEP The crate's mc_gain_sweep grids as the files MATLAB's stage writes.
%
%   files = rust_import_mc_gain_sweep(run_dir, h5_files)
%
%   run_dir    the run folder
%   h5_files   the crate's files, absolute, one per grid:
%              <run_dir>/mc_gain_sweep/<grid>.h5 (selfcoupling, noise1d_wiener)
%   files      what was written, relative to run_dir, one per grid:
%              mc_gain_sweep_<grid>/mc_gain_sweep/mc_gain_sweep_results.mat
%
% Writes, per grid, the two variables of run_mc_gain_sweep_set, T and
% settings (save's default version), where resolve_mc_gain_sweep looks for
% them, so that read_mc_gain_sweep and the figures of Figure 6 D to F and
% S9 B, C read an imported run as they read MATLAB's own.
%
% NOTHING IS COMPUTED HERE. Every number is the crate's; what changes is
% where it sits and how it is typed:
%   - T has a row per run in MATLAB's order: the grid's jobs in the order
%     of ndgrid(first levels, second levels, seeds), the first fastest, and
%     within a job the conditions. The crate writes each measure per
%     condition as [seed, second level, first level]; the rows are those
%     arrays read first level fastest, the conditions interleaved, and the
%     axis values and seeds are the levels and seeds repeated to the same
%     rows (ndgrid). R2_delay is the matrix column of the delays;
%   - the axis columns and settings fields take the axes' column names
%     (gain_levels, preset_self_coupling, ...), as mc_sweep_axis names them
%     and the crate's file states them (first_column, second_column);
%   - failed is logical; message is '' for a run that did not fail. For a
%     failed run the crate records that it failed and not its error text
%     (printed to its standard error when it ran): the message is then the
%     fixed text 'failed (the crate keeps no message; see its log)';
%   - settings.model_args is the crate's JSON list as MATLAB's name-value
%     cell; settings.protocol the struct of the crate's protocol
%     attributes, its readout the grid's (grid_readout_signal: the root
%     attribute readout_signal is the protocol's default);
%     settings.preset_name the stage's network (mc_preset_name).
% Left out: settings.n_run, n_workers, minutes and git, which say how the
% run was made, not what it found (rust_import_tol_settings excludes them
% by name); the crate's maps, scatter statistics and root attributes of its
% format, which MATLAB's file does not have.
%
% See also: import_rust_run, h5_tree_read, run_mc_gain_sweep_set, read_mc_gain_sweep

arguments
    run_dir (1,:) char
    h5_files (1,:) cell
end
FAILED_MESSAGE = 'failed (the crate keeps no message; see its log)';
ROW = {'^(first_levels|second_levels|seeds|seed_stim|delay_s)$', '^lya_T_interval$'};
files = cell(1, numel(h5_files));
for k = 1:numel(h5_files)
    R = h5_tree_read(h5_files{k}, '/', 'row', ROW);
    need = {'grid', 'model_args', 'mc_preset_name', 'ode_solver', 'lya_T_interval', 'eta', 'rng_seed_input', ...
        'n_jobs', 'seed_stim', 'u_f_cutoff', 'u_alpha', 'grid_readout_signal'};
    missing = need(~isfield(R, need));
    if ~isempty(missing)
        error('rust_import_mc_gain_sweep:Missing', ['The crate''s file %s lacks %s: it was written by a crate ' ...
            'older than this importer.'], h5_files{k}, strjoin(missing, ', '));
    end
    conditions = strsplit(R.conditions_attr, ',');
    c1 = R.first_column; c2 = R.second_column;
    n1 = numel(R.first_levels); n2 = numel(R.second_levels); ns = numel(R.seeds);
    n_cond = numel(conditions);
    n_jobs = n1 * n2 * ns;
    rows = n_jobs * n_cond;

    % The job's values, first level fastest (ndgrid), each repeated for the
    % job's conditions.
    [F, S2, SD] = ndgrid(R.first_levels, R.second_levels, R.seeds);
    [~, ~, ST] = ndgrid(R.first_levels, R.second_levels, R.seed_stim);
    per_job = @(v) reshape(repmat(v(:).', n_cond, 1), [], 1);
    % A measure of every condition, interleaved: [seed, second, first] read
    % first level fastest.
    job_order = @(A) reshape(permute(A, [3 2 1]), [], 1);
    measure = @(name) interleave(cellfun(@(c) job_order(R.conditions.(c).(name)), conditions, ...
        'UniformOutput', false));
    R2 = zeros(rows, numel(R.delay_s));
    for c = 1:n_cond
        A = R.conditions.(conditions{c}).R2_delay;                 % [seed, second, first, delay]
        R2(c:n_cond:end, :) = reshape(permute(A, [3 2 1 4]), n_jobs, []);
    end
    condition = reshape(repmat(conditions(:), 1, n_jobs), [], 1);
    failed = logical(measure('failed'));
    message = repmat({''}, rows, 1);
    message(failed) = {FAILED_MESSAGE};

    T = table(per_job(F), per_job(S2), per_job(SD), per_job(ST), condition, measure('mc_total'), ...
        measure('horizon'), R2, measure('lle_input'), measure('lle_noinput'), measure('rate_E'), ...
        measure('rate_I'), measure('frac_pinned'), measure('frac_silent'), measure('seconds'), failed, message, ...
        'VariableNames', {c1, c2, 'seed', 'seed_stim', 'condition', 'mc_total', 'horizon', 'R2_delay', ...
        'lle_input', 'lle_noinput', 'rate_E', 'rate_I', 'frac_pinned', 'frac_silent', 'seconds', 'failed', ...
        'message'});

    protocol = struct('T_wash_sec', R.T_wash_sec, 'T_train_sec', R.T_train_sec, 'T_test_sec', R.T_test_sec, ...
        'd_max_sec', R.d_max_sec, 'fs', R.fs, 'input_type', R.input_type, 'T_hold', R.T_hold, ...
        'u_f_cutoff', R.u_f_cutoff, 'u_alpha', R.u_alpha, 'readout_signal', R.grid_readout_signal, ...
        'R2_threshold_for_horizon', R.R2_threshold_for_horizon, 'seed_net_base', R.seed_net_base, ...
        'seed_stim_base', R.seed_stim_base);
    settings = struct();
    settings.conditions = conditions;
    settings.delay_s = R.delay_s;
    settings.preset_name = R.mc_preset_name;
    settings.first_axis = R.first_axis;
    settings.second_axis = R.second_axis;
    settings.(['preset_' c1]) = R.preset_first;
    settings.(['preset_' c2]) = R.preset_second;
    settings.run_mode = R.run_mode;
    settings.([c1 '_levels']) = R.first_levels;
    settings.([c2 '_levels']) = R.second_levels;
    settings.seeds = R.seeds;
    settings.protocol = protocol;
    settings.readout_signal = R.grid_readout_signal;
    settings.ode_solver = R.ode_solver;
    settings.model_args = name_values(R.model_args);
    settings.lya_method = R.lya_method;
    settings.lya_K = R.lya_K;
    settings.lya_T_sec = R.lya_T_sec;
    settings.lya_acc_sec = R.lya_acc_sec;
    settings.lya_T_interval = R.lya_T_interval;
    settings.segment_len = R.segment_len;
    settings.n = R.n;
    settings.eta = R.eta;
    settings.rng_seed_input = R.rng_seed_input;
    settings.n_jobs = R.n_jobs;
    settings.n_failed = R.n_failed;

    folder = ['mc_gain_sweep_' R.grid '/mc_gain_sweep'];
    out_dir = fullfile(run_dir, folder);
    if ~isfolder(out_dir); mkdir(out_dir); end
    save(fullfile(out_dir, 'mc_gain_sweep_results.mat'), 'T', 'settings');
    files{k} = [folder '/mc_gain_sweep_results.mat'];
end
end

function v = interleave(columns)
% Columns of one value per job, one per condition, as one column with the
% conditions fastest.
v = reshape([columns{:}].', [], 1);
end

function nv = name_values(text)
% The crate's JSON list of names and values as MATLAB's name-value row cell.
if isempty(text) || strcmp(strtrim(text), '[]'); nv = {}; return; end
v = jsondecode(text);
if isnumeric(v) || islogical(v); v = num2cell(v); end
nv = reshape(v, 1, []);
end
