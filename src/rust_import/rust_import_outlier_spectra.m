function files = rust_import_outlier_spectra(run_dir, h5_files)
%RUST_IMPORT_OUTLIER_SPECTRA The crate's outlier_spectra stage as the files MATLAB's stage writes.
%
%   files = rust_import_outlier_spectra(run_dir, h5_files)
%
%   run_dir    the run folder
%   h5_files   the crate's file, absolute:
%              <run_dir>/outlier_spectra/outlier_spectra.h5
%   files      what was written, relative to run_dir: the index and one
%              file per run
%
% Writes what run_outlier_spectra_stage leaves in <run_dir>/outlier_spectra:
%   ospec_<network>_<condition>_s<a>-<b>.mat   one per run, the variable R
%              (-v7, as ospec_run saves it): rust_import_ospec_run
%   ospec_index.mat   runs, a table with one row per run in the plan's
%              order (seeds outermost), and settings, the plan as resolved
% so that ospec_read_index, ospec_load_run and through them
% outlier_fig_data and the figures of Figure 4 and S7 read an imported run
% as they read MATLAB's own.
%
% NOTHING IS COMPUTED HERE (see rust_import_ospec_run for a run). Of the
% index:
%   - the rows are the crate's runs in the order of its root attribute
%     runs; has_full_series and has_dense are both the run's attribute
%     full, as in MATLAB's stage, where one option sets the two;
%   - ok is true and message empty for every row: the crate writes a stage
%     file only when every run finished (a failed run fails the stage);
%   - seconds, the wall-clock time of a run, is NaN: the crate times its
%     five passes (R.seconds) and not their sum. No figure reads it;
%   - settings holds the knobs the crate states, by MATLAB's names, and
%     folder, the folder written here. chunk_s (MATLAB integrates in
%     pieces; the crate does not), verbose, n_workers and minutes are
%     properties of a MATLAB run and are left out; run_mode is the mode the
%     crate stamped its file with.
%
% See also: rust_import_ospec_run, import_rust_run, ospec_read_index,
%           ospec_load_run, run_outlier_spectra_stage

arguments
    run_dir (1,:) char
    h5_files (1,:) cell
end
FOLDER = 'outlier_spectra';
file = h5_files{1};
root = h5_group_attrs(file, '/');
names = rust_import_text_list(root.runs);
out_dir = fullfile(run_dir, FOLDER);
if ~isfolder(out_dir); mkdir(out_dir); end

n = numel(names);
T = struct('network', {cell(n, 1)}, 'condition', {cell(n, 1)}, 'seed1', nan(n, 1), 'seed2', nan(n, 1), ...
    'file', {cell(n, 1)}, 'has_full_series', false(n, 1), 'has_dense', false(n, 1), 'window_s', nan(n, 1), ...
    'dt_sample', nan(n, 1), 'ok', true(n, 1), 'seconds', nan(n, 1), 'message', {repmat({''}, n, 1)});
files = cell(1, n);
for k = 1:n
    R = rust_import_ospec_run(file, names{k}, root);
    A = h5_group_attrs(file, ['/runs/' names{k}]);
    T.network{k} = R.network;
    T.condition{k} = R.condition;
    T.seed1(k) = R.seed(1);
    T.seed2(k) = R.seed(2);
    T.file{k} = [names{k} '.mat'];
    T.has_full_series(k) = logical(A.full);
    T.has_dense(k) = logical(A.full);
    T.window_s(k) = A.window_s;
    T.dt_sample(k) = A.dt_sample;
    save(fullfile(out_dir, T.file{k}), 'R', '-v7');
    files{k} = [FOLDER '/' T.file{k}];
end
runs = struct2table(T);

settings = struct();
settings.networks = rust_import_text_list(root.networks);
settings.full_networks = rust_import_text_list(root.full_networks);
settings.long_networks = rust_import_text_list(root.long_networks);
for f = {'n_seeds', 'T_settle', 'window_s', 'full_window_s', 'dt_sample', 'full_dt_sample', 'n_cal', 'n_null', ...
        'n_shuffle', 'n_top', 'n_keep', 'dt_vectors', 'dt_mode', 'dt_full', 'k_full', 'x_thr', 'lya_K', 'lya_window_s', ...
        'fs', 'n_override'}
    settings.(f{1}) = root.(f{1});
end
settings.conditions = rust_import_text_list(root.conditions);
settings.seeds = reshape(root.seeds, 2, []).';
settings.ode_solver = root.ode_solver;
settings.folder = FOLDER;
settings.preset_name = root.preset_name;
settings.run_mode = root.fracres_mode;
% A dendritic time constant per neuron: the plan's setting, only with it.
if isfield(root, 'tau_d_spread'); settings.tau_d_spread = reshape(root.tau_d_spread, 1, []); end
save(fullfile(out_dir, 'ospec_index.mat'), 'runs', 'settings');
files = [{[FOLDER '/ospec_index.mat']}, files];
end
