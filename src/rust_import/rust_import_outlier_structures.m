function files = rust_import_outlier_structures(run_dir, h5_files)
%RUST_IMPORT_OUTLIER_STRUCTURES The crate's outlier_structures stage as the files MATLAB's stage writes.
%
%   files = rust_import_outlier_structures(run_dir, h5_files)
%
%   run_dir    the run folder
%   h5_files   the crate's file, absolute:
%              <run_dir>/outlier_structures/outlier_structures.h5
%   files      what was written, relative to run_dir: the two indexes and
%              one file per run that was made
%
% Writes what run_outlier_structures_stage leaves in
% <run_dir>/outlier_structures:
%   ostruct_index.mat   runs_table (one row per PLANNED run, those whose
%              weight draw failed the structural check included), checks
%              (one row per weight draw), settings, networks (1 x m struct)
%   ospec_index.mat     runs and settings of the runs that were made, as
%              run_outlier_spectra_stage writes them for the inner plan
%   ospec_<network>_<condition>_s<a>-<b>.mat   one per run made, the
%              variable R: rust_import_ospec_run
% so that ostruct_load, ostruct_figure_data and the figures of S7 B read an
% imported run as they read MATLAB's own.
%
% NOTHING IS COMPUTED HERE (see rust_import_ospec_run for a run). Of the
% indexes:
%   - runs_table is the crate's /plan, column for column, with '.mat'
%     appended to a run's name for its file; checked is logical;
%   - checks is the crate's /checks; is_rightmost and pass are logical; the
%     reason of a draw that passed is the empty text;
%   - networks: weight_seed is [] where the crate has NaN (no fixed seed),
%     and expect is [] (where the name says), NaN (no outlier intended) or
%     the plan's value, by the crate's expect_kind; a value is real where
%     its imaginary part is zero, as the plan gave it;
%   - of ospec_index.mat: ok is true and message empty for every row (the
%     crate lists only runs that finished), seconds is NaN (see
%     rust_import_outlier_spectra); its settings are the same knobs with
%     the lists the inner plan has: networks and full_networks, the names
%     of the runs made, and checks, the draws as {key, seed};
%   - settings.folder is the folder written here; chunk_s, verbose,
%     n_workers and minutes are properties of a MATLAB run and left out;
%     run_mode is the mode the crate stamped its file with.
%
% See also: rust_import_ospec_run, rust_import_outlier_spectra, import_rust_run,
%           ostruct_load, run_outlier_structures_stage

arguments
    run_dir (1,:) char
    h5_files (1,:) cell
end
FOLDER = 'outlier_structures';
file = h5_files{1};
root = h5_group_attrs(file, '/');
out_dir = fullfile(run_dir, FOLDER);
if ~isfolder(out_dir); mkdir(out_dir); end
column = @(v) reshape(rust_import_text_list(v), [], 1);

%% Every planned run
P = h5_tree_read(file, '/plan');
T = struct();
for f = {'key', 'group', 'base', 'network', 'condition'}
    T.(f{1}) = column(P.(f{1}));
end
T.seed1 = P.seed1;
T.seed2 = P.seed2;
T.realization = P.realization;
T.noise_seed = P.noise_seed;
T.file = strcat(column(P.file), '.mat');
T.checked = logical(P.checked);
runs_table = struct2table(T);

%% The structural checks
K = h5_tree_read(file, '/checks');
reasons = column(K.reasons);
reasons(cellfun(@isempty, reasons)) = {''};
C = struct('key', {column(K.keys)}, 'network', {column(K.networks)}, 'seed1', K.seed1, 'seed2', K.seed2, ...
    'target', {column(K.targets)}, 'group', {column(K.groups)}, 'lam0_re_R', K.lam0_re_R, 'lam0_im_R', K.lam0_im_R, ...
    'expect_re', K.expect_re, 'expect_im', K.expect_im, 'rel_err', K.rel_err, 'R_struct', K.R_struct, ...
    'R_theory', K.R_theory, 'is_rightmost', logical(K.is_rightmost), 'coh', K.coh, 'pr', K.pr, 'cond', K.cond, ...
    'pass', logical(K.pass), 'reason', {reasons});
checks = struct2table(C);

%% The networks as the plan states them
W = h5_tree_read(file, '/networks');
keys = column(W.key);
m = numel(keys);
names = column(W.name); groups = column(W.group); targets = column(W.target); labels = column(W.label);
kinds = column(W.expect_kind);
rows = cell(1, m);
for k = 1:m
    weight_seed = [];
    if ~any(isnan(W.weight_seed(k, :))); weight_seed = W.weight_seed(k, :); end
    switch kinds{k}
        case 'name';  expect = [];
        case 'none';  expect = NaN;
        case 'value'
            expect = W.expect(k, 1);
            if W.expect(k, 2) ~= 0; expect = complex(W.expect(k, 1), W.expect(k, 2)); end
        otherwise
            error('rust_import_outlier_structures:Expect', 'The crate''s file has the unknown expect_kind ''%s''.', kinds{k});
    end
    rows{k} = struct('key', keys{k}, 'name', names{k}, 'group', groups{k}, 'target', targets{k}, ...
        'weight_seed', weight_seed, 'expect', expect, 'label', labels{k});
end
networks = [rows{:}];

%% The settings
settings = struct();
for f = {'n_seeds', 'T_settle', 'window_s', 'dt_sample', 'n_cal', 'n_null', 'n_shuffle', 'n_top', 'n_keep', 'dt_vectors', ...
        'dt_mode', 'dt_full', 'k_full', 'x_thr', 'lya_K', 'lya_window_s', 'fs', 'n_override', 'check_tol', 'check_min_re'}
    settings.(f{1}) = root.(f{1});
end
settings.conditions = rust_import_text_list(root.conditions);
settings.seeds = reshape(root.seeds, 2, []).';
settings.ode_solver = root.ode_solver;
settings.folder = FOLDER;
settings.preset_name = root.preset_name;
settings.run_mode = root.fracres_mode;
settings.full_networks = rust_import_text_list(root.full_networks);
settings.full_window_s = root.full_window_s;
% A dendritic time constant per neuron: the plan's setting, only with it.
if isfield(root, 'tau_d_spread'); settings.tau_d_spread = reshape(root.tau_d_spread, 1, []); end
save(fullfile(out_dir, 'ostruct_index.mat'), 'runs_table', 'checks', 'settings', 'networks');

%% The runs that were made, and their index
made = rust_import_text_list(root.runs);
n = numel(made);
R_index = struct('network', {cell(n, 1)}, 'condition', {cell(n, 1)}, 'seed1', nan(n, 1), 'seed2', nan(n, 1), ...
    'file', {cell(n, 1)}, 'has_full_series', false(n, 1), 'has_dense', false(n, 1), 'window_s', nan(n, 1), ...
    'dt_sample', nan(n, 1), 'ok', true(n, 1), 'seconds', nan(n, 1), 'message', {repmat({''}, n, 1)});
files = cell(1, n);
for k = 1:n
    R = rust_import_ospec_run(file, made{k}, root);
    A = h5_group_attrs(file, ['/runs/' made{k}]);
    R_index.network{k} = R.network;
    R_index.condition{k} = R.condition;
    R_index.seed1(k) = R.seed(1);
    R_index.seed2(k) = R.seed(2);
    R_index.file{k} = [made{k} '.mat'];
    R_index.has_full_series(k) = logical(A.full);
    R_index.has_dense(k) = logical(A.full);
    R_index.window_s(k) = A.window_s;
    R_index.dt_sample(k) = A.dt_sample;
    save(fullfile(out_dir, R_index.file{k}), 'R', '-v7');
    files{k} = [FOLDER '/' R_index.file{k}];
end
runs = struct2table(R_index);
inner = settings;
inner.networks = rust_import_text_list(root.finished_networks);
inner.checks = struct('key', reshape(C.key, 1, []), 'seed', reshape(num2cell([C.seed1, C.seed2], 2), 1, []));
inner.full_networks = inner.networks;
inner.full_window_s = settings.full_window_s;
settings = inner;
save(fullfile(out_dir, 'ospec_index.mat'), 'runs', 'settings');
files = [{[FOLDER '/ostruct_index.mat'], [FOLDER '/ospec_index.mat']}, files];
end
