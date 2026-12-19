function files = rust_import_mc_example(run_dir, h5_files)
%RUST_IMPORT_MC_EXAMPLE The crate's mc_example stage as the file MATLAB's stage writes.
%
%   files = rust_import_mc_example(run_dir, h5_files)
%
%   run_dir    the run folder
%   h5_files   the crate's file, absolute: <run_dir>/mc_example/mc_example.h5
%   files      what was written, relative to run_dir:
%              mc_example/mc_example_data.mat
%
% Writes the variables of run_memory_capacity_example (results, MC, R2,
% delay_s, condition_names, settings; save's default version) so that
% fig_memory_capacity_example (S9 A, through fig_supp9_grouped) reads an
% imported run as it reads MATLAB's own.
%
% NOTHING IS COMPUTED HERE. Every number is the crate's; what changes is
% where it sits and how it is typed:
%   - results is a 1 x C cell of structs with MATLAB's fields in MATLAB's
%     order (predictions, t_pred, R2_d, d, delay_s, hold_len, MC), in the
%     order of the crate's condition list (the root attribute);
%   - predictions is the 1 x D struct array of the delays: the crate writes
%     y_true, y_pred and t_indices of delay d in row d of a [delay, test
%     column] array, at the test columns they belong to and NaN before;
%     each is that row with the NaN left out (y_true and y_pred columns,
%     t_indices a row, counting from 1). A delay the crate did not score
%     (all NaN) is MATLAB's empty entry; a struct array ends at its last
%     scored delay, as MATLAB's grows;
%   - MC is the row of the conditions' MC, R2 the cell of their R2_d,
%     delay_s and R2_d rows, t_pred a column;
%   - settings by MATLAB's names, preset_name the stage's network (the
%     crate's mc_preset_name; its root preset_name is the run's).
% Left out: base_args and condition_args, the name-value cells of the whole
% preset and of each condition that MATLAB's stage saves and no figure
% reads; the crate's file names the preset instead
% (rust_import_tol_settings excludes them by name).
%
% See also: import_rust_run, h5_tree_read, run_memory_capacity_example,
%           fig_memory_capacity_example

arguments
    run_dir (1,:) char
    h5_files (1,:) cell
end
FOLDER = 'mc_example';
FILE = 'mc_example_data.mat';
R = h5_tree_read(h5_files{1}, '/', 'row', {'^delay_s$', '^d$', '/R2_d$'}, 'index', {'/t_indices$'});
if ~isfield(R, 'd') || ~isfield(R, 'mc_preset_name')
    error('rust_import_mc_example:Missing', ['The crate''s file %s lacks d or mc_preset_name: it was written by ' ...
        'a crate older than this importer.'], h5_files{1});
end
condition_names = strsplit(R.conditions_attr, ',');
n_cond = numel(condition_names);
results = cell(1, n_cond);
MC = zeros(1, n_cond);
R2 = cell(1, n_cond);
for i = 1:n_cond
    g = R.conditions.(condition_names{i});
    if ~isfield(g, 't_indices')
        error('rust_import_mc_example:Missing', 'The crate''s file %s lacks t_indices.', h5_files{1});
    end
    r = struct();
    r.predictions = predictions_of(g);
    r.t_pred = R.t_pred;
    r.R2_d = g.R2_d;
    r.d = R.d;
    r.delay_s = R.delay_s;
    r.hold_len = R.hold_len;
    r.MC = g.MC;
    results{i} = r;
    MC(i) = g.MC;
    R2{i} = g.R2_d;
end
delay_s = R.delay_s;
settings = struct('preset_name', R.mc_preset_name, 'run_mode', R.run_mode, ...
    'fs', R.fs, 'T_hold', R.T_hold, 'input_type', R.input_type, ...
    'readout_signal', R.readout_signal, 'T_train_sec', R.T_train_sec, ...
    'T_test_sec', R.T_test_sec, 'T_wash_sec', R.T_wash_sec, 'd_max_sec', R.d_max_sec);
if R.lean; settings.lean = true; end
% A run with a dendritic time constant per neuron (the crate's root
% attribute tau_d_spread): MATLAB's stage then saves the setting and the
% variable tau_d_vector, the network's realized values (n x 1).
save_extra = {};
if isfield(R, 'tau_d_spread')
    settings.tau_d_spread = reshape(R.tau_d_spread, 1, []);
    tau_d_vector = R.tau_d(:); %#ok<NASGU>
    save_extra = {'tau_d_vector'};
end

out_dir = fullfile(run_dir, FOLDER);
if ~isfolder(out_dir); mkdir(out_dir); end
save(fullfile(out_dir, FILE), 'results', 'MC', 'R2', 'delay_s', 'condition_names', 'settings', save_extra{:});
files = {[FOLDER '/' FILE]};
end

function P = predictions_of(g)
% The delays' rows of [delay, test column], without their NaN; MATLAB's
% struct array of the scored delays, empty entries where none was scored.
n_delay = size(g.t_indices, 1);
scored = find(any(~isnan(g.t_indices), 2), 1, 'last');
if isempty(scored); P = struct(); return; end
P = struct('y_true', cell(1, scored), 'y_pred', [], 't_indices', []);
for d = 1:min(scored, n_delay)
    keep = ~isnan(g.t_indices(d, :));
    if ~any(keep); continue; end
    P(d).y_true = g.y_true(d, keep).';
    P(d).y_pred = g.y_pred(d, keep).';
    P(d).t_indices = g.t_indices(d, keep);
end
end
