function files = rust_import_paper_illustrations(run_dir, h5_files)
%RUST_IMPORT_PAPER_ILLUSTRATIONS The crate's paper_illustrations stage as the two files MATLAB's stage writes.
%
%   files = rust_import_paper_illustrations(run_dir, h5_files)
%
%   run_dir    the run folder
%   h5_files   the crate's files, absolute, in the registry's order:
%              <run_dir>/representative_dynamics/representative_dynamics.h5
%              <run_dir>/single_neuron/single_neuron.h5
%   files      what was written, relative to run_dir:
%              representative_dynamics/representative_dynamics_data.mat
%              single_neuron/single_neuron_data.mat
%
% Writes the two variables of run_paper_illustrations (results, a 1 x m
% struct array, and settings; -v7.3, as the stage saves them), field for
% field in the stage's order, so that fig_main2_dynamics (Figure 2) and
% fig_single_neuron_revised (S2) read an imported run as they read
% MATLAB's own.
%
% NOTHING IS COMPUTED HERE. Every number is the crate's; what changes is
% where it sits and how it is typed:
%   - the traces (u, x, r, syn, sfa, std, b1) and the medians (r_med,
%     syn_med) are [time][neuron] and [time][type] in the crate's file and
%     neuron x time, type x time in MATLAB's: transposed;
%   - selected is the crate's selected/<type> (indices from 0, h5_tree_read
%     'index') as a 1 x C cell of rows, in the order of cell_type_names;
%   - display_window, T_range, seeds, lya_T_interval are rows; t (pd.t, a
%     column: the field map said a row, the stage's file says otherwise), t_lya,
%     local_lambda and finite_lambda columns, and MATLAB's [] (0 x 0) where
%     the crate's are empty (the isolated neuron has no estimate);
%   - LLE is the crate's lle, which it writes as the text 'NaN' where there
%     is no estimate (an HDF5 attribute of JSON has no NaN): that text is
%     NaN here;
%   - the conditions are in the order of the root attribute conditions,
%     not the groups' (alphabetical) order;
%   - the Lyapunov settings (lya_K, lya_dt, lya_T_interval, lya_warmup)
%     are in settings where the crate wrote them, the network's file only.
%
% What the crate's files have and MATLAB's have not (the root attributes
% format, stage, variant, generator, conditions, fs_saved, n_override; per
% condition n_selected_per_type) is not imported, nor is the crate's third
% file of the stage, single_neuron/synapse_steps.h5 (S2's panel B, which
% MATLAB's figure computes from the preset and reads no file for).
%
% See also: import_rust_run, h5_tree_read, run_paper_illustrations, fig_main2_dynamics

arguments
    run_dir (1,:) char
    h5_files (1,:) cell
end
VARIANTS = {'representative_dynamics', 'single_neuron'};
ROW = {'^(display_window|seeds|t_range|lya_T_interval)$', '/selected/\w+$'};
INDEX = {'/selected/\w+$'};
TRACES = {'u', 'x', 'r', 'syn', 'sfa', 'std', 'b1'};
if numel(h5_files) ~= numel(VARIANTS)
    error('rust_import_paper_illustrations:Files', 'Two files expected (%s), %d given.', strjoin(VARIANTS, ', '), numel(h5_files));
end
files = cell(1, numel(VARIANTS));
for v = 1:numel(VARIANTS)
    R = h5_tree_read(h5_files{v}, '/', 'row', ROW, 'index', INDEX);
    if ~strcmp(R.variant, VARIANTS{v})
        error('rust_import_paper_illustrations:Variant', '%s holds the variant %s, not %s.', h5_files{v}, R.variant, VARIANTS{v});
    end
    names = rust_import_text_list(R.conditions);
    rows = cell(1, numel(names));
    for c = 1:numel(names)
        g = R.(names{c});
        types = rust_import_text_list(g.cell_type_names);
        r = struct('name', names{c}, 'title', g.title, 't', g.t);
        for k = 1:numel(TRACES); r.(TRACES{k}) = g.(TRACES{k}).'; end
        r.std_model = g.std_model;
        r.selected = cellfun(@(q) g.selected.(q), types, 'UniformOutput', false);
        r.n = g.n;
        r.cell_type_names = types;
        r.t_lya = column_or_empty(g.t_lya);
        r.local_lambda = column_or_empty(g.local_lambda);
        r.finite_lambda = column_or_empty(g.finite_lambda);
        r.LLE = g.lle;
        if ischar(r.LLE) && strcmp(r.LLE, 'NaN'); r.LLE = NaN; end
        r.r_med = g.r_med.';
        r.syn_med = g.syn_med.';
        % Only the network's, in a run with a dendritic time constant per neuron (the plan's tau_d_spread).
        if isfield(g, 'tau_d'); r.tau_d_vector = g.tau_d(:); end
        rows{c} = r;
    end
    results = [rows{:}];
    settings = struct('preset_name', R.preset_name, 'display_window', R.display_window, 'step_time', R.step_time, ...
        'step_off', R.step_off, 'step_amplitude', R.step_amplitude, 'neurons_per_type', R.neurons_per_type, ...
        'T_range', R.t_range, 'fs', R.fs, 'seeds', R.seeds, 'protocol', R.protocol, 'lya_method', R.lya_method);
    for f = {'lya_K', 'lya_dt', 'lya_T_interval', 'lya_warmup'}
        if isfield(R, f{1}); settings.(f{1}) = R.(f{1}); end
    end
    if isfield(R, 'tau_d_spread'); settings.tau_d_spread = reshape(R.tau_d_spread, 1, []); end
    settings.ode_solver = R.ode_solver;
    settings.sigma_u = R.sigma_u;
    out_dir = fullfile(run_dir, VARIANTS{v});
    if ~isfolder(out_dir); mkdir(out_dir); end
    file = [VARIANTS{v} '_data.mat'];
    save(fullfile(out_dir, file), 'results', 'settings', '-v7.3');
    files{v} = [VARIANTS{v} '/' file];
end
end

%% ------------------------------------------------------------------------
function v = column_or_empty(v)
% A series as MATLAB's stage holds it: a column, or [] (0 x 0) when empty.
if isempty(v); v = []; else; v = v(:); end
end
