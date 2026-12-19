function [files, psa] = rust_import_psa(psa, G, started, run_dir)
%RUST_IMPORT_PSA One sweep of the Rust crate as the folder a ParamSpaceAnalysis2 run leaves, made by the class's own code without simulating.
%
%   [files, psa] = rust_import_psa(psa, G, started, run_dir)
%
%   psa       a ParamSpaceAnalysis2 set up as MATLAB's stage sets it up
%             and not run (rust_sweeps_setup); its output_dir is the folder
%             the dated run folder goes into
%   G         the crate's group of the same sweep (psa::Sweep::write), read
%             by h5_tree_read with 'index' on config and 'logical' on
%             success
%   started   datetime: when the crate's stage began; the folder is named
%             by it, as run() names it by its own start
%   run_dir   the run folder, to which the returned files are relative
%   files     what was written: psa_object.mat, param_space_summary.mat and
%             <condition>/param_space_results_<condition>.mat
%   psa       the object as saved: has_run, results inline
%
% HOW THE OBJECT GETS ITS RESULTS. results, the grid and has_run are private
% to the class, and run() simulates. The class's own recovery of an
% interrupted run does everything else, so that is the route (nothing of
% ParamSpaceAnalysis2 is edited or copied):
%   1. generate_grid, resolve_model_defaults        the grid, the levels,
%      the order of the points, the frozen defaults: MATLAB's code
%   2. saveobj, analysis_start_time and output_dir set on the struct,
%      loadobj                                      the one way to set the
%      start time; the folder's name is formed from it as run() forms it
%   3. save_object                                  the object before any
%      result, as run() writes it before its batches
%   4. temp_batches/batch_<k>.mat                   the crate's jobs as the
%      result structs run_single_job returns, batch_size points per file
%   5. ParamSpaceAnalysis2.from_dir                 finds temp_batches and
%      runs consolidate: results placed by config_idx, the per-condition
%      files, param_space_summary.mat, has_run
%   6. save_object                                  the object with its
%      results, as run() writes it last
%
% THE CHECK BEFORE ANYTHING IS WRITTEN: the grid MATLAB generated equals the
% crate's. The axes and their order, the levels (to rounding, 1e-12: two
% linspace), the number of grid points, WHICH POINTS RAN AND IN WHAT ORDER
% (shuffled_indices against the crate's schedule, equal), the network seed
% of each (equal), the conditions, the value of every parameter at every
% point, and the model settings the crate states (network size, in-degree,
% rate, run length, Lyapunov window and estimator). A difference is an
% error that names it: the two sides did not run the same sweep (another
% plan, another mode, a port that drifted), and placing the crate's rows on
% MATLAB's grid would be wrong.
%
% WHAT A RESULT HOLDS: run_single_job's fields in its order and classes
% (success logical, config the grid point's struct, config_idx counting
% from 1, condition_name, network_seed, run_duration, the fields of
% SRNNCellTypePairs.lya_summary_fields, local_rate_lead and t_lya_lead as
% columns, mean_rate, mean_synaptic_output). Every number is the crate's;
% config is the object's own all_configs entry, which for a vector
% parameter (the tau sweep) is the level's INDEX, as MATLAB stores it. A
% job that failed in the crate is run_single_job's failed struct; its
% error_message says where the crate's message went (the crate's job log
% holds numbers only).
%
% The batch files are written -v7: consolidate reads them and removes them,
% and what it writes itself is in its own formats.
%
% See also: rust_sweeps_setup, rust_import_sweeps,
%           rust_import_uncoupled_reference, ParamSpaceAnalysis2

arguments
    psa (1,1) ParamSpaceAnalysis2
    G (1,1) struct
    started (1,1) datetime
    run_dir (1,:) char
end
TOL = 1e-12;
psa.generate_grid();
psa.resolve_model_defaults();

%% The same sweep on both sides
names = psa.grid_params;
must(isequal(names, strsplit(G.params, ',')), 'the axes are %s here and %s in the crate''s file', strjoin(names, ','), G.params);
conditions = cellfun(@(c) c.name, psa.conditions, 'UniformOutput', false);
must(isequal(conditions, strsplit(G.conditions, ',')), 'the conditions are %s here and %s in the crate''s file', ...
    strjoin(conditions, ','), G.conditions);
must(psa.num_combinations == G.num_combinations, 'the grid has %d points here and %d in the crate''s file', ...
    psa.num_combinations, G.num_combinations);
schedule = reshape(psa.shuffled_indices, [], 1);
must(isequal(schedule, G.config), 'the points that run, or their order, differ (%d here, %d in the crate''s file)', ...
    numel(schedule), numel(G.config));
must(isequal(schedule * 100 + psa.network_seed_offset, G.seed), 'the network seeds differ');
for p = 1:numel(names)
    name = names{p};
    levels = reshape(psa.param_vectors{p}, [], 1);
    if isfield(psa.vector_param_lookup, name)
        % A vector parameter: MATLAB's levels are indices, the crate's the
        % varied element; the vectors themselves are compared.
        vectors = cell2mat(cellfun(@(v) reshape(v, 1, []), reshape(psa.vector_param_lookup.(name), [], 1), 'UniformOutput', false));
        must(isequal(size(vectors), size(G.vectors.(name))) && near(vectors, G.vectors.(name), TOL), ...
            'the vectors of %s differ', name);
        levels = vectors(:, end);
    end
    must(numel(levels) == numel(G.levels.(name)) && near(levels, G.levels.(name), TOL), 'the levels of %s differ', name);
    at_points = cellfun(@(c) c.(name), psa.all_configs(schedule));
    if isfield(psa.vector_param_lookup, name); at_points = levels(at_points); end
    must(near(at_points(:), G.point.(name), TOL), 'the values of %s at the points that ran differ', name);
end
md = psa.model_defaults;
for f = {'n', 'indegree', 'F_ref_n', 'F_ref_indegree', 'fs', 'T_range', 'lya_K', 'lya_K_auto', 'lya_K_max', 'lya_dt', 'lya_warmup'}
    if isfield(md, f{1}) && isfield(G, f{1})
        must(isequal(double(md.(f{1})(:)), double(G.(f{1})(:))), 'the model setting %s is %s here and %s in the crate''s file', ...
            f{1}, mat2str(double(md.(f{1}))), mat2str(G.(f{1})(:)'));
    end
end
for f = {'ode_solver', 'lya_method'}
    if isfield(md, f{1}) && isfield(G, f{1})
        must(strcmp(md.(f{1}), G.(f{1})), 'the model setting %s is %s here and %s in the crate''s file', f{1}, md.(f{1}), G.(f{1}));
    end
end
% The per-neuron spread of the dendritic time constant: a model default of every job on both sides, or of neither.
spread_here = isfield(md, 'tau_d_spread') && any(md.tau_d_spread > 0);
must(spread_here == isfield(G, 'tau_d_spread'), ['a per-neuron spread of the dendritic time constant (tau_d_spread) is ' ...
    'set on one side and not on the other']);
if spread_here
    must(isequal(double(md.tau_d_spread(:)), double(G.tau_d_spread(:))), 'the model setting tau_d_spread differs');
end
window_here = isfield(md, 'lya_T_interval') && ~isempty(md.lya_T_interval);
must(window_here == isfield(G, 'lya_T_interval'), ['the Lyapunov window is stated on one side and left to the class ' ...
    'default on the other']);
if window_here
    must(isequal(double(md.lya_T_interval(:)), G.lya_T_interval(:)), 'the Lyapunov window differs');
end

%% The object before its results, in its dated folder
% The folder's name as ParamSpaceAnalysis2.run forms it from its start time.
dt_str = lower(datestr(started, 'mmm_dd_yy_HH_MM')); %#ok<DATST>
if ~isempty(psa.note)
    folder_name = sprintf('%s_%s_nLevs_%d_%s', psa.folder_prefix, psa.note, psa.n_levels, dt_str);
else
    folder_name = sprintf('%s_nLevs_%d_%s', psa.folder_prefix, psa.n_levels, dt_str);
end
folder = fullfile(psa.output_dir, folder_name);
if isfolder(folder); rmdir(folder, 's'); end
mkdir(folder);
s = psa.saveobj();
s.analysis_start_time = started;
s.output_dir = folder;
psa = ParamSpaceAnalysis2.loadobj(s);
for c = 1:numel(conditions); mkdir(fullfile(folder, conditions{c})); end
psa.save_object();

%% The crate's jobs as batch files
fields = SRNNCellTypePairs.lya_summary_fields();
temp_dir = fullfile(folder, 'temp_batches');
mkdir(temp_dir);
n_run = numel(schedule);
for b = 1:ceil(n_run / psa.batch_size)
    rows = (b - 1) * psa.batch_size + 1:min(b * psa.batch_size, n_run);
    batch_indices = reshape(schedule(rows), 1, []); %#ok<NASGU>
    batch_results = struct();
    for c = 1:numel(conditions)
        list = cell(1, numel(rows));
        for j = 1:numel(rows)
            k = rows(j);
            list{j} = job_result(G, conditions{c}, k, psa.all_configs{schedule(k)}, schedule(k), fields);
        end
        batch_results.(conditions{c}) = list;
    end
    save(fullfile(temp_dir, sprintf('batch_%d.mat', b)), 'batch_results', 'batch_indices', '-v7');
end

%% MATLAB's own recovery: consolidate, the summary, the finished object
psa = ParamSpaceAnalysis2.from_dir(folder);
psa.save_object();
if isfolder(temp_dir)
    error('rust_import_psa:NotConsolidated', '%s is still there: consolidate did not find every batch.', temp_dir);
end

root = dir(run_dir); root = root(1).folder;
here = dir(folder); here = here(1).folder;
rel = strrep(here(numel(root) + 2:end), '\', '/');
files = {[rel '/psa_object.mat'], [rel '/param_space_summary.mat']};
for c = 1:numel(conditions)
    files{end + 1} = sprintf('%s/%s/param_space_results_%s.mat', rel, conditions{c}, conditions{c}); %#ok<AGROW>
end
end

%% ------------------------------------------------------------------------
function r = job_result(G, condition, k, config, config_idx, fields)
% One job as run_single_job returns it (ParamSpaceAnalysis2.m): the
% successful struct, or the failed one.
C = G.(condition);
r = struct();
r.success = logical(C.success(k));
if ~r.success
    r.error_message = 'the job failed in the Rust crate; its message is on the crate''s standard error';
end
r.config = config;
r.config_idx = config_idx;
r.condition_name = condition;
r.network_seed = G.seed(k);
r.run_duration = C.seconds(k);
for f = fields
    r.(f{1}) = C.(f{1})(k);
end
r.local_rate_lead = [];
r.t_lya_lead = [];
if r.success && isfield(C, 'local_rate_lead')
    w = C.lead_intervals(k);
    r.local_rate_lead = reshape(C.local_rate_lead(k, 1:w), [], 1);
    r.t_lya_lead = reshape(C.t_lya_lead(k, 1:w), [], 1);
end
r.mean_rate = C.mean_rate(k);
r.mean_synaptic_output = C.mean_synaptic_output(k);
end

function tf = near(a, b, tol)
a = double(a(:)); b = double(b(:));
tf = numel(a) == numel(b) && all(abs(a - b) <= tol * max(1, abs(b)));
end

function must(ok, varargin)
if ~ok
    error('rust_import_psa:NotTheSameSweep', ['The crate''s sweep is not the one MATLAB sets up for this run: ' ...
        varargin{1} '. Nothing was imported: the two sides ran different settings (another plan or run mode, or ' ...
        'the crate''s port of the sweep differs).'], varargin{2:end});
end
end
