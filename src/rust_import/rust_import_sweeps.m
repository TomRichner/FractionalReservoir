function files = rust_import_sweeps(run_dir, h5_files)
%RUST_IMPORT_SWEEPS The crate's sweeps stage as the folders MATLAB's run_all_analyses leaves.
%
%   files = rust_import_sweeps(run_dir, h5_files)
%
%   run_dir    the run folder
%   h5_files   the crate's files, absolute: sweeps/sensitivity.h5 (a group
%              per swept parameter), sweeps/tau.h5 (the group tau) and
%              sweeps/param_space.h5 (the group param_space)
%   files      what was written, relative to run_dir
%
% Writes one dated folder per sweep, under the names the figure code finds
% by pattern (one of each):
%   1D_sensitivity_sensitivity_<param>_nLevs_<L>_<date>/   seven
%   tau_sensitivity_tau_timescales_tau_a_EI_max_nLevs_<L>_<date>/
%   param_space_nLevs_<L>_<date>/
% each holding what ParamSpaceAnalysis2.run leaves: psa_object.mat (the
% object, results inline), <condition>/param_space_results_<condition>.mat
% and param_space_summary.mat; and in the tau folder tau_levels.mat. So
% fig_main4_grouped (Figure 3), fig_supp4_grouped, fig_supp5_grouped and
% fig_supp_leading_grouped read an imported run as they read MATLAB's own:
% through ParamSpaceAnalysis2.from_dir and the object's methods.
%
% NOTHING IS COMPUTED HERE, AND NOTHING IS SIMULATED. Each sweep's driver is
% set up by MATLAB's code as the stage sets it up (rust_sweeps_setup) and
% brought to the state run() leaves it in by the class's own recovery of an
% interrupted run, with the crate's jobs as the batch files
% (rust_import_psa, which first checks that MATLAB's grid, order of points
% and seeds are the crate's). The numbers of every result are the crate's.
%
% THE SETTINGS OF THE RUN are the bundle's at the crate's run mode
% (mu7chain_AC_config, the one bundle the crate implements) with the plan
% the crate's stage ran on laid over them: the file's root attribute
% fracres_plan_json (the plan file's text; absent for a run on the mode's
% settings), through rust_plan_cfg_sweeps. A run on the crate's smoke cut
% is neither and fails rust_import_psa's check.
%
% THE DATE in the folder names is the start of the crate's stage (the root
% attribute fracres_started of sensitivity.h5; for a file without one, the
% time the file was written), in this machine's time zone. The folders an
% earlier import left for the same sweep are removed first.
%
% tau_levels.mat (levels, tau_axis, model_class, conditions; what
% run_tau_sensitivity_analysis writes beside the tau sweep, read by no
% figure) holds the ladders of every level, which are the crate's
% tau/vectors/tau_a_EI: one ladder is written to both cell types, so swept,
% tau_a_E and tau_a_I are that row. tau_levels.md, the copied
% run_*_analysis.m files, figures/, git_provenance.txt and parameters.md are
% not written: no figure reads them.
%
% What the crate's files hold and MATLAB's do not (ei_weight_fraction per
% job, which the figures compute by rebuilding each network; the quartiles
% and the joint summary; near_preset.h5) is not imported.
%
% See also: import_rust_run, rust_import_psa, rust_sweeps_setup,
%           rust_import_uncoupled_reference, ParamSpaceAnalysis2

arguments
    run_dir (1,:) char
    h5_files (1,:) cell
end
ANALYSES = {'sensitivity', 'tau', 'param_space'};        % in the order of h5_files
INDEX = {'(^|/)config$'};
LOGICAL = {'/success$'};

files = {};
started = [];
for a = 1:numel(ANALYSES)
    R = h5_tree_read(h5_files{a}, '/', 'index', INDEX, 'logical', LOGICAL);
    if isempty(started); started = rust_import_started(R, h5_files{a}); end
    cfg = rust_import_bundle_cfg(R, 'sweeps');
    S = rust_sweeps_setup(cfg, run_dir, ANALYSES{a});
    for k = 1:numel(S)
        if ~isfield(R, S(k).name) || ~isstruct(R.(S(k).name))
            error('rust_import_sweeps:NoGroup', '%s holds no group %s.', h5_files{a}, S(k).name);
        end
        old = dir(fullfile(run_dir, S(k).pattern));
        for j = 1:numel(old)
            if old(j).isdir; rmdir(fullfile(old(j).folder, old(j).name), 's'); end
        end
        [written, psa] = rust_import_psa(S(k).psa, R.(S(k).name), started, run_dir);
        files = [files, written]; %#ok<AGROW>
        if strcmp(ANALYSES{a}, 'tau')
            files{end + 1} = tau_levels(psa, R.tau, run_dir, written{1}); %#ok<AGROW>
        end
    end
end
end

%% ------------------------------------------------------------------------
function file = tau_levels(psa, G, run_dir, object_file)
% tau_levels.mat as run_tau_sensitivity_analysis's write_tau_levels saves
% it: a row per level with the swept vector and the ladder of each type.
tau_axis = 'tau_a_EI';
V = G.vectors.(tau_axis);
n_lev = size(V, 1);
rows = arrayfun(@(k) V(k, :), 1:n_lev, 'UniformOutput', false);
levels = struct('level', num2cell(1:n_lev), 'swept', rows, 'tau_a_E', rows, 'tau_a_I', rows); %#ok<NASGU>
model_class = psa.model_class; %#ok<NASGU>
conditions = cellfun(@(c) c.name, psa.conditions, 'UniformOutput', false); %#ok<NASGU>
file = [fileparts(object_file) '/tau_levels.mat'];
save(fullfile(run_dir, file), 'levels', 'tau_axis', 'model_class', 'conditions');
end
