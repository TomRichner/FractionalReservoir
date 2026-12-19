function files = rust_import_uncoupled_reference(run_dir, h5_files)
%RUST_IMPORT_UNCOUPLED_REFERENCE The crate's uncoupled_reference stage as the files MATLAB's stage writes.
%
%   files = rust_import_uncoupled_reference(run_dir, h5_files)
%
%   run_dir    the run folder
%   h5_files   the crate's file, absolute:
%              <run_dir>/uncoupled_reference/uncoupled_reference.h5
%   files      what was written, relative to run_dir
%
% Writes what run_uncoupled_reference_stage leaves in
% <run_dir>/uncoupled_reference:
%   uncoupled_reference_data.mat   ref (1 x conditions struct array: name,
%       gains, lambda_1, lead_frac_x, mean_rate as repetitions x gains,
%       lambda_1_median, lambda_1_min, lambda_1_max, n_ok per gain,
%       reference) and settings: what fig_leading_direction reads for the
%       table of the supplementary leading-direction figure
%   uncoupled_reference_nLevs_<G>_<date>/   the stage's sweep as a
%       ParamSpaceAnalysis2 folder (rust_import_psa; no figure reads it)
%
% NOTHING IS COMPUTED: the medians, extremes and counts of ref are the
% crate's (its group reference/<condition>), reshaped. The sweep's driver
% is MATLAB's (rust_sweeps_setup: uncoupled_reference_stage_plan on the
% bundle's config with the crate's plan laid over it), filled by the
% class's own recovery path after the check that both sides ran the same
% grid and seeds.
%
% settings.psa_dir is the folder written here. settings.minutes (how long
% MATLAB's stage took) has no counterpart and is left out; no figure reads
% it. settings.lya_T_interval is [] when the window was left to the model
% class's default (the crate then writes no such attribute).
%
% See also: import_rust_run, rust_import_psa, rust_sweeps_setup,
%           run_uncoupled_reference_stage, fig_leading_direction

arguments
    run_dir (1,:) char
    h5_files (1,:) cell
end
FOLDER = 'uncoupled_reference';
ROW = {'^gains$', '^reference/[^/]+/(lambda_1_median|lambda_1_min|lambda_1_max|n_ok)$', '^sweep/(T_range|lya_T_interval)$'};
R = h5_tree_read(h5_files{1}, '/', 'index', {'^sweep/config$'}, 'logical', {'^sweep/[^/]+/success$'}, 'row', ROW);
cfg = rust_import_bundle_cfg(R, 'uncoupled_reference');
S = rust_sweeps_setup(cfg, run_dir, 'uncoupled_reference');
plan = S.ctx.stage_plan;

conditions = strsplit(R.conditions, ',');
same = isequal(conditions, plan.conditions) && isequal(R.gains, plan.gains) && R.n_reps == plan.n_reps;
if ~same
    error('rust_import_uncoupled_reference:NotTheSamePlan', ['The crate''s stage ran the conditions %s, the gains %s ' ...
        'and %d repetition(s); MATLAB''s plan for this run has %s, %s and %d.'], R.conditions, mat2str(R.gains), R.n_reps, ...
        strjoin(plan.conditions, ','), mat2str(plan.gains), plan.n_reps);
end
old = dir(fullfile(run_dir, S.pattern));
for j = 1:numel(old)
    if old(j).isdir; rmdir(fullfile(old(j).folder, old(j).name), 's'); end
end
if ~isfolder(fullfile(run_dir, FOLDER)); mkdir(fullfile(run_dir, FOLDER)); end
[files, psa] = rust_import_psa(S.psa, R.sweep, rust_import_started(R, h5_files{1}), run_dir);

% ref, in MATLAB's field order (run_uncoupled_reference_stage).
rows = cell(1, numel(conditions));
for c = 1:numel(conditions)
    g = R.reference.(conditions{c});
    rows{c} = struct('name', conditions{c}, 'gains', R.gains, 'lambda_1', g.lambda_1, 'lead_frac_x', g.lead_frac_x, ...
        'mean_rate', g.mean_rate, 'lambda_1_median', g.lambda_1_median, 'lambda_1_min', g.lambda_1_min, ...
        'lambda_1_max', g.lambda_1_max, 'n_ok', g.n_ok, 'reference', g.reference);
end
ref = [rows{:}]; %#ok<NASGU>
window = [];
if isfield(R.sweep, 'lya_T_interval'); window = R.sweep.lya_T_interval; end
settings = struct('preset_name', R.preset_name, 'run_mode', R.run_mode, 'gains', R.gains, 'n_reps', R.n_reps, ...
    'conditions', {conditions}, 'n', R.sweep.n, 'T_range', R.sweep.T_range, 'lya_T_interval', window, ...
    'fs', R.sweep.fs, 'ode_solver', R.sweep.ode_solver, 'psa_dir', psa.output_dir);
% Only in a run with a dendritic time constant per neuron (the plan's tau_d_spread).
if isfield(R, 'tau_d_spread'); settings.tau_d_spread = reshape(R.tau_d_spread, 1, []); end
data_file = [FOLDER '/uncoupled_reference_data.mat'];
save(fullfile(run_dir, data_file), 'ref', 'settings');
files = [{data_file}, files];
end
