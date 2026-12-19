function cfg = rust_plan_cfg_sweeps(cfg, settings)
%RUST_PLAN_CFG_SWEEPS A plan's settings for the sweeps stage, kept on the config for rust_sweeps_setup.
%
%   cfg = rust_plan_cfg_sweeps(cfg, settings)
%
% MATLAB's sweeps (run_all_analyses and its three sweep functions) take no
% sizes: every size comes from the run-mode table (analysis_run_config) and
% the range of n is fixed in the functions. So a plan's settings have no
% knob of the bundle to go to. They are checked here and kept as
% cfg.rust_sweeps, which rust_sweeps_setup lays over the run context of each
% sweep (resolve_run_context), the struct those functions read their sizes
% from:
%
%   model         fields written over ctx.model_defaults of every sweep
%                 (n, indegree, F_ref_n, F_ref_indegree, lya_warmup, ...)
%   n_range       [min max] of the axis n of the 1-D sweep and of the joint
%                 grid, in place of the [100, 1000] of
%                 run_sensitivity_analysis and run_param_space_analysis
%   sensitivity   n_levels, n_reps (ctx.n_levels, ctx.n_reps), T_range,
%                 lya_T_interval (ctx.model_defaults)
%   tau           the same four
%   param_space   n_levels, n_grid_points (ctx.cfg.n_grid_points), T_range,
%                 lya_T_interval
% A lya_T_interval of null (empty here) leaves the window to the model
% class's default: the field is removed from the model defaults.
%
% An unknown name is an error, as in the crate.
%
% See also: rust_plan_cfg, rust_sweeps_setup, resolve_run_context

arguments
    cfg (1,1) struct
    settings (1,1) struct
end
TOP = {'model', 'n_range', 'sensitivity', 'tau', 'param_space', 'tau_d_spread'};
SIZES = struct('sensitivity', {{'n_levels', 'n_reps', 'T_range', 'lya_T_interval'}}, ...
    'tau', {{'n_levels', 'n_reps', 'T_range', 'lya_T_interval'}}, ...
    'param_space', {{'n_levels', 'n_grid_points', 'T_range', 'lya_T_interval'}});
unknown = setdiff(fieldnames(settings), TOP);
if ~isempty(unknown)
    error('rust_plan_cfg_sweeps:Unknown', 'sweeps: unknown setting(s) %s. Known: %s.', strjoin(unknown', ', '), ...
        strjoin(TOP, ', '));
end
names = fieldnames(SIZES);
for k = 1:numel(names)
    if ~isfield(settings, names{k}); continue; end
    part = settings.(names{k});
    if ~(isstruct(part) && isscalar(part))
        error('rust_plan_cfg_sweeps:Part', 'sweeps: the setting %s must be an object.', names{k});
    end
    unknown = setdiff(fieldnames(part), SIZES.(names{k}));
    if ~isempty(unknown)
        error('rust_plan_cfg_sweeps:Unknown', 'sweeps: unknown setting(s) %s of %s. Known: %s.', ...
            strjoin(unknown', ', '), names{k}, strjoin(SIZES.(names{k}), ', '));
    end
    for f = {'T_range', 'lya_T_interval'}
        if isfield(part, f{1}); settings.(names{k}).(f{1}) = reshape(double(part.(f{1})), 1, []); end
    end
end
if isfield(settings, 'model') && ~(isstruct(settings.model) && isscalar(settings.model))
    error('rust_plan_cfg_sweeps:Part', 'sweeps: the setting model must be an object of model settings.');
end
if isfield(settings, 'n_range'); settings.n_range = reshape(double(settings.n_range), 1, []); end
if isfield(settings, 'tau_d_spread')
    % The bundle's own setting (bundle_tau_d_spread): rust_sweeps_setup hands it to every sweep's context.
    cfg.tau_d_spread = reshape(double(settings.tau_d_spread), 1, []);
    settings = rmfield(settings, 'tau_d_spread');
end
cfg.rust_sweeps = settings;
end
