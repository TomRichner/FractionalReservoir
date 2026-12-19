function cfg = rust_plan_cfg_memory_capacity(cfg, settings)
%RUST_PLAN_CFG_MEMORY_CAPACITY A plan's settings for the stage memory_capacity, kept for its reference.
%
%   cfg = rust_plan_cfg_memory_capacity(cfg, settings)
%
% MATLAB's stage, run_memory_capacity, takes no network size and no task
% length, so it has no knobs for a plan to set. The settings are kept as
% cfg.rust_plan.memory_capacity, a struct with JSON's values (model_args a
% name-value row cell, protocol a struct, the counts numbers), for
% rust_import_ref_memory_capacity, the stage's lines at those sizes, which
% make_rust_import_reference runs. Nothing else of cfg is touched.
%
% See also: rust_plan_cfg, rust_import_ref_memory_capacity, rust_plan_cfg_mc_example

arguments
    cfg (1,1) struct
    settings (1,1) struct
end
if isfield(settings, 'tau_d_spread')
    % The bundle's own setting (bundle_tau_d_spread), not a knob of the
    % stage: it goes to cfg.tau_d_spread, as for the other opened stages.
    cfg.tau_d_spread = reshape(double(settings.tau_d_spread), 1, []);
    settings = rmfield(settings, 'tau_d_spread');
end
cfg.rust_plan.memory_capacity = rust_plan_memory_knobs(settings);
end
