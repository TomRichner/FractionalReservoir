function cfg = rust_plan_cfg_mc_example(cfg, settings)
%RUST_PLAN_CFG_MC_EXAMPLE A plan's settings for the stage mc_example, kept for its reference.
%
%   cfg = rust_plan_cfg_mc_example(cfg, settings)
%
% MATLAB's stage, run_memory_capacity_example, takes no network size and no
% task length, so it has no knobs for a plan to set. The settings are kept
% as cfg.rust_plan.mc_example (model_args a name-value row cell, protocol a
% struct), for rust_import_ref_mc_example, the stage's lines at those
% sizes, which make_rust_import_reference runs. Nothing else of cfg is
% touched.
%
% See also: rust_plan_cfg, rust_import_ref_mc_example, rust_plan_cfg_memory_capacity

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
cfg.rust_plan.mc_example = rust_plan_memory_knobs(settings);
end
