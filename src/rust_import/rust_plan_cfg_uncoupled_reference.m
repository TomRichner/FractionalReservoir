function cfg = rust_plan_cfg_uncoupled_reference(cfg, settings)
%RUST_PLAN_CFG_UNCOUPLED_REFERENCE A plan's settings as the knobs of uncoupled_reference_stage_plan.
%
%   cfg = rust_plan_cfg_uncoupled_reference(cfg, settings)
%
% The settings are the fields of cfg.uncoupled_reference, which
% uncoupled_reference_stage_plan documents and checks (gains, n_reps, model;
% an unknown one is its error). Vectors become rows, as MATLAB's stage and
% its model class hold them.
%
% See also: rust_plan_cfg, uncoupled_reference_stage_plan

arguments
    cfg (1,1) struct
    settings (1,1) struct
end
if isfield(settings, 'gains'); settings.gains = reshape(double(settings.gains), 1, []); end
if isfield(settings, 'model') && isstruct(settings.model)
    names = fieldnames(settings.model);
    for k = 1:numel(names)
        v = settings.model.(names{k});
        if isnumeric(v) && isvector(v); settings.model.(names{k}) = reshape(double(v), 1, []); end
    end
end
if isfield(settings, 'tau_d_spread')
    % The bundle's own setting (bundle_tau_d_spread), not one of the stage's overrides.
    cfg.tau_d_spread = reshape(double(settings.tau_d_spread), 1, []);
    settings = rmfield(settings, 'tau_d_spread');
end
cfg.uncoupled_reference = settings;
end
