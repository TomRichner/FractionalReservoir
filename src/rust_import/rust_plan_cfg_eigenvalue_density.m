function cfg = rust_plan_cfg_eigenvalue_density(cfg, settings)
%RUST_PLAN_CFG_EIGENVALUE_DENSITY A plan of eigenvalue_density: the stage takes no setting.
%
%   cfg = rust_plan_cfg_eigenvalue_density(cfg, settings)
%
% eigenvalue_density_stage_plan refuses every field of
% cfg.eigenvalue_density: the stage's sizes are those of the outlier_spectra
% stage it reads. A plan file of this stage therefore has empty settings
% and says only that the stage is part of the plan; a setting in it is an
% error here, as it is in the crate.
%
% See also: rust_plan_cfg, eigenvalue_density_stage_plan

arguments
    cfg (1,1) struct
    settings (1,1) struct
end
names = fieldnames(settings);
if ~isempty(names)
    error('rust_plan_cfg_eigenvalue_density:NoSettings', ['The eigenvalue_density stage takes no setting (its sizes are ' ...
        'outlier_spectra''s); the plan names %s.'], strjoin(names', ', '));
end
end
