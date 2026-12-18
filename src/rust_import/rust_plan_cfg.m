function [cfg, plan] = rust_plan_cfg(plan, cfg)
%RUST_PLAN_CFG A plan's settings laid over a bundle's config, as MATLAB's stage reads them.
%
%   [cfg, plan] = rust_plan_cfg(plan_file, cfg)
%   [cfg, plan] = rust_plan_cfg(plan, cfg)       plan from rust_plan_read
%
% cfg is a bundle's config (mu7chain_AC_config(mode, ...)); the result is
% the same config with the plan's settings written the way the stage's own
% plan function reads them. How a knob of the JSON becomes a field of cfg
% is the stage's: the registry entry's plan_cfg (rust_import_stages), a
% function cfg = f(cfg, settings). Nothing else of cfg is touched, so a
% knob the plan does not name keeps the bundle's value: the same rule as
% the crate's (the plan over the mode's settings).
%
% See also: rust_plan_read, rust_import_stages, make_rust_import_reference

arguments
    plan
    cfg (1,1) struct
end
if ~isstruct(plan); plan = rust_plan_read(char(plan)); end
entry = rust_import_stages(plan.stage);
if isempty(entry.plan_cfg)
    error('rust_plan_cfg:NoPlan', ['The stage ''%s'' takes no plan yet: its entry of rust_import_stages has no ' ...
        'plan_cfg.'], plan.stage);
end
cfg = entry.plan_cfg(cfg, plan.settings);
end
