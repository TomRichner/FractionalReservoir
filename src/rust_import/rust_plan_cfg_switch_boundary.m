function cfg = rust_plan_cfg_switch_boundary(cfg, settings)
%RUST_PLAN_CFG_SWITCH_BOUNDARY A plan's settings as the knobs of switch_boundary_stage_plan.
%
%   cfg = rust_plan_cfg_switch_boundary(cfg, settings)
%
% switch_boundary_stage_plan reads two kinds of knob, and a plan names
% both: the stage's own, cfg.switch_boundary.<name> (sigma, w, match_rtol,
% use_parallel), and the run it makes again, which it reads from the
% bundle's cfg.local_lyapunov_<name> (every other setting; laid as
% rust_plan_cfg_local_lyapunov lays them). A grid (sigma, w) is a list of
% numbers or an object naming the routine that makes it, which each side
% calls for itself:
%   {"linspace": [a, b, n]}          linspace(a, b, n)
%   {"colon": [first, step, last]}   first:step:last
%   {"logspace": [a, b, n]}          logspace(a, b, n)
% Grids are rows.
%
% See also: rust_plan_cfg, rust_plan_cfg_local_lyapunov, switch_boundary_stage_plan

arguments
    cfg (1,1) struct
    settings (1,1) struct
end
OWN = {'sigma', 'w', 'match_rtol', 'use_parallel'};
if ~isfield(cfg, 'switch_boundary') || ~isstruct(cfg.switch_boundary); cfg.switch_boundary = struct(); end
names = fieldnames(settings);
run = struct();
for k = 1:numel(names)
    v = settings.(names{k});
    if ismember(names{k}, OWN)
        switch names{k}
            case {'sigma', 'w'}; v = grid_of(v, names{k});
            case 'use_parallel'; v = logical(v);
        end
        cfg.switch_boundary.(names{k}) = v;
    else
        run.(names{k}) = v;
    end
end
cfg = rust_plan_cfg_local_lyapunov(cfg, run);
end

function g = grid_of(v, name)
if isnumeric(v)
    g = reshape(double(v), 1, []);
    return
end
kinds = {'logspace', 'linspace', 'colon'};
if ~isstruct(v) || ~isscalar(v) || numel(fieldnames(v)) ~= 1 || ~ismember(fieldnames(v), kinds)
    error('rust_plan_cfg_switch_boundary:Grid', ['settings.%s must be a list of numbers or one of ' ...
        '{"logspace": [a, b, n]}, {"linspace": [a, b, n]}, {"colon": [first, step, last]}.'], name);
end
kind = fieldnames(v);
a = double(v.(kind{1}));
if numel(a) ~= 3
    error('rust_plan_cfg_switch_boundary:Grid', 'settings.%s: %s takes three numbers.', name, kind{1});
end
switch kind{1}
    case 'logspace'; g = logspace(a(1), a(2), a(3));
    case 'linspace'; g = linspace(a(1), a(2), a(3));
    case 'colon';    g = a(1):a(2):a(3);
end
end
