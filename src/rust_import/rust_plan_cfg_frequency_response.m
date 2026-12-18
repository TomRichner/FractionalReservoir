function cfg = rust_plan_cfg_frequency_response(cfg, settings)
%RUST_PLAN_CFG_FREQUENCY_RESPONSE A plan's settings as the options of frequency_response_stage_plan.
%
%   cfg = rust_plan_cfg_frequency_response(cfg, settings)
%
% Every setting is the field cfg.frequency_response.<name> of the same name
% (frequency_response_stage_plan lists them, and refuses an unknown one).
% networks is a row cell of char. A grid (f, f_single, exact_f, sigma, w,
% exact_states) is a list of numbers, or an object naming the routine that
% makes it, which each side then calls for itself, so that a plan need not
% spell out digits:
%   {"logspace": [a, b, n]}          logspace(a, b, n)
%   {"linspace": [a, b, n]}          linspace(a, b, n)
%   {"colon": [first, step, last]}   first:step:last
% Grids are rows. exact_states and shown_state count from 1, as the stage's
% own do.
%
% See also: rust_plan_cfg, frequency_response_stage_plan

arguments
    cfg (1,1) struct
    settings (1,1) struct
end
GRIDS = {'f', 'f_single', 'exact_f', 'sigma', 'w', 'exact_states'};
if ~isfield(cfg, 'frequency_response') || ~isstruct(cfg.frequency_response); cfg.frequency_response = struct(); end
names = fieldnames(settings);
for k = 1:numel(names)
    v = settings.(names{k});
    if strcmp(names{k}, 'networks')
        v = reshape(cellstr(v), 1, []);
    elseif ismember(names{k}, GRIDS)
        v = grid_of(v, names{k});
    elseif strcmp(names{k}, 'plane_all_states')
        v = logical(v);
    end
    cfg.frequency_response.(names{k}) = v;
end
end

function g = grid_of(v, name)
if isnumeric(v)
    g = reshape(double(v), 1, []);
    return
end
kinds = {'logspace', 'linspace', 'colon'};
if ~isstruct(v) || ~isscalar(v) || numel(fieldnames(v)) ~= 1 || ~ismember(fieldnames(v), kinds)
    error('rust_plan_cfg_frequency_response:Grid', ['settings.%s must be a list of numbers or one of ' ...
        '{"logspace": [a, b, n]}, {"linspace": [a, b, n]}, {"colon": [first, step, last]}.'], name);
end
kind = fieldnames(v);
a = double(v.(kind{1}));
if numel(a) ~= 3
    error('rust_plan_cfg_frequency_response:Grid', 'settings.%s: %s takes three numbers.', name, kind{1});
end
switch kind{1}
    case 'logspace'; g = logspace(a(1), a(2), a(3));
    case 'linspace'; g = linspace(a(1), a(2), a(3));
    case 'colon';    g = a(1):a(2):a(3);
end
end
