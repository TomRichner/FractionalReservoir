function cfg = rust_plan_cfg_outlier_structures(cfg, settings)
%RUST_PLAN_CFG_OUTLIER_STRUCTURES A plan's settings as the knobs of outlier_structures_stage_plan.
%
%   cfg = rust_plan_cfg_outlier_structures(cfg, settings)
%
% Every setting is the knob cfg.outlier_structures_<name> of the same name
% (outlier_structures_stage_plan lists them, and refuses an unknown one).
% The networks are an array of objects {name, weight_seed, expect} in the
% JSON and the plan's m x 3 cell here:
%   weight_seed   null: [] (a seed of the stage is a new network);
%                 [a, b]: the 1 x 2 weight seed
%   expect        null: [] (where the name says the eigenvalue is);
%                 "none": NaN (no outlier intended); a number or [re, im]:
%                 that value, in bulk radii
% conditions is a row cell of char and seeds an m x 2 matrix.
%
% A plan's tau_d_spread is the bundle's cfg.tau_d_spread (a dendritic time
% constant per neuron), not a knob of the stage.
%
% See also: rust_plan_cfg, outlier_structures_stage_plan

arguments
    cfg (1,1) struct
    settings (1,1) struct
end
names = fieldnames(settings);
for k = 1:numel(names)
    v = settings.(names{k});
    switch names{k}
        case 'tau_d_spread'
            % The bundle's own setting (bundle_tau_d_spread), not a knob of the stage.
            cfg.tau_d_spread = reshape(double(v), 1, []);
            continue
        case 'networks'
            v = network_rows(v);
        case 'conditions'
            v = reshape(cellstr(v), 1, []);
        case 'seeds'
            v = reshape(double(v), [], 2);
    end
    cfg.(['outlier_structures_' names{k}]) = v;
end
end

function rows = network_rows(list)
% jsondecode gives a struct array when every object has the same fields
% with values of one shape, and a cell of structs otherwise.
if isstruct(list); list = num2cell(list(:)); end
if ~iscell(list) || isempty(list)
    error('rust_plan_cfg_outlier_structures:Networks', 'settings.networks must be a list of objects {name, weight_seed, expect}.');
end
rows = cell(numel(list), 3);
for k = 1:numel(list)
    e = list{k};
    if ~isstruct(e) || ~isfield(e, 'name')
        error('rust_plan_cfg_outlier_structures:Row', 'settings.networks, entry %d needs the field name (and weight_seed, expect).', k);
    end
    unknown = setdiff(fieldnames(e), {'name', 'weight_seed', 'expect'});
    if ~isempty(unknown)
        error('rust_plan_cfg_outlier_structures:Row', 'settings.networks, entry %d has the unknown field(s) %s.', k, strjoin(unknown', ', '));
    end
    weight_seed = [];
    if isfield(e, 'weight_seed') && ~isempty(e.weight_seed); weight_seed = reshape(double(e.weight_seed), 1, []); end
    expect = [];
    if isfield(e, 'expect') && ~isempty(e.expect)
        x = e.expect;
        if ischar(x) || isstring(x)
            if ~strcmp(x, 'none')
                error('rust_plan_cfg_outlier_structures:Expect', 'settings.networks, entry %d: expect is null, "none", a number or [re, im].', k);
            end
            expect = NaN;
        elseif isnumeric(x) && isscalar(x)
            expect = double(x);
        elseif isnumeric(x) && numel(x) == 2
            expect = complex(double(x(1)), double(x(2)));
        else
            error('rust_plan_cfg_outlier_structures:Expect', 'settings.networks, entry %d: expect is null, "none", a number or [re, im].', k);
        end
    end
    rows(k, :) = {char(e.name), weight_seed, expect};
end
end
