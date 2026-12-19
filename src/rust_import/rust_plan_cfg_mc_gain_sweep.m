function cfg = rust_plan_cfg_mc_gain_sweep(cfg, settings)
%RUST_PLAN_CFG_MC_GAIN_SWEEP A plan's settings as the knobs of mc_gain_sweep_stage_plan.
%
%   cfg = rust_plan_cfg_mc_gain_sweep(cfg, settings)
%
% Every setting is the field of cfg.mc_gain_sweep of the same name
% (mc_gain_sweep_stage_plan lists them, and refuses an unknown one), with
% one exception: GRIDS. The bundle defines its grids (their axes, ranges,
% spacings, fixed arguments and readouts); a plan's grids is a list of
% objects {tag, <field>, ...} each of which REPLACES THE NAMED FIELDS of
% the bundle's grid of that tag and leaves the others (a plan of tiny sizes
% gives first_levels and second_levels; a field the bundle's grids do not
% have is added, empty in the others, which mc_gain_sweep_stage_plan reads
% as absent, and it refuses a name it does not know). A tag the bundle has
% no grid of is an error. The fields given are written as the JSON has them: levels as
% rows, model_args as a name-value row cell.
%
% tau_d_spread is the bundle's cfg.tau_d_spread, not a field of
% cfg.mc_gain_sweep.
%
% model_args (the stage's, a JSON array of names and values) becomes a
% name-value row cell; protocol, an object, stays a struct; seeds and
% levels are rows; run_grids a row cell of tags.
%
% See also: rust_plan_cfg, mc_gain_sweep_stage_plan, rust_import_stages

arguments
    cfg (1,1) struct
    settings (1,1) struct
end
if ~isfield(cfg, 'mc_gain_sweep') || isempty(cfg.mc_gain_sweep); cfg.mc_gain_sweep = struct(); end
names = fieldnames(settings);
for k = 1:numel(names)
    v = settings.(names{k});
    switch names{k}
        case 'grids'
            cfg.mc_gain_sweep.grids = laid_grids(cfg.mc_gain_sweep, v);
            continue
        case 'tau_d_spread'
            % The bundle's own setting (bundle_tau_d_spread), which
            % mc_gain_sweep_stage_plan adds to every run's model_args.
            cfg.tau_d_spread = reshape(double(v), 1, []);
            continue
        case 'model_args'
            v = name_values(v);
        case {'seeds'}
            v = reshape(double(v), 1, []);
        case 'run_grids'
            v = reshape(cellstr(v), 1, []);
    end
    cfg.mc_gain_sweep.(names{k}) = v;
end
end

function grids = laid_grids(opts, list)
if ~isfield(opts, 'grids') || isempty(opts.grids)
    error('rust_plan_cfg_mc_gain_sweep:NoGrids', 'The bundle defines no grids for the plan''s grids to be laid over.');
end
grids = opts.grids;
if isstruct(list); list = num2cell(list(:)); end
for k = 1:numel(list)
    e = list{k};
    if ~isstruct(e) || ~isfield(e, 'tag')
        error('rust_plan_cfg_mc_gain_sweep:Grid', 'settings.grids, entry %d needs a tag.', k);
    end
    at = find(strcmp({grids.tag}, e.tag));
    if ~isscalar(at)
        error('rust_plan_cfg_mc_gain_sweep:Tag', 'The bundle has no grid ''%s'' (it has %s).', e.tag, ...
            strjoin({grids.tag}, ', '));
    end
    fields = setdiff(fieldnames(e), {'tag'}, 'stable');
    for j = 1:numel(fields)
        v = e.(fields{j});
        if strcmp(fields{j}, 'model_args'); v = name_values(v);
        elseif isnumeric(v); v = reshape(double(v), 1, []);
        end
        grids(at).(fields{j}) = v;
    end
end
end

function nv = name_values(v)
% A JSON array of names and values: jsondecode gives a cell (mixed types)
% or, for numbers only, a column.
if isnumeric(v) || islogical(v); v = num2cell(v); end
nv = reshape(v, 1, []);
for k = 2:2:numel(nv)
    if isnumeric(nv{k}); nv{k} = double(nv{k}); end
end
end
