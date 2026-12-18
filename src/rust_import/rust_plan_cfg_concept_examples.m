function cfg = rust_plan_cfg_concept_examples(cfg, settings)
%RUST_PLAN_CFG_CONCEPT_EXAMPLES A plan's settings as the knobs of concept_examples_stage_plan.
%
%   cfg = rust_plan_cfg_concept_examples(cfg, settings)
%
% Every setting is the knob cfg.concept_examples_<name> of the same name
% (concept_examples_stage_plan lists them, and refuses an unknown one). The
% two lists, examples and gallery, are arrays of objects
% {key, name, level_of_chaos, seed} in the JSON and m x 4 cells here, a
% seed of null being [] (the stage's seed). An empty gallery is a 0 x 4
% cell.
%
% See also: rust_plan_cfg, concept_examples_stage_plan

arguments
    cfg (1,1) struct
    settings (1,1) struct
end
names = fieldnames(settings);
for k = 1:numel(names)
    v = settings.(names{k});
    switch names{k}
        case {'examples', 'gallery'}
            v = network_rows(v, names{k});
        case 'seed'
            v = reshape(double(v), 1, []);
    end
    cfg.(['concept_examples_' names{k}]) = v;
end
end

function rows = network_rows(list, which)
% jsondecode gives a struct array when every object has the same fields
% with values of one shape, and a cell of structs otherwise.
if isempty(list); rows = cell(0, 4); return; end
if isstruct(list); list = num2cell(list(:)); end
rows = cell(numel(list), 4);
for k = 1:numel(list)
    e = list{k};
    need = {'key', 'name', 'level_of_chaos'};
    if ~isstruct(e) || ~all(isfield(e, need))
        error('rust_plan_cfg_concept_examples:Row', 'settings.%s, entry %d needs the fields key, name, level_of_chaos (and seed).', which, k);
    end
    seed = [];
    if isfield(e, 'seed') && ~isempty(e.seed); seed = reshape(double(e.seed), 1, []); end
    rows(k, :) = {char(e.key), char(e.name), double(e.level_of_chaos), seed};
end
end
