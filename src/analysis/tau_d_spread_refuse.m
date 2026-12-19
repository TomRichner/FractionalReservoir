function tau_d_spread_refuse(stage, who)
% TAU_D_SPREAD_REFUSE Refuse a stage on a network with a per-neuron dendritic time constant, naming the definition it waits for.
%
%   TAU_D_SPREAD_REFUSE(stage)
%   TAU_D_SPREAD_REFUSE(stage, who)
%
% Raises tau_d_spread:NeedsDefinition for a stage that
% tau_d_spread_stage_table does not list as opened, or
% tau_d_spread:OutsideScope for one whose only item is 1, the scope Tom
% decided on 2026-12-18 (the linear illustrations, the stimulation
% networks, numerics, and the stages no paper figure reads keep one time
% constant). The message says what
% the stage computes with one time constant, that what holds for several
% is Tom's to decide, and which items of
% docs/TAU_D_SPREAD_DEFINITIONS.md (FractionalReservoirRust) hold it. who
% (default: the stage) names the function that refuses.
%
% Called by require_one_tau_d (a model that arrived with a vector tau_d),
% by the plan functions of the stages that read the bundle's config
% (bundle_tau_d_spread with a stage name) and by run_all_paper_analyses
% before any compute. Never substitute a mean or the nominal value in its
% place: that is the silent error the refusal exists to prevent.
%
% See also: tau_d_spread_stage_table, require_one_tau_d, bundle_tau_d_spread
arguments
    stage (1,:) char
    who   (1,:) char = ''
end
if isempty(who); who = stage; end
T = tau_d_spread_stage_table();
k = find(strcmp({T.name}, stage), 1);
if isempty(k)
    error('tau_d_spread:UnknownStage', ...
        '''%s'' is not a stage of tau_d_spread_stage_table: add it there, as opened or with the items it waits for.', stage);
end
if T(k).opened
    error('tau_d_spread:Opened', ...
        '''%s'' runs on a network with a per-neuron tau_d (tau_d_spread_stage_table); it is not to be refused.', stage);
end
if isequal(T(k).items, 1)
    % Item 1 is decided (Tom, 2026-12-18, "As proposed"): this network keeps
    % one time constant in the paper. A decision made, not one that waits.
    error('tau_d_spread:OutsideScope', ...
        ['%s: the stage ''%s'' is not run on a network with a dendritic time constant per neuron (tau_d_spread, ' ...
         'tau_d_values): it %s. The paper''s scope keeps one time constant there (item 1 of ' ...
         'docs/TAU_D_SPREAD_DEFINITIONS.md, FractionalReservoirRust: decided by Tom on 2026-12-18). No mean and ' ...
         'no nominal value is used in silence.'], who, stage, T(k).what);
end
items = strjoin(arrayfun(@(i) sprintf('%d', i), T(k).items, 'UniformOutput', false), ', ');
noun = 'item'; if numel(T(k).items) > 1; noun = 'items'; end
error('tau_d_spread:NeedsDefinition', ...
    ['%s: the stage ''%s'' is not run on a network with a dendritic time constant per neuron (tau_d_spread, ' ...
     'tau_d_values): it %s. What holds in its place with one time constant per neuron is Tom''s to decide ' ...
     '(%s %s of docs/TAU_D_SPREAD_DEFINITIONS.md, FractionalReservoirRust). Until he has, the stage refuses; ' ...
     'no mean and no nominal value is used in silence.'], ...
    who, stage, T(k).what, noun, items);
end
