function tau_d = require_one_tau_d(tau_d, stage, who)
% REQUIRE_ONE_TAU_D The scalar dendritic time constant of a model's parameters, or the stage's refusal when there is one per neuron.
%
%   tau_d = REQUIRE_ONE_TAU_D(params.tau_d, stage)
%   tau_d = REQUIRE_ONE_TAU_D(params.tau_d, stage, who)
%
% params.tau_d of SRNNCellTypePairs.get_params is the scalar when the
% network has one dendritic time constant and the n x 1 vector when it has
% one per neuron (tau_d_spread, tau_d_values). A stage whose arithmetic
% assumes one calls this where it reads the value: a scalar is returned as
% it is, a vector raises the stage's refusal (tau_d_spread_refuse:
% tau_d_spread:NeedsDefinition, with the items of
% docs/TAU_D_SPREAD_DEFINITIONS.md the stage waits for). An empty value
% (model.tau_d_vector of a network without the feature) passes.
%
% Before this existed such a stage divided a row by a column (ospec_run,
% ospec_measures: an n x n_s matrix where a 1 x n_s row was meant), read
% model.tau_d and got the nominal value (run_concept_examples_stage), or
% failed on a size mismatch somewhere downstream.
%
% See also: tau_d_spread_refuse, tau_d_spread_stage_table
arguments
    tau_d
    stage (1,:) char
    who   (1,:) char = ''
end
if numel(tau_d) > 1
    tau_d_spread_refuse(stage, who);
end
end
