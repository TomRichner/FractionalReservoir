function spread = bundle_tau_d_spread(cfg, stage)
% BUNDLE_TAU_D_SPREAD The per-neuron spread of the dendritic time constant a bundle asks for: cfg.tau_d_spread, or [] for none.
%
%   spread = BUNDLE_TAU_D_SPREAD(cfg)          the setting, validated
%   spread = BUNDLE_TAU_D_SPREAD(cfg, stage)   and refused for a stage that is not opened
%
%   cfg      a bundle config (paper_config shaped), or a struct of a
%            stage's own options
%   spread   [] when cfg.tau_d_spread is absent, empty or all zeros: every
%            stage then builds its network exactly as before the setting
%            existed (no argument is passed to the model). Otherwise
%            cfg.tau_d_spread as given: a nonnegative scalar (every cell
%            type) or one value per cell type, SRNNCellTypePairs'
%            tau_d_spread, the standard deviation of log tau_i.
%
% cfg.tau_d_spread is OFF in every bundle config. It is the one way a
% bundle asks for a dendritic time constant per neuron
% (tau_i = tau_d exp(spread z_i), drawn in build() from the network seed:
% rng_seeds(1) + 67867967, so the conditions of one network share the
% values). run_all_paper_analyses reads it here, hands it as
% 'tau_d_spread' to the stages that tau_d_spread_stage_table lists as
% opened, and refuses a bundle that selects any other stage before any
% compute. A stage that reads the bundle's config itself (the opt-in
% stages' plan functions) calls this with its name: an opened stage gets
% the value, any other the refusal (tau_d_spread_refuse) when the setting
% is on, and [] when it is off.
%
% A preset must not carry tau_d_spread: it would reach every stage of a
% bundle, the ones that are not opened included. Those refuse a model that
% arrives with a vector tau_d (require_one_tau_d).
%
% See also: stage_tau_d_args, tau_d_spread_stage_table, tau_d_spread_refuse
arguments
    cfg
    stage (1,:) char = ''
end
spread = [];
if isstruct(cfg) && isfield(cfg, 'tau_d_spread'); spread = cfg.tau_d_spread; end
args = stage_tau_d_args(spread, 'bundle_tau_d_spread');     % validates
if isempty(args); spread = []; return; end
if ~isempty(stage)
    T = tau_d_spread_stage_table();
    k = find(strcmp({T.name}, stage), 1);
    if isempty(k) || ~T(k).opened
        tau_d_spread_refuse(stage, [stage ' (cfg.tau_d_spread)']);
    end
end
end
