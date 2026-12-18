function cfg = rust_plan_cfg_numerics(cfg, settings)
%RUST_PLAN_CFG_NUMERICS A plan's settings for the numerics stage, kept on the config for the copy of the stage that runs them.
%
%   cfg = rust_plan_cfg_numerics(cfg, settings)
%
% run_numerics_verification takes the preset, the run mode, the conditions
% and the numbers of trials and of Jacobian states as arguments; the
% lengths of its runs and the size of its reduced network come from its
% run-mode table, and the full network is the preset's. A plan names them
% by MATLAB's names, and they are kept as cfg.numerics_<name>:
%
%   conditions, n_trials_reshoot, n_trials_lle, n_jac_time_points
%                 the stage's arguments
%   T_free, T_lle, T_noisy, n_small, T_small, max_restarts
%                 the variables of its run-mode table
%   n_override    the full network's size (0: the preset's)
%
% The bundle's own call (run_all_paper_analyses) passes none of these, so
% only make_rust_import_reference reads them: it runs a copy of the stage
% with the edits its run_numerics lists. A condition list of one name is a
% row cell all the same.
%
% An unknown name is an error, as in the crate.
%
% See also: rust_plan_cfg, run_numerics_verification, make_rust_import_reference

arguments
    cfg (1,1) struct
    settings (1,1) struct
end
KNOBS = {'conditions', 'n_trials_reshoot', 'n_trials_lle', 'n_jac_time_points', 'T_free', 'T_lle', 'T_noisy', ...
    'n_small', 'T_small', 'max_restarts', 'n_override'};
names = fieldnames(settings);
unknown = setdiff(names, KNOBS);
if ~isempty(unknown)
    error('rust_plan_cfg_numerics:Unknown', 'Unknown setting(s) %s of numerics (it has %s).', ...
        strjoin(unknown, ', '), strjoin(KNOBS, ', '));
end
for k = 1:numel(names)
    v = settings.(names{k});
    if strcmp(names{k}, 'conditions')
        v = reshape(cellstr(v), 1, []);
    else
        v = reshape(double(v), 1, []);
    end
    cfg.(['numerics_' names{k}]) = v;
end
end
