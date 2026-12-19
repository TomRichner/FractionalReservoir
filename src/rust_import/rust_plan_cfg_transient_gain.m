function cfg = rust_plan_cfg_transient_gain(cfg, settings)
%RUST_PLAN_CFG_TRANSIENT_GAIN A plan's settings as the knobs of run_transient_gain.
%
%   cfg = rust_plan_cfg_transient_gain(cfg, settings)
%
% Every setting is the field cfg.transient_gain_<name> of the same name:
% the bundle sets two of them (duration_s, horizon_s, which
% run_all_paper_analyses passes to run_transient_gain); the others
% (n_override, n_seeds, n_regular, n_excursion, report_dt) are size
% arguments of run_transient_gain that the reference maker passes the same
% way (make_rust_import_reference, run_transient_gain). conditions is a
% row cell of names (the stage's 'conditions'; absent = the bundle's
% run_conditions).
%
% See also: rust_plan_cfg, run_transient_gain, make_rust_import_reference

arguments
    cfg (1,1) struct
    settings (1,1) struct
end
KNOWN = {'duration_s', 'horizon_s', 'n_override', 'n_seeds', 'n_regular', 'n_excursion', 'report_dt', 'conditions', 'tau_d_spread'};
names = fieldnames(settings);
unknown = setdiff(names, KNOWN);
if ~isempty(unknown)
    error('rust_plan_cfg_transient_gain:Unknown', 'Unknown setting(s) %s of transient_gain (it has %s).', ...
        strjoin(unknown', ', '), strjoin(KNOWN, ', '));
end
for k = 1:numel(names)
    v = settings.(names{k});
    if strcmp(names{k}, 'tau_d_spread')
        cfg.tau_d_spread = reshape(double(v), 1, []);   % the bundle's own setting (bundle_tau_d_spread)
        continue
    end
    if strcmp(names{k}, 'conditions'); v = reshape(cellstr(v), 1, []); end
    cfg.(['transient_gain_' names{k}]) = v;
end
end
