function cfg = rust_plan_cfg_paper_illustrations(cfg, settings)
%RUST_PLAN_CFG_PAPER_ILLUSTRATIONS A plan's settings as the knobs of run_paper_illustrations.
%
%   cfg = rust_plan_cfg_paper_illustrations(cfg, settings)
%
% The stage reads its settings from the bundle's config, not from a plan
% function: cfg.illustration_<name> and cfg.fs. A setting of the plan is
% written there under that name:
%
%   display_window, step_window, neurons_per_type, step_amp, sigma_u,
%   lya_start_s, lya_warmup_s   ->  cfg.illustration_<name>
%   fs                          ->  cfg.fs (the stage's rate; the bundle's
%                                   other stages are not run on this cfg)
%
% Two settings are not knobs of MATLAB's stage, whose network is the
% preset's and whose run starts at -15 s:
%
%   n_override   the network's size (0: the preset's)
%   T_start      the start of the run
%
% They are kept as cfg.illustration_n_override and cfg.illustration_T_start,
% which only the copy of the stage that make_rust_import_reference runs
% reads (its run_paper_illustrations says which lines it edits). MATLAB's
% own stage ignores them, so a figure drawn on this cfg is unaffected.
%
% An unknown name is an error, as in the crate.
%
% See also: rust_plan_cfg, run_paper_illustrations, make_rust_import_reference

arguments
    cfg (1,1) struct
    settings (1,1) struct
end
KNOBS = {'display_window', 'step_window', 'neurons_per_type', 'step_amp', 'sigma_u', 'lya_start_s', ...
    'lya_warmup_s', 'fs', 'n_override', 'T_start', 'tau_d_spread'};
names = fieldnames(settings);
unknown = setdiff(names, KNOBS);
if ~isempty(unknown)
    error('rust_plan_cfg_paper_illustrations:Unknown', 'Unknown setting(s) %s of paper_illustrations (it has %s).', ...
        strjoin(unknown, ', '), strjoin(KNOBS, ', '));
end
for k = 1:numel(names)
    v = settings.(names{k});
    if isnumeric(v); v = reshape(double(v), 1, []); end
    switch names{k}
        case 'fs'
            cfg.fs = v;
        case 'tau_d_spread'
            cfg.tau_d_spread = v;                 % the bundle's own setting (bundle_tau_d_spread)
        otherwise
            cfg.(['illustration_' names{k}]) = v;
    end
end
end
