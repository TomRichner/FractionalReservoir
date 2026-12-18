function cfg = rust_plan_cfg_burst_mode(cfg, settings)
%RUST_PLAN_CFG_BURST_MODE A plan's settings as the knobs of burst_mode_stage_plan.
%
%   cfg = rust_plan_cfg_burst_mode(cfg, settings)
%
% The stage runs in the stimulation bundle on cfg.burst_mode_stage
% (ied_stim_config: run_mode, bursting_preset, fs, ode_solver, verbose);
% every setting of the plan is the knob burst_mode_<name> of that struct
% (burst_mode_stage_plan lists them, and refuses an unknown one): seeds (an
% m x 2 matrix of pairs), n_seeds, dc_level, hold_dur, noise_intensity,
% transient_s, dt_sample, dt_full, x_thr, burst (a struct thresh, min_dur,
% merge), tol_pre, tol_post, frozen_pre_s, keep_ev, fs.
%
% cfg is ied_stim_config(mode, ...). A config without burst_mode_stage
% (the main bundle's, which make_rust_import_reference and rust_plan_cfg
% start from) is given the stimulation bundle's of the same run mode first.
%
% See also: rust_plan_cfg, ied_stim_config, burst_mode_stage_plan
arguments
    cfg (1,1) struct
    settings (1,1) struct
end
if ~isfield(cfg, 'burst_mode_stage')
    stim = ied_stim_config(cfg.run_mode);
    cfg.burst_mode_stage = stim.burst_mode_stage;
end
names = fieldnames(settings);
for k = 1:numel(names)
    v = settings.(names{k});
    if isnumeric(v) || islogical(v); v = double(v); end
    if strcmp(names{k}, 'seeds') && isnumeric(v) && isvector(v) && numel(v) == 2; v = reshape(v, 1, 2); end
    cfg.burst_mode_stage.(['burst_mode_' names{k}]) = v;
end
end
