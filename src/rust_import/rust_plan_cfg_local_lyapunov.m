function cfg = rust_plan_cfg_local_lyapunov(cfg, settings)
%RUST_PLAN_CFG_LOCAL_LYAPUNOV A plan's settings as the bundle's knobs of the local_lyapunov stage.
%
%   cfg = rust_plan_cfg_local_lyapunov(cfg, settings)
%
% Every setting is the field cfg.local_lyapunov_<name> of the same name,
% which run_all_paper_analyses passes to run_local_lyapunov (K, T,
% step_duration_s, accumulation_start_s, warmup_s, simulation_start_s,
% spectra_n_samples, spectra_start_s, n_override, input_directions,
% input_worst_case, input_direction_norm) and switch_boundary_stage_plan
% reads for the run it makes again. What jsondecode returns is put in the
% shape the knob has: input_directions a row cell of names (an empty list
% is {}: the random steps); input_worst_case a column of numbers, or []
% for null (the run folder's transient_gain file); spectra_start_s and
% input_direction_norm [] for null. conditions is a row cell of names (the
% stage's 'conditions'; absent = the bundle's run_conditions).
%
% See also: rust_plan_cfg, rust_plan_cfg_switch_boundary, run_local_lyapunov

arguments
    cfg (1,1) struct
    settings (1,1) struct
end
KNOWN = {'K', 'T', 'step_duration_s', 'accumulation_start_s', 'warmup_s', 'simulation_start_s', 'spectra_n_samples', ...
    'spectra_start_s', 'n_override', 'input_directions', 'input_worst_case', 'input_direction_norm', 'conditions', 'tau_d_spread'};
names = fieldnames(settings);
unknown = setdiff(names, KNOWN);
if ~isempty(unknown)
    error('rust_plan_cfg_local_lyapunov:Unknown', 'Unknown setting(s) %s of local_lyapunov (it has %s).', ...
        strjoin(unknown', ', '), strjoin(KNOWN, ', '));
end
for k = 1:numel(names)
    v = settings.(names{k});
    switch names{k}
        case 'tau_d_spread'
            % The bundle's own setting (bundle_tau_d_spread), not a knob of the stage.
            cfg.tau_d_spread = reshape(double(v), 1, []);
            continue
        case {'input_directions', 'conditions'}
            if isempty(v); v = {}; else; v = reshape(cellstr(v), 1, []); end
        case 'input_worst_case'
            if isempty(v); v = []; else; v = reshape(double(v), [], 1); end
        case {'spectra_start_s', 'input_direction_norm'}
            if isempty(v); v = []; end
    end
    cfg.(['local_lyapunov_' names{k}]) = v;
end
end
