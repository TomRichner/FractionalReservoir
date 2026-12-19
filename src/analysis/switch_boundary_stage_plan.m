function plan = switch_boundary_stage_plan(cfg)
% SWITCH_BOUNDARY_STAGE_PLAN What a bundle's switch_boundary stage rebuilds and where it evaluates the predicted bulk radius, validated before any compute.
%
%   plan = SWITCH_BOUNDARY_STAGE_PLAN(cfg)
%
% The pre-flight half of the opt-in stage 'switch_boundary' (Plan 4,
% package F3). Config in, plan out: nothing is computed and no file is
% touched. run_switch_boundary_stage carries the plan out and
% switch_boundary_load reads the result back.
%
% WHAT IT IS FOR. Panel C of the merged transients figure
% (fig_main_transients) is the pooled eigenvalue density of the full
% Jacobian at the states the local_lyapunov stage sampled along its
% switching run (cfg.local_lyapunov_spectra_n_samples states). Over it the
% figure draws where the frequency-response theory puts the edge of the
% bulk AT THOSE STATES: the frozen-gain circle |1 + tau_d z| = R_frozen and
% the curve R(z) = |1 + tau_d z|, R(z) the bulk radius predicted from the
% neurons' gains at the complex frequency z (fresp_gain, fresp_radius).
% The frequency_response stage has such a boundary, but for other states
% (settled runs without stimulus, another seed), for Re >= -12 1/s and the
% upper half plane only, so it cannot be drawn over this heat map. The
% local_lyapunov stage does not save its states, so this stage makes its
% run again (the same model arguments through local_lyapunov_run_setup,
% no Lyapunov pass) and takes the states from it.
%
% WHAT IT READS FROM THE BUNDLE (the fields the local_lyapunov stage reads,
% so the two stages describe one run)
%   cfg.local_lyapunov_preset (else cfg.preset_name), cfg.run_mode,
%   cfg.local_lyapunov_T, _step_duration_s, _accumulation_start_s,
%   _warmup_s, _simulation_start_s, _n_override,
%   _spectra_n_samples (REQUIRED, >= 2: the states), _spectra_start_s,
%   _input_directions, _input_worst_case, _input_direction_norm (optional;
%   run_local_lyapunov's options of those names), cfg.fs, cfg.ode_solver,
%   the bundle's simulated conditions (bundle_run_conditions).
%   A field the bundle does not set takes run_local_lyapunov's default.
%
% ITS OWN SETTINGS, cfg.switch_boundary (optional struct)
%   sigma         real parts of the grid (1/s), increasing. Default: -30 to
%                 10, in steps of 0.5 left of -8 and 0.1 from there on (the
%                 heat map's window is about [-27, 4]; the edge near zero
%                 is what the figure is about).
%   w             imaginary parts (rad/s), increasing from 0: the upper
%                 half plane, the lower being its mirror image (the gains
%                 at conj(z) are the conjugates, the radius depends on
%                 their moduli). Default: 0 to 18, steps of 0.05 below 1,
%                 0.1 to 4, 0.25 above.
%   use_parallel  true (default): the states of a condition in a parfor on
%                 the session's pool (pool_ensure; serial when it holds
%                 none). The trajectory itself is always integrated in the
%                 client, as the local_lyapunov stage does: a pool worker's
%                 arithmetic differs at round-off, and the unadapted
%                 network is chaotic.
%   match_rtol    1e-9 (default): how closely the frozen gains at the
%                 rebuilt states must agree with those the local_lyapunov
%                 stage saved, when its spectra file is in the run
%                 directory (run_switch_boundary_stage's check).
%
% See also: run_switch_boundary_stage, switch_boundary_load,
%           local_lyapunov_run_setup, run_local_lyapunov, paper_opt_in_stages

arguments
    cfg (1,1) struct
end

% A dendritic time constant per neuron (cfg.tau_d_spread, the bundle's):
% the run is made with it, as the local_lyapunov stage makes it, and the
% boundary is the one Tom accepted on 2026-12-18 (item 10,
% run_switch_boundary_stage). Off ([]), the plan is what it always was.
tau_d_spread = bundle_tau_d_spread(cfg, 'switch_boundary');

ALLOWED = {'sigma', 'w', 'use_parallel', 'match_rtol'};
SIGMA_DEFAULT = [-30:0.5:-8.5, -8:0.1:10];
W_DEFAULT = [0:0.05:1, 1.1:0.1:4, 4.25:0.25:18];

if ~isfield(cfg, 'run_mode') || ~ismember(cfg.run_mode, run_mode_names())
    bad_config('The switch_boundary stage needs cfg.run_mode, one of %s.', strjoin(run_mode_names(), ', '));
end
preset_name = field_or(cfg, 'local_lyapunov_preset', '');
if isempty(preset_name); preset_name = field_or(cfg, 'preset_name', ''); end
if isempty(preset_name)
    bad_config('The switch_boundary stage rebuilds the local_lyapunov stage''s run; the bundle names no preset for it.');
end

opts = field_or(cfg, 'switch_boundary', struct());
if isempty(opts); opts = struct(); end
if ~(isstruct(opts) && isscalar(opts))
    bad_config('cfg.switch_boundary must be a scalar struct.');
end
unknown = setdiff(fieldnames(opts), ALLOWED);
if ~isempty(unknown)
    bad_config('cfg.switch_boundary has unknown field(s) %s. Allowed: %s.', strjoin(unknown', ', '), strjoin(ALLOWED, ', '));
end
sigma = field_or(opts, 'sigma', SIGMA_DEFAULT);
w = field_or(opts, 'w', W_DEFAULT);
use_parallel = field_or(opts, 'use_parallel', true);
match_rtol = field_or(opts, 'match_rtol', 1e-9);
if ~(isnumeric(sigma) && isvector(sigma) && numel(sigma) >= 2 && all(isfinite(sigma)) && all(diff(sigma) > 0))
    bad_config('cfg.switch_boundary.sigma must be an increasing vector of real parts (1/s).');
end
if ~(isnumeric(w) && isvector(w) && numel(w) >= 2 && all(isfinite(w)) && all(diff(w) > 0) && w(1) == 0)
    bad_config('cfg.switch_boundary.w must be an increasing vector of imaginary parts (rad/s) that starts at 0.');
end
if ~(isscalar(match_rtol) && isfinite(match_rtol) && match_rtol >= 0)
    bad_config('cfg.switch_boundary.match_rtol must be a nonnegative scalar.');
end

n_samples = field_or(cfg, 'local_lyapunov_spectra_n_samples', 0);
if ~(isscalar(n_samples) && n_samples == round(n_samples) && n_samples >= 2)
    bad_config(['The switch_boundary stage evaluates the boundary at the states the local_lyapunov stage samples ' ...
        'along its run: cfg.local_lyapunov_spectra_n_samples must be at least 2 (with_switch_spectra sets it).']);
end

% The run, with run_local_lyapunov's own defaults where the bundle is silent.
run = struct('preset_name', preset_name, ...
    'T', field_or(cfg, 'local_lyapunov_T', 60), ...
    'step_duration_s', field_or(cfg, 'local_lyapunov_step_duration_s', 0), ...
    'accumulation_start_s', field_or(cfg, 'local_lyapunov_accumulation_start_s', NaN), ...
    'warmup_s', field_or(cfg, 'local_lyapunov_warmup_s', NaN), ...
    'simulation_start_s', field_or(cfg, 'local_lyapunov_simulation_start_s', 0), ...
    'n_override', field_or(cfg, 'local_lyapunov_n_override', 0), ...
    'conditions', {bundle_run_conditions(cfg)}, ...
    'fs', field_or(cfg, 'fs', 0), ...
    'ode_solver', field_or(cfg, 'ode_solver', ''), ...
    'verbose', 'near-none', ...
    'input_directions', {field_or(cfg, 'local_lyapunov_input_directions', {})}, ...
    'input_worst_case', field_or(cfg, 'local_lyapunov_input_worst_case', []), ...
    'input_direction_norm', field_or(cfg, 'local_lyapunov_input_direction_norm', []));
if ~isempty(tau_d_spread); run.tau_d_spread = tau_d_spread; end   % only with the option (local_lyapunov_run_setup)
% The arguments are checked now (window, cadence, direction names). A
% 'worst_case' step without a named source takes the run directory's
% transient_gain file, which only the run function knows; a placeholder
% vector stands in for it here.
probe = run;
if any(strcmp(run.input_directions, 'worst_case')) && isempty(run.input_worst_case); probe.input_worst_case = 1; end
try
    setup = local_lyapunov_run_setup(probe);
catch err
    bad_config('The switch_boundary stage cannot describe the local_lyapunov run: %s', err.message);
end
start_s = field_or(cfg, 'local_lyapunov_spectra_start_s', NaN);
if isnan(start_s); start_s = setup.acc_start; end
if ~(start_s >= setup.acc_start && start_s < setup.T)
    bad_config('cfg.local_lyapunov_spectra_start_s must lie in the accumulation window, [%g, %g) s.', setup.acc_start, setup.T);
end

plan = struct();
plan.folder       = 'switch_boundary';
plan.run          = run;
plan.conditions   = setup.cond_names;
plan.n_samples    = n_samples;
plan.start_s      = start_s;
plan.state_times  = linspace(start_s, setup.T, n_samples);   % run_local_lyapunov's spectra_along_run
plan.sigma        = reshape(double(sigma), 1, []);
plan.w            = reshape(double(w), 1, []);
plan.use_parallel = logical(use_parallel);
plan.match_rtol   = match_rtol;
plan.verbose      = field_or(cfg, 'verbose', 'minimal');
end

%% ------------------------------------------------------------------------
function v = field_or(s, name, default)
v = default;
if isfield(s, name) && ~isempty(s.(name)); v = s.(name); end   % an empty setting is an unset one
end

function bad_config(varargin)
error('switch_boundary_stage_plan:BadConfig', varargin{:});
end
