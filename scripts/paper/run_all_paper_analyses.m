function run_dir = run_all_paper_analyses(cfg)
% RUN_ALL_PAPER_ANALYSES All heavy compute for the paper, into one run directory.
%
%   run_dir = RUN_ALL_PAPER_ANALYSES()                                  % production
%   run_dir = RUN_ALL_PAPER_ANALYSES(paper_config('run_mode', 'fast'))  % smoke test
%   run_dir = RUN_ALL_PAPER_ANALYSES(paper_config())
%
% Takes ONE argument, a config STRUCT. It does not accept name-value pairs --
% those belong to paper_config, which is the single place a run is configured.
% (This header used to advertise RUN_ALL_PAPER_ANALYSES('run_mode', 'fast'),
% which errors with "Too many input arguments".)
%
% ENTRY POINT ONE OF TWO. This is the expensive half: everything that simulates
% for hours. make_all_paper_figures is the cheap half, and reads what this
% writes.
%
% Stages, all into a single dated data/param_space/run_all_<dt>/ directory:
%
%   1. the sweep pipeline   run_all_analyses -- seven 1-D sensitivity sweeps,
%                           the tau_a sweep, and the 7-D parameter-space grid
%                           (randomly subsampled), each under every adaptation
%                           condition the preset defines
%   2. memory capacity      run_memory_capacity -- paired trials across the four
%                           conditions
%   3. MC example           run_memory_capacity_example -- one network, kept
%                           per-delay reconstructions
%   4. eig heatmap          run_eig_heatmap -- pooled Jacobian eigenvalues
%   5. numerics             run_numerics_verification -- SRA1 reshot against a
%                           1e-10 ode45 reference (and against itself on a
%                           shared Brownian path), Benettin vs QR on a reduced
%                           network; feeds two supplemental figures
%   6. DC-LLE               run_dc_lle_analysis -- local Lyapunov exponent vs
%                           tonic DC drive, across seeds and every condition
%
% Stage 1 writes run_manifest.mat, which is what make_all_paper_figures uses to
% find this run later. Stages 2-6 write into subfolders of it, so a run
% directory holds everything the paper was built from.
%
% (The list above is from when there were six; the stages as they run today,
% in order, are paper_stage_names.)
%
% SELECTING STAGES (FD-023). By default every stage runs. A bundle may name
% the ones it wants:
%   cfg.stages   cell of stage names from paper_stage_names; absent or empty
%                = all. Order is ignored; stages run in the order below.
%   cfg.sweeps   which sweeps stage 1 runs ('sensitivity', 'tau',
%                'param_space'); absent or empty = all three.
%   cfg.eig_heatmap_examples   the eig-heatmap stage's examples; absent or
%                empty = its default three.
%   cfg.eig_heatmap_ritz_K     K of the eig-heatmap stage's Ritz pass (FD-033);
%                absent or 0 = no pass. Set by with_ritz_overlay.
%   cfg.local_lyapunov_spectra_n_samples   states of the local-Lyapunov
%                stage's own run at which to save the Jacobian's spectra and
%                the projected Jacobian of its top-K pass (FD-034); absent or
%                0 = none. Set by with_switch_spectra, with
%                cfg.local_lyapunov_spectra_start_s (the time of the first of
%                those states; absent = the accumulation start).
% OPT-IN STAGES run only when cfg.stages names them, after the stages above;
% "every stage" does not include them. paper_opt_in_stages lists them, and
% each one's plan function documents the config fields it reads and checks
% them in the pre-flight (mc_gain_sweep: mc_gain_sweep_stage_plan).
% An unknown name is an error in the pre-flight, before any compute and
% before the run directory is created (paper_stage_plan). A stage not run is
% printed as SKIPPED in the summary and recorded in run_manifest
% (stages_run, stages_skipped, sweeps_run, sweeps_skipped; absent from a run
% that selected nothing), so the directory says what it does not contain.
% The run directory, its provenance and its manifest are made whatever is
% selected. A figure whose stage was skipped errors by design
% (resolve_data_file): the bundle's figure registry must not list it.
%
% SELECTING CONDITIONS (FD-030). By default every stage simulates every
% condition its preset states. A bundle may name the ones to simulate:
%   cfg.run_conditions   cell of condition names; absent or empty = all.
% Every stage takes the list (as its 'conditions' argument, or from cfg for
% the illustrations and the opt-in stages), each resolving it against its
% own preset with preset_with_conditions; it is checked against every preset
% a selected stage runs on in the pre-flight, and recorded in run_manifest
% as conditions_run. (cfg.conditions is the other list: which conditions the
% FIGURES draw.)
%
% ERROR ISOLATION. Each stage is wrapped: a failure is reported and the queue
% continues, so an overnight run does not lose four hours of finished sweeps to
% a crash in the last twenty minutes. The summary says what ran and what did not.
%
% WHICH NETWORK, and how much compute, come from paper_config -- edit that file,
% not this one.
%
% See also: paper_config, make_all_paper_figures, run_all_analyses,
%           run_memory_capacity, run_eig_heatmap

arguments
    cfg = paper_config()
end

setup_paths();
if ~isstruct(cfg); error('run_all_paper_analyses:BadConfig', 'cfg must be a struct.'); end

%% PREFLIGHT: the run mode must be one every stage understands
% Checked HERE, before anything simulates, because the failure it guards was
% silent and expensive. Stage 1 validated run_mode itself, so a mode it accepted
% started hours of sweeps -- and stages 2-5 then hit their own switch statements,
% threw "Unknown run_mode", and were reported as FAILED rows far down a long log.
% On 2026-09-03 single_multi_TS ran that way at 'fast2': the sweeps finished,
% memory capacity / mc_example / eig_heatmap produced nothing, and
% fig_memory_capacity then fell back to a twelve-day-old .mat and reported
% SUCCESS. The stale figure was indistinguishable from a good one.
%
% run_mode_names() is now the single list every stage validates against, and
% test_run_modes asserts each stage really accepts every name in it. This check
% is the cheap front line: it costs microseconds and fails before the output
% directory is created.
valid_modes = run_mode_names();
if ~ismember(cfg.run_mode, valid_modes)
    error('run_all_paper_analyses:BadRunMode', ...
        ['run_mode ''%s'' is not one of: %s.\n\n' ...
         'Checked before any compute starts: a mode that only SOME stages ' ...
         'understand used to run the sweeps to completion and then lose the\n' ...
         'later stages one by one. (''fast2'' was removed 2026-09-03 for ' ...
         'exactly that reason -- use ''fast''.)'], ...
        cfg.run_mode, strjoin(valid_modes, ', '));
end

%% PREFLIGHT: which stages and sweeps this bundle runs (FD-023)
% cfg.stages and cfg.sweeps select; absent or empty means everything, as
% before the fields existed. paper_stage_plan validates the names against
% paper_stage_names and errors on an unknown one HERE, before any compute and
% before the run directory is created, for the same reason the run mode is
% checked here. The run mode sets sizes; this sets which stages run; the two
% are separate (run_mode_names).
plan = paper_stage_plan(cfg);

% cfg.eig_heatmap_examples (optional; absent or empty = the stage's default,
% the reference network and the two E:I-imbalanced examples) is passed to
% run_eig_heatmap as its 'examples'. A bundle whose figures read only the
% reference names that one example and saves the other two.
eig_args = {};
if isfield(cfg, 'eig_heatmap_examples') && ~isempty(cfg.eig_heatmap_examples)
    ex = cfg.eig_heatmap_examples;
    if ~(isstruct(ex) && all(isfield(ex, {'label', 'overrides'})))
        error('run_all_paper_analyses:BadEigExamples', ...
            'cfg.eig_heatmap_examples must be a struct array with fields label and overrides (see run_eig_heatmap).');
    end
    eig_args = {'examples', ex};
end
% cfg.eig_heatmap_ritz_K (optional, FD-033; absent or 0 = no Ritz pass, the
% stage as it always was) goes to run_eig_heatmap as its 'ritz_K': the
% Jacobian projected on the top-K Lyapunov subspace at the sampled states.
% No bundle sets it by default; with_ritz_overlay does, with the figures.
if isfield(cfg, 'eig_heatmap_ritz_K') && ~isempty(cfg.eig_heatmap_ritz_K) && cfg.eig_heatmap_ritz_K > 0
    eig_args = [eig_args, {'ritz_K', cfg.eig_heatmap_ritz_K}];
end

% WHICH CONDITIONS ARE SIMULATED (FD-030): cfg.run_conditions, a cell of
% condition names (bundle_run_conditions); absent or empty = every condition
% each stage's preset states, as before the field existed. When set, it goes
% to every stage below as its 'conditions' argument (the illustrations and
% the opt-in stages read it from cfg), and is checked HERE against every
% preset a selected stage runs on, before any compute and before the run
% directory is created: a name a preset lacks would otherwise surface as a
% FAILED stage hours into the run. The single-neuron illustration keeps its
% own preset's conditions (run_paper_illustrations).
run_conditions = bundle_run_conditions(cfg);
ll_preset = cfg.preset_name;
if isfield(cfg, 'local_lyapunov_preset') && ~isempty(cfg.local_lyapunov_preset); ll_preset = cfg.local_lyapunov_preset; end
if ~isempty(run_conditions)
    checked = {cfg.preset_name};
    if any(ismember({'memory_capacity', 'mc_example'}, plan.stages)); checked{end+1} = cfg.mc_preset; end
    if ismember('local_lyapunov', plan.stages); checked{end+1} = ll_preset; end
    for p = unique(checked, 'stable')
        preset_with_conditions(p{1}, run_conditions);   % errors on a name the preset lacks
    end
end
cond_args = {};
if ~isempty(run_conditions); cond_args = {'conditions', run_conditions}; end

% THE INTEGRATION RATE (FD-031 item 14): cfg.fs, stated once in the bundle
% config (500 Hz in mu7chain_config and the bundles built on it); absent,
% empty or 0 = each stage keeps its own rate, as before the field existed.
% Checked here, before any compute. It goes as 'fs' to the sweeps (through
% run_all_analyses and resolve_run_context, replacing the analysis_run_config
% mode table's rate), eig_heatmap, lyapunov_spectrum, transient_gain,
% local_lyapunov and dc_lle; run_paper_illustrations reads it from cfg.
% THE INTEGRATOR likewise (Tom, 2026-11-17): cfg.ode_solver, 'sra1' in
% mu7chain_config, so every paper simulation uses SRA1 at cfg.fs (without
% noise SRA1 is Ralston's second-order Runge-Kutta). Absent or empty = each
% stage keeps its own choice. Checked here (stage_solver), before compute.
% Both go to every stage below, memory capacity, mc_example, block C's
% grids (mc_gain_sweep_stage_plan, as protocol.fs) and the noise-switch
% rollouts (noise_switch_stage_plan, which also takes store_fs and
% example_fs dividing fs) included; memory capacity takes cfg.mc_ode_solver
% before cfg.ode_solver when a bundle names both. The other opt-in stages
% that simulate read both from cfg in their plans as well
% (lyapunov_spectrum_n80_stage_plan; outlier_spectra_stage_plan and
% outlier_structures_stage_plan, whose own fs knob overrides cfg.fs for
% that stage); frequency_response and eigenvalue_density simulate nothing.
% ONE STAGE KEEPS ITS OWN RATES AND SOLVERS, by design:
%   numerics         run_numerics_verification integrates at several rates
%                    and with several solvers (an fs ladder against a fine
%                    reference) to measure the step error; one rate or one
%                    solver would defeat it.
fs_run = 0;
if isfield(cfg, 'fs'); fs_run = stage_fs(cfg.fs, 0, 'run_all_paper_analyses'); end
fs_args = {};
if fs_run > 0; fs_args = {'fs', fs_run}; end
solver_run = '';
if isfield(cfg, 'ode_solver'); solver_run = stage_solver(cfg.ode_solver, '', 'run_all_paper_analyses'); end
solver_args = {};
if ~isempty(solver_run); solver_args = {'ode_solver', solver_run}; end
fs_args = [fs_args, solver_args];   % every stage that takes the rate takes the integrator

% A DENDRITIC TIME CONSTANT PER NEURON: cfg.tau_d_spread (bundle_tau_d_spread;
% absent, empty or 0 = off, and every stage below is called exactly as
% before the field existed). No bundle config sets it. When set, it goes as
% 'tau_d_spread' to the stages whose results are defined whatever the time
% constants are (tau_d_spread_stage_table: the sweeps, eig_heatmap,
% transient_gain, local_lyapunov, memory_capacity, mc_example;
% paper_illustrations, uncoupled_reference and mc_gain_sweep read it from
% cfg), and a bundle that selects ANY
% other stage is refused HERE, before any compute and before the run
% directory is created: each of those computes something that is defined
% with one tau_d, and what it is with several is a decision that is not
% made (tau_d_spread_refuse names the item per stage). A stage is never
% run without the spread in a bundle that asks for it.
tau_d_args = stage_tau_d_args(bundle_tau_d_spread(cfg), 'run_all_paper_analyses');
if ~isempty(tau_d_args)
    policy = tau_d_spread_stage_table();
    waiting = plan.stages(~ismember(plan.stages, {policy([policy.opened]).name}));
    if ~isempty(waiting)
        tau_d_spread_refuse(waiting{1}, sprintf(['run_all_paper_analyses: cfg.tau_d_spread is set and the bundle ' ...
            'selects %d stage(s) that do not run with it (%s); the first'], numel(waiting), strjoin(waiting, ', ')));
    end
end

% The opt-in stages this bundle selects (paper_opt_in_stages): each checks
% its own part of the config here and returns the plan its run takes. One
% the bundle does not select is not looked at.
opt_in = paper_opt_in_stages();
opt_in = opt_in(ismember({opt_in.name}, plan.stages));
opt_in_plans = arrayfun(@(stage) stage.plan(cfg), opt_in, 'UniformOutput', false);

% THE WORST-CASE INPUT STEP (Plan 4, FD-059). A 'worst_case' entry of
% cfg.local_lyapunov_input_directions with cfg.local_lyapunov_input_worst_case
% empty (the mu7chain bundles' default since 2026-12-01) means "the optimal
% input that THIS run's transient_gain stage saved". The config cannot name
% the run directory, so the source is resolved below, once run_dir exists,
% to <run_dir>/transient_gain/transient_gain_data.mat (the same file
% run_switch_boundary_stage takes for an empty source). transient_gain runs
% before local_lyapunov (paper_stage_names' order) and switch_boundary,
% an opt-in stage, after both. A bundle that selects either reader without
% transient_gain is refused HERE, before any compute: the reader would
% otherwise fail hours into the run.
ll_worst_from_run = worst_case_from_run(cfg);
ll_readers = intersect({'local_lyapunov', 'switch_boundary'}, plan.stages, 'stable');
if ll_worst_from_run && ~isempty(ll_readers) && ~ismember('transient_gain', plan.stages)
    error('run_all_paper_analyses:WorstCaseNeedsTransientGain', ...
        ['cfg.local_lyapunov_input_directions has a ''worst_case'' step and cfg.local_lyapunov_input_worst_case ' ...
         'is empty, which means this run''s transient_gain stage; but the bundle selects %s without ' ...
         'transient_gain. Add ''transient_gain'' to cfg.stages, or name the source in ' ...
         'cfg.local_lyapunov_input_worst_case (a transient_gain_data.mat or an n x 1 direction).'], ...
        strjoin(ll_readers, ' and '));
end

%% PREFLIGHT: this session must have a pool allocation
% Hours of sweeps on an unknown number of workers is not something to find
% out afterwards. With automatic pool creation off, a session that never
% opened a pool runs every parfor serially; and several MATLAB sessions
% share this machine, so the size is for whoever divides it to decide, not
% this function. pool_set(N) records it; pool_set(0) is an allocation too
% (run serially, on purpose) and is accepted. Checked before any compute and
% before the run directory is created.
pc = pool_config();
if ~pc.is_set
    error('run_all_paper_analyses:NoPoolAllocation', ...
        ['No parallel-pool allocation is set for this MATLAB session, so the analyses are ' ...
         'refused rather than run serially for hours.\n%s'], pc.how_to_set);
end

% KEEP THE SWEEP PLOTS OFF SCREEN unless asked otherwise (cfg.visible_figures,
% default false). The sub-analyses plot and save at the end of each stage, and
% each new window raises itself and takes keyboard focus -- so an unattended run
% repeatedly interrupts whatever else is being done on the machine. The figures
% are still drawn and still saved; only the window is suppressed.
%
% Unlike the figure entry point, there is no per-figure `visible` argument to
% pass here: run_all_analyses' sub-analyses call psa.plot_sensitivity and friends
% directly. The graphics-root default is what reaches them.
%
% with_graphics_defaults returns an onCleanup, so the session's own setting comes
% back when this returns -- including if a stage throws past the wrapper. Held in
% a variable that stays in scope for the whole function; do not clear it.
visible_figures = isfield(cfg, 'visible_figures') && cfg.visible_figures;
if ~visible_figures
    fig_visibility = with_graphics_defaults('DefaultFigureVisible', 'off'); %#ok<NASGU>
end

vprintf(cfg.verbose, 'minimal', '[paper analyses] preset=%s run_mode=%s start=%s\n', cfg.preset_name, cfg.run_mode, datetime('now'));
t_all = tic;

%% 1. The sweep pipeline -- creates the run directory and its manifest
% cfg.run_dir is the SAME field make_all_paper_figures reads from: one
% directory, two stages. Empty (the paper's case) means "make your own dated
% folder", which is what run_all_analyses does with an empty output_dir. A
% relative path resolves against the project root, so a config can say
% 'data/fast_4' without caring what the cwd is -- same rule as fig_root.
% The transcript is saved with the data (TR, 2026-09-14):
% <run_dir>/command_window.log. Since 2026-09-15 it is written by vlog, the
% sink every vprintf / vfail line is appended to, instead of diary: diary
% only sees the command window, and a run launched through the MATLAB MCP
% server has its output captured before diary does, so those logs came out
% empty. With a named run_dir the log opens before the first stage; with an
% auto-named one it can only open once run_all_analyses has created the
% directory, so the sweep stage's lines are missing from that log. One log
% at a time, process-global; the onCleanup closes it however this exits.
%
% cfg.param_space_seed (optional; absent or empty = unset) seeds the joint
% parameter-space sample, so two runs of a bundle simulate the same grid
% points (FD-016). Unset, the sample is drawn from the clock as it always
% was. Checked here, before any compute: the PSA would reject a bad value
% too, but only after the two sensitivity stages had run.
param_space_seed = [];
if isfield(cfg, 'param_space_seed'); param_space_seed = cfg.param_space_seed; end
if ~isempty(param_space_seed) && ~(isnumeric(param_space_seed) && isscalar(param_space_seed) && ...
        isreal(param_space_seed) && isfinite(param_space_seed) && param_space_seed >= 0 && ...
        param_space_seed == floor(param_space_seed) && param_space_seed <= 2^32 - 1)
    error('run_all_paper_analyses:BadParamSpaceSeed', ...
        'cfg.param_space_seed must be empty or a nonnegative integer scalar no larger than 2^32 - 1.');
end
% The sweeps to run go to run_all_analyses by argument, with the stage
% selection for run_manifest. Both are passed ONLY when something is skipped,
% so a bundle that selects nothing makes the call, and the manifest, it
% always did. run_all_analyses is called even when the 'sweeps' stage is not
% selected (with no sweeps): it is what creates the run directory, the
% provenance record and the manifest the figures find the run by.
sweep_args = {};
if plan.is_selection
    sweep_args = {'sweeps', plan.sweeps, 'manifest_fields', ...
        struct('stages_run', {plan.stages}, 'stages_skipped', {plan.stages_skipped})};
end
% The simulated conditions likewise only when the bundle names them; the
% manifest then records them (conditions_run), and make_all_paper_figures
% refuses a figure set that asks for one the run lacks.
sweep_args = [sweep_args, cond_args];
if isempty(cfg.run_dir)
    print_selection(plan, cfg.verbose);
    run_dir = run_all_analyses(cfg.preset_name, cfg.run_mode, 'verbose', cfg.verbose, ...
        'param_space_seed', param_space_seed, sweep_args{:}, fs_args{:}, tau_d_args{:});
    log_guard = start_log(fullfile(run_dir, 'command_window.log'), cfg.verbose); %#ok<NASGU>
else
    out_dir = cfg.run_dir;
    if ~is_absolute_path(out_dir)
        out_dir = fullfile(fileparts(which('setup_paths')), out_dir);
    end
    assert_empty_target(out_dir);
    if ~isfolder(out_dir); mkdir(out_dir); end
    log_guard = start_log(fullfile(out_dir, 'command_window.log'), cfg.verbose); %#ok<NASGU>
    vprintf(cfg.verbose, 'minimal', '  output   : %s\n', out_dir);
    print_selection(plan, cfg.verbose);
    run_dir = run_all_analyses(cfg.preset_name, cfg.run_mode, 'output_dir', out_dir, 'verbose', cfg.verbose, ...
        'param_space_seed', param_space_seed, sweep_args{:}, fs_args{:}, tau_d_args{:});
end

results = struct('stage', {}, 'ok', {}, 'minutes', {}, 'detail', {}, 'err', {});
if plan.runs.sweeps
    results = record(results, 'sweeps', true, toc(t_all)/60, run_dir, '');
end

%% 2-5. The figure-specific compute
% Each writes into the run directory, so the whole paper's inputs sit together.
%
% dc_lle runs LAST because it is the longest of the five and the only one not
% feeding an in-paper figure: if an overnight run is going to be cut short, this
% is the stage to lose. It takes cfg.preset_name -- the paper's own network --
% and sweeps tonic DC across every adaptation condition.
% Memory capacity may run on its own integrator: cfg.mc_ode_solver ('' = let
% mc_run_config pick by the preset's noise). A bundle whose MC preset is the
% paper network with sigma_u_noise = 0 names 'sra1' here so MC uses the same
% integrator as every other stage (rk4 would be the noise-free default).
% The local-Lyapunov stage runs on its own preset when the bundle names one
% (cfg.local_lyapunov_preset: the stimulus-staircase twin of the paper preset;
% ll_preset, resolved in the pre-flight above). Every stage takes the
% bundle's simulated conditions, cond_args (empty when it names none).
ll_args={};
% cfg.local_lyapunov_spectra_n_samples (optional, FD-034; absent or 0 = the
% stage as it always was) is run_local_lyapunov's 'spectra_n_samples', and
% cfg.local_lyapunov_spectra_start_s (optional) its 'spectra_start_s'. Set
% by with_switch_spectra, with the figures; the mu7chain bundles call it
% (their default since FD-046), the others do not.
% cfg.local_lyapunov_n_override (optional, tests only; absent = the preset's
% size) is its 'n_override', so a smoke of the entry point can run this stage
% on a tiny network (FD-046); no bundle sets it.
% cfg.local_lyapunov_input_directions, _input_worst_case and
% _input_direction_norm (optional; Plan 4, FD-059) are its options of those
% names, the directional switches; absent = the random step input. The
% mu7chain bundles set them since 2026-12-01 (Tom's choice); the others do
% not. An empty worst-case source with a 'worst_case' step is this run's
% transient_gain file (pre-flight above). The switch_boundary stage reads
% the same fields, so the two describe one run.
ll_fields={'K','T','step_duration_s','accumulation_start_s','warmup_s','simulation_start_s','spectra_n_samples','spectra_start_s','n_override', ...
    'input_directions','input_worst_case','input_direction_norm'};
for j=1:numel(ll_fields)
    key=['local_lyapunov_' ll_fields{j}];
    if ~isfield(cfg,key), continue; end
    value = cfg.(key);
    if strcmp(ll_fields{j}, 'input_worst_case') && ll_worst_from_run
        value = fullfile(run_dir, 'transient_gain', 'transient_gain_data.mat');
    end
    ll_args=[ll_args,{ll_fields{j},value}]; %#ok<AGROW>
end
if ll_worst_from_run && ~isfield(cfg, 'local_lyapunov_input_worst_case')
    ll_args = [ll_args, {'input_worst_case', fullfile(run_dir, 'transient_gain', 'transient_gain_data.mat')}];
end
mc_solver = solver_run;
if isfield(cfg, 'mc_ode_solver') && ~isempty(cfg.mc_ode_solver); mc_solver = cfg.mc_ode_solver; end
mc_fs_args = {};
if fs_run > 0; mc_fs_args = {'fs', fs_run}; end
% cfg.mc_lean (absent or false = off): both memory-capacity stages take the
% lean path, which holds no state trajectory (same numbers; see run_memory_capacity).
mc_lean = isfield(cfg, 'mc_lean') && ~isempty(cfg.mc_lean) && logical(cfg.mc_lean);
gain_horizon=0; gain_duration=0;
if isfield(cfg,'transient_gain_horizon_s'), gain_horizon=cfg.transient_gain_horizon_s; end
if isfield(cfg,'transient_gain_duration_s'), gain_duration=cfg.transient_gain_duration_s; end
stages = { ...
    'memory_capacity', @() run_memory_capacity( ...
        'preset_name', cfg.mc_preset, 'run_mode', cfg.run_mode, 'verbose', cfg.verbose, ...
        'ode_solver', mc_solver, 'lean', mc_lean, cond_args{:}, mc_fs_args{:}, ...
        'output_dir', run_dir, tau_d_args{:}); ...
    'mc_example',      @() run_memory_capacity_example( ...
        'preset_name', cfg.mc_preset, 'run_mode', cfg.run_mode, 'verbose', cfg.verbose, ...
        'ode_solver', mc_solver, 'lean', mc_lean, cond_args{:}, mc_fs_args{:}, ...
        'output_dir', fullfile(run_dir, 'mc_example'), tau_d_args{:}); ...
    'eig_heatmap',     @() run_eig_heatmap( ...
        'preset_name', cfg.preset_name, 'run_mode', cfg.run_mode, 'verbose', cfg.verbose, ...
        'out_dir', fullfile(run_dir, 'eig_heatmap'), eig_args{:}, cond_args{:}, fs_args{:}, tau_d_args{:}); ...
    'numerics',        @() run_numerics_verification( ...
        'preset_name', cfg.preset_name, 'run_mode', cfg.run_mode, 'verbose', cfg.verbose, ...
        'out_dir', fullfile(run_dir, 'numerics_verification'), cond_args{:}); ...
    'lyapunov_spectrum', @() run_lyapunov_spectrum( ...
        'preset_name', cfg.preset_name, 'run_mode', cfg.run_mode, 'verbose', cfg.verbose, ...
        'out_dir', fullfile(run_dir, 'lyapunov_spectrum'), cond_args{:}, fs_args{:}); ...
    'transient_gain', @() run_transient_gain( ...
        'preset_name', cfg.preset_name, 'run_mode', cfg.run_mode, 'verbose', cfg.verbose, ...
        'out_dir', fullfile(run_dir, 'transient_gain'), ...
        'horizon_s',gain_horizon,'duration_s',gain_duration, cond_args{:}, fs_args{:}, tau_d_args{:}); ...
    'local_lyapunov', @() run_local_lyapunov( ...
        'preset_name', ll_preset, 'run_mode', cfg.run_mode, 'verbose', cfg.verbose, ...
        'out_dir', fullfile(run_dir, 'local_lyapunov'),ll_args{:}, cond_args{:}, fs_args{:}, tau_d_args{:}); ...
    'dc_lle',          @() run_dc_lle_analysis( ...
        'preset_name', cfg.preset_name, 'run_mode', cfg.run_mode, 'verbose', cfg.verbose, ...
        'output_dir', run_dir, cond_args{:}, fs_args{:}) };

if isfield(cfg,'illustrations') && cfg.illustrations
    stages(end+1,:)={'paper_illustrations', @()run_paper_illustrations(cfg,run_dir)};
end
% The opt-in stages this bundle selected follow, in the registry's order.
for k = 1:numel(opt_in)
    stages(end+1, :) = {opt_in(k).name, @() opt_in(k).run(cfg, run_dir, opt_in_plans{k})}; %#ok<AGROW>
end

% Keep the selected stages (FD-023). The table above must hold exactly the
% stages this bundle has (those it runs and those it skips, 'sweeps' apart),
% in paper_stage_names' order, or a selection could name a stage that never
% runs. test_essential_mode checks the fixed part from this file's text,
% without running anything; the assert is the backstop, and it comes after
% the sweeps only because the table needs run_dir.
table_names = stages(:, 1)';
[all_names, ~, opt_in_names] = paper_stage_names();
known_names = [all_names, opt_in_names];
bundle_has  = setdiff([plan.stages, plan.stages_skipped], {'sweeps'});
assert(isequal(table_names, known_names(ismember(known_names, bundle_has))), ...
    'run_all_paper_analyses:StageTableMismatch', ...
    'The stage table (%s) is not paper_stage_names'' list for this bundle.', strjoin(table_names, ', '));
stages = stages(ismember(table_names, plan.stages), :);

for k = 1:size(stages, 1)
    name = stages{k, 1};
    vprintf(cfg.verbose, 'minimal', '[%d/%d] %s\n', k, size(stages, 1), name);
    t0 = tic;
    lastwarn('');
    try
        pool_restart(cfg.verbose);
        detail = stages{k, 2}();
        results = record(results, name, true, toc(t0)/60, detail, '');
        vprintf(cfg.verbose, 'minimal', '  -> %s\n', detail);
    catch ME
        results = record(results, name, false, toc(t0)/60, '', ME.message);
        vfail('  FAILED: %s: %s\n', ME.identifier, ME.message);
        for s = 1:min(3, numel(ME.stack))
            vfail('    at %s (line %d)\n', ME.stack(s).name, ME.stack(s).line);
        end
        vfail('  continuing with the remaining stages\n');
    end
    % MATLAB's own warnings bypass vprintf; the last one raised during the
    % stage goes to the log (not the screen, where it was already shown).
    [wmsg, wid] = lastwarn;
    if ~isempty(wmsg); vlog('append', sprintf('  [last warning] %s: %s\n', wid, wmsg)); end
end

%% Refresh the human-readable record
% write_run_parameters_md is called by run_all_analyses too, but stages 2-4 add
% subfolders after that; regenerating picks them up.
try
    write_run_parameters_md(run_dir);
catch ME
    warning('run_all_paper_analyses:ParametersMdFailed', ...
        'Could not refresh parameters.md: %s', ME.message);
end

%% Summary
vprintf(cfg.verbose, 'near-none', '[paper analyses] complete in %.2f h -> %s\n', toc(t_all)/3600, run_dir);
for k = 1:numel(results)
    r = results(k);
    if r.ok; tag = 'OK    '; else; tag = 'FAILED'; end
    vprintf(cfg.verbose, 'minimal', '  %s  %-18s %7.1f min\n', tag, r.stage, r.minutes);
    if ~r.ok; vfail('          %s\n', r.err); end
end
% What this run directory does NOT hold, by the bundle's own selection (also
% in run_manifest: stages_skipped, sweeps_skipped).
for k = 1:numel(plan.stages_skipped)
    vprintf(cfg.verbose, 'minimal', '  SKIPPED %-18s (not selected by cfg.stages)\n', plan.stages_skipped{k});
end
if plan.runs.sweeps && ~isempty(plan.sweeps_skipped)
    vprintf(cfg.verbose, 'minimal', '  SKIPPED within sweeps: %s (not selected by cfg.sweeps)\n', ...
        strjoin(plan.sweeps_skipped, ', '));
end
vprintf(cfg.verbose, 'verbose', 'Next: make_all_paper_figures(paper_config(''run_dir'', run_dir))\n');
end

%% ------------------------------------------------------------------------
function assert_empty_target(out_dir)
% A named run directory must be absent or empty. This is an ERROR, not a
% warning, because a reused directory ACCUMULATES rather than overwriting.
%
% Each sub-analysis appends its own timestamped folder -- ParamSpaceAnalysis2
% builds <folder_prefix>_<note>_nLevs_<N>_<dt> and descends into it -- so a
% second run adds a parallel set beside the first. What DOES get replaced is
% the top level: run_manifest, git_provenance and parameters.md then describe
% the newest run, in a directory holding several. Figures glob param_space_*,
% 1D_sensitivity_* and tau_sensitivity_* inside the run directory, and
% fig_sensitivity_medians matches those folders by PARAMETER NAME -- so it
% would find two per parameter and silently pick one.
%
% Refusing is cheap; the alternative is discovering it in a figure hours
% later. This does NOT delete anything: what to do with the old run is the
% user's call, and one of the options is "keep it".
if ~isfolder(out_dir); return; end                  % absent is fine; it gets created
listing = dir(out_dir);
listing = listing(~ismember({listing.name}, {'.', '..'}));
if isempty(listing); return; end                    % exists but empty is fine

names = {listing.name};
shown = strjoin(names(1:min(6, numel(names))), ', ');
if numel(names) > 6
    shown = sprintf('%s, ... (%d entries)', shown, numel(names));
end
error('run_all_paper_analyses:TargetNotEmpty', ...
    ['The run directory named by cfg.run_dir is not empty:\n' ...
     '  %s\n' ...
     '  contains: %s\n\n' ...
     'Analyses are refused rather than run, because a reused directory\n' ...
     'ACCUMULATES: each sweep appends its own timestamped subfolder while\n' ...
     'run_manifest and provenance at the top level are replaced, leaving a\n' ...
     'manifest that describes one run in a directory holding several.\n\n' ...
     'Delete or move it, or point cfg.run_dir somewhere else. Leave\n' ...
     'cfg.run_dir empty to get a fresh dated directory automatically.'], ...
    out_dir, shown);
end

function tf = is_absolute_path(p)
% Absolute on either platform: a leading separator, or a Windows drive letter.
% Deliberately NOT isfolder(): whether a relative path happens to exist under
% the current directory must not decide where output lands. Same helper, and
% the same reasoning, as in make_all_paper_figures.
tf = startsWith(p, filesep) || startsWith(p, '/') || ...
     ~isempty(regexp(p, '^[A-Za-z]:[\\/]', 'once'));
end

function print_selection(plan, verbose)
% One line each for what a selecting bundle runs and skips; nothing for a
% bundle that runs everything.
if ~plan.is_selection; return; end
vprintf(verbose, 'minimal', '  stages   : %s\n', list_or_none(plan.stages));
vprintf(verbose, 'minimal', '  skipped  : %s (not selected by cfg.stages)\n', list_or_none(plan.stages_skipped));
end

function tf = worst_case_from_run(cfg)
% True when the bundle's local-Lyapunov input has a 'worst_case' step and
% names no source for it (cfg.local_lyapunov_input_worst_case absent or
% empty): the source is then this run's transient_gain stage.
tf = false;
if ~isfield(cfg, 'local_lyapunov_input_directions') || isempty(cfg.local_lyapunov_input_directions); return; end
if ~any(strcmp(cellstr(cfg.local_lyapunov_input_directions), 'worst_case')); return; end
tf = ~isfield(cfg, 'local_lyapunov_input_worst_case') || isempty(cfg.local_lyapunov_input_worst_case);
end

function s = list_or_none(names)
if isempty(names); s = 'none'; else; s = strjoin(names, ', '); end
end

function results = record(results, stage, ok, minutes, detail, err)
if ~ischar(detail); detail = ''; end
results(end+1) = struct('stage', stage, 'ok', ok, 'minutes', minutes, ...
    'detail', detail, 'err', err);
end

function guard = start_log(log_file, verbose)
% Append every vprintf / vfail line to log_file until the guard is destroyed
% (vlog is process-global and keeps one log; a caller's own is replaced for
% the duration and closed afterwards).
guard = vlog('open', log_file);
vprintf(verbose, 'minimal', '[log] transcript -> %s\n', log_file);
end
