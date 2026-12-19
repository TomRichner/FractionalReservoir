function ctx = resolve_run_context(analysis, opts)
% RESOLVE_RUN_CONTEXT Settings one analysis needs, resolved from named arguments.
%
%   ctx = RESOLVE_RUN_CONTEXT('sensitivity')
%   ctx = RESOLVE_RUN_CONTEXT('param_space', 'preset_name', 'celltype_pairs', ...
%                             'run_mode', 'fast', 'output_dir', d, 'save_figs', true)
%
% Replaces two things at once.
%
% FIRST, the ~60 lines of preamble that were copy-pasted across
% run_sensitivity_analysis, run_tau_sensitivity_analysis and
% run_param_space_analysis: save_figs resolution, the run_mode default, the
% preset lookup, the model class, the conditions, and the
% merge_struct(preset, cfg.model) layering. Three copies meant three chances to
% drift, and they had already drifted in their defaults (`production` in two of
% them, `medium` in the orchestrator).
%
% SECOND, and the reason this exists at all, the `master_*` BASE-WORKSPACE
% PROTOCOL. The sub-scripts used to read master_output_dir, master_save_figs,
% master_model_overrides, master_model_class, master_conditions, run_mode and
% save_figs out of whatever workspace happened to be calling them, with
% exist(...,'var'). That had three costs:
%
%   * You could not tell what a sub-script needed without grepping for exist().
%   * A variable left behind by one run silently applied to the next --
%     run_overnight_queue.m existed ONLY to scrub them between pipelines, which
%     its own header admitted was the reason it was a script at all.
%   * The sub-scripts had to skip their own clear/clc when master_output_dir was
%     set, so that "am I being orchestrated?" leaked into their cleanup logic.
%
% All three vanish once the settings are arguments: a function has its own
% scope, so there is nothing to leak and nothing to scrub.
%
% INPUTS
%   analysis        which table row of analysis_run_config to read. 'dc_lle' is
%                   accepted but has no row -- it carries its own run_mode
%                   switch, because the DC staircase fixes T_range by
%                   construction (dc_levels x hold_dur) and the fs/T_range
%                   tuning the PSA analyses share does not apply. ctx.cfg is
%                   left empty in that case.
%   preset_name     srnn_param_preset key. Supplies the model overrides, the
%                   MODEL CLASS they are written for, and the ADAPTATION
%                   CONDITIONS -- a preset with its own depression routes can
%                   only express them through a condition.
%   run_mode        analysis_run_config mode; see run_mode_names() for the
%                   canonical list ('essential' | 'fast' | 'fastmedium' |
%                   'medium' | 'medium2' | 'production').
%   output_dir      shared run directory. '' means "let ParamSpaceAnalysis2
%                   create its own dated folder", which is what a standalone
%                   run wants.
%   save_figs       whether the caller wants extra figure formats written.
%   param_space_seed  seed for the joint parameter-space sample (FD-016).
%                   Empty, the default, leaves it unset: the sample is drawn
%                   from the clock, as it always was. A nonnegative integer
%                   makes two runs sample the same grid points; see
%                   ParamSpaceAnalysis2.sample_seed. Used by 'param_space' only.
%   conditions      names of the preset's conditions to run (FD-030); empty,
%                   the default, = every condition the preset states. Resolved
%                   by preset_with_conditions (an error on a name the preset
%                   does not state).
%
% OUTPUT ctx, with the fields every caller needs:
%   .analysis .run_mode .preset_name .verbose .save_figs .output_dir
%   .param_space_seed  as given ([] = unset)
%   .preset_defaults  the preset struct as srnn_param_preset returned it
%   .model_class      'SRNNModel2' | 'SRNNCellTypePairs'
%   .conditions       the preset's adaptation regimes, spelled for that class
%                     (the named ones only, when 'conditions' names some)
%   .cfg              analysis_run_config output (empty for 'dc_lle')
%   .model_defaults   merge_struct(preset_defaults, cfg.model) -- preset FIRST,
%                     so run_mode keeps final say over its own knobs
%   .n_levels .n_reps sweep size (n_reps absent for 'param_space')
%   .integer_params   {'n','indegree'} -- NOT the class default, which lists
%                     SRNNModel2's adaptation counts and is wrong for Pairs
%   .f_param          'f' on SRNNModel2, 'f_E' on SRNNCellTypePairs. The
%                     fraction-excitatory axis is a scalar property on one and a
%                     scalar ALIAS onto a 1 x C row on the other, so the axis
%                     name differs even though the quantity does not.
%
% See also: analysis_run_config, srnn_param_preset, validate_preset_conditions,
%           merge_struct, run_all_analyses

arguments
    analysis (1,:) char {mustBeMember(analysis, ...
        {'sensitivity', 'tau_sensitivity', 'param_space', 'dc_lle'})}
    opts.preset_name (1,:) char = 'default'
    opts.run_mode    (1,:) char = 'production'
    opts.output_dir  (1,:) char = ''
    opts.save_figs   (1,1) logical = false
    opts.verbose                   = 'minimal'   % 'verbose' | 'minimal' | 'near-none' (or a logical); see verbose_level
    opts.param_space_seed          = []          % [] = unset; else ParamSpaceAnalysis2.sample_seed for the joint sample
    opts.conditions                = {}          % the preset's conditions to run, by name; {} = all (FD-030)
    opts.fs                        = 0           % integration rate; 0 or [] = the run-mode table's (FD-031 item 14)
    opts.ode_solver                = ''          % integrator; '' = the run-mode table's (stage_solver; Tom 2026-11-17: sra1 everywhere)
    opts.tau_d_spread              = []          % per-neuron spread of the dendritic time constant; [] or 0 = off (stage_tau_d_args)
end

ctx = struct();
ctx.analysis    = analysis;
ctx.run_mode    = opts.run_mode;
ctx.preset_name = opts.preset_name;
ctx.output_dir  = opts.output_dir;
ctx.save_figs   = opts.save_figs;
ctx.verbose     = verbose_name(opts.verbose);
% Carried as given; ParamSpaceAnalysis2 validates it. Only
% run_param_space_analysis reads it: the 1-D sweeps run in sequential order
% and draw nothing.
ctx.param_space_seed = opts.param_space_seed;

% The preset carries three things, not one: the overrides, the class they are
% written for, and the conditions. Taking all three from the same call is what
% stops a Pairs preset being swept with SRNNModel2-shaped conditions. The
% conditions may be narrowed by name ('conditions'; FD-030): a bundle that
% simulates fewer than its preset states. Empty, the default, keeps them all.
[ctx.preset_defaults, ctx.model_class, ctx.conditions] = ...
    preset_with_conditions(opts.preset_name, opts.conditions);

% Resolved BEFORE analysis_run_config, which needs it: a preset carrying
% sigma_u_noise > 0 selects that mode's STOCHASTIC integrator in place of its
% deterministic one.
if strcmp(analysis, 'dc_lle')
    ctx.cfg            = struct([]);
    ctx.model_defaults = ctx.preset_defaults;
    if ~isempty(stage_tau_d_args(opts.tau_d_spread, 'resolve_run_context'))
        tau_d_spread_refuse('dc_lle', 'resolve_run_context');   % not a stage that runs with a per-neuron tau_d
    end
else
    ctx.cfg = analysis_run_config(analysis, opts.run_mode, ctx.preset_defaults);
    % The bundle's integration rate, when the caller passes one (FD-031 item
    % 14: run_all_paper_analyses hands on the bundle config's cfg.fs). It
    % replaces the mode table's fs only; the table's sizes, window and
    % solver stand. 0 or empty keeps the table's rate. The dc_lle branch
    % above has no table here and ignores it: run_dc_lle_analysis takes its
    % own 'fs'.
    ctx.cfg.model.fs = stage_fs(opts.fs, ctx.cfg.model.fs, 'resolve_run_context');
    % The bundle's integrator likewise (cfg.ode_solver, stage_solver): it
    % replaces the table's choice (sra1 for a noisy preset, its
    % deterministic solver otherwise); empty keeps the table's.
    ctx.cfg.model.ode_solver = stage_solver(opts.ode_solver, ctx.cfg.model.ode_solver, 'resolve_run_context');
    % Preset first, run_mode timings second, so run_mode keeps final say over
    % ode_solver / fs / T_range / lya_T_interval, and so a whole-struct preset
    % assignment cannot clobber them.
    ctx.model_defaults = merge_struct(ctx.preset_defaults, ctx.cfg.model);
    % The per-neuron spread of the dendritic time constant, when the caller
    % asks for one (the bundle's cfg.tau_d_spread): a model default of every
    % job. Off, nothing is added and the context is what it always was.
    tau_d_args = stage_tau_d_args(opts.tau_d_spread, 'resolve_run_context');
    if ~isempty(tau_d_args)
        ctx.model_defaults.tau_d_spread = tau_d_args{2};
    end

    ctx.n_levels = ctx.cfg.n_levels;
    if isfield(ctx.cfg, 'n_reps')
        ctx.n_reps = ctx.cfg.n_reps;
    end
end

% ParamSpaceAnalysis2's class default for integer_params lists SRNNModel2's
% adaptation counts, which are not SRNNCellTypePairs properties at all. Only n
% and indegree are integer-valued axes common to both classes.
ctx.integer_params = {'n', 'indegree'};

if strcmp(ctx.model_class, 'SRNNCellTypePairs')
    ctx.f_param = 'f_E';
else
    ctx.f_param = 'f';
end

if verbose_level(ctx.verbose) >= 1
    report(ctx);
end
end

function report(ctx)
% One line per run, naming everything that decides what the numbers mean.
% The first line is the stage's one 'minimal' line; the rest is 'verbose'.
if isempty(ctx.cfg)
    vprintf(ctx.verbose, 'minimal', '[%s] run_mode=%s, preset=%s (%s)\n', ...
        ctx.analysis, ctx.run_mode, ctx.preset_name, ctx.model_class);
    return
end

if isfield(ctx, 'n_reps')
    reps_str = sprintf(', n_reps=%d', ctx.n_reps);
else
    reps_str = '';       % param_space has no reps axis
end
vprintf(ctx.verbose, 'minimal', '[%s] run_mode=%s, preset=%s (%s), n_levels=%d%s\n', ...
    ctx.analysis, ctx.run_mode, ctx.preset_name, ctx.model_class, ...
    ctx.n_levels, reps_str);
vprintf(ctx.verbose, 'verbose', '[%s] ode_solver=%s, fs=%d, T_range=[%g %g]\n', ...
    ctx.analysis, ctx.cfg.model.ode_solver, ctx.cfg.model.fs, ...
    ctx.cfg.model.T_range(1), ctx.cfg.model.T_range(2));
if ctx.cfg.is_stochastic
    % Worth its own line: the integrator was chosen by the PRESET's noise, not
    % by the run mode, which is the one place the two knobs are not orthogonal.
    vprintf(ctx.verbose, 'verbose', '[%s] stochastic: sigma_u_noise=%g, integrator=%s\n', ...
        ctx.analysis, ctx.preset_defaults.sigma_u_noise, ctx.cfg.model.ode_solver);
end
end
