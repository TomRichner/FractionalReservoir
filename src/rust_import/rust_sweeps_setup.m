function S = rust_sweeps_setup(cfg, run_dir, analysis)
%RUST_SWEEPS_SETUP The sweep drivers of one analysis of the sweeps stage, set up as MATLAB's stage sets them up and NOT run.
%
%   S = rust_sweeps_setup(cfg, run_dir, 'sensitivity')   seven entries
%   S = rust_sweeps_setup(cfg, run_dir, 'tau')           one
%   S = rust_sweeps_setup(cfg, run_dir, 'param_space')   one
%   S = rust_sweeps_setup(cfg, run_dir, 'uncoupled_reference')   one
%
%   cfg       a bundle's config (mu7chain_AC_config), with a plan's settings
%             laid over it or none (rust_plan_cfg: cfg.rust_sweeps,
%             cfg.uncoupled_reference)
%   run_dir   the run folder; each driver's output_dir is where MATLAB's
%             stage puts its dated folder (run_dir, or
%             run_dir/uncoupled_reference)
%   S         struct array: name (the crate's group of the sweep: the swept
%             parameter, 'tau', 'param_space', 'sweep'), psa (a configured
%             ParamSpaceAnalysis2 that has not run), ctx (the run context
%             its sizes came from), pattern (what its dated folder matches,
%             relative to run_dir)
%
% WHO CALLS IT. The Rust importer (rust_import_sweeps,
% rust_import_uncoupled_reference), which brings each driver to the state
% run() leaves it in with the crate's results in place of a simulation; and
% make_rust_import_reference, which calls run() on the same drivers to make
% MATLAB's reference for a plan. Both go through here so that the reference
% and the import are set up by one piece of code, and what is copied from
% MATLAB's stage is in one place.
%
% WHAT IS MATLAB'S OWN AND WHAT IS COPIED. The run context is MATLAB's
% (resolve_run_context with the bundle's preset, run mode, conditions, rate,
% integrator and sample seed, as run_all_analyses and
% uncoupled_reference_stage_plan call it); the block-mean ranges are
% mu_block_from_preset's; the conditions of the tau sweep are
% full_adaptation_conditions'; the plan of the uncoupled reference is
% uncoupled_reference_stage_plan's. The sweep functions themselves build
% their driver and run it in one go, so their SET-UP LINES ARE COPIED here
% (they are short, and test_rust_import_sweeps compares what they give with
% what MATLAB's own functions wrote wherever those can be called):
%   sensitivity   run_sensitivity_analysis: the list params_to_sweep, the
%                 psa = ParamSpaceAnalysis2(...) block with folder_prefix,
%                 model_class, integer_params, model_defaults, output_dir,
%                 set_conditions, add_grid_parameter(param, range),
%                 add_grid_levels('reps', 1:n_reps)
%   tau           run_tau_sensitivity_analysis: the choice of the
%                 conditions and their ladder check, the choice of the axis
%                 (tau_a_EI), the driver block and add_vector_parameter with
%                 its arguments, add_grid_levels('reps', ...)
%   param_space   run_param_space_analysis: the driver block, the seven
%                 add_grid_parameter calls, subset_fraction, sample_seed,
%                 set_conditions
%   uncoupled_reference   run_uncoupled_reference_stage: the driver block,
%                 add_grid_levels('level_of_chaos', gains) and ('reps', ...)
% A change to one of those functions has to be made here as well.
%
% A PLAN (cfg.rust_sweeps, see rust_plan_cfg_sweeps) is laid over the run
% context, the struct MATLAB's sweep functions read their sizes from:
% n_levels, n_reps, cfg.n_grid_points, model_defaults; n_range replaces the
% range of the axis n. Without a plan the drivers are the bundle's.
%
% Only SRNNCellTypePairs presets (the tau axis tau_a_EI): anything else is
% an error, since the crate runs nothing else.
%
% See also: rust_import_sweeps, rust_import_psa, make_rust_import_reference,
%           rust_plan_cfg_sweeps, resolve_run_context

arguments
    cfg (1,1) struct
    run_dir (1,:) char
    analysis (1,:) char {mustBeMember(analysis, {'sensitivity', 'tau', 'param_space', 'uncoupled_reference'})}
end
S = struct('name', {}, 'psa', {}, 'ctx', {}, 'pattern', {});
verbose = 'near-none';
if isfield(cfg, 'verbose') && ~isempty(cfg.verbose); verbose = cfg.verbose; end
plan = struct();
if isfield(cfg, 'rust_sweeps') && ~isempty(cfg.rust_sweeps); plan = cfg.rust_sweeps; end
n_range = [100, 1000];                          % run_sensitivity_analysis, run_param_space_analysis
if isfield(plan, 'n_range'); n_range = plan.n_range; end

switch analysis
    case 'sensitivity'
        ctx = context('sensitivity', cfg, run_dir, verbose, plan, 'sensitivity');
        params_to_sweep = {'n', n_range; ctx.f_param, [0.2, 0.8]; 'level_of_chaos', [0.25, 1.75]};
        params_to_sweep = [params_to_sweep; mu_block_from_preset(ctx.preset_defaults)];
        for p = 1:size(params_to_sweep, 1)
            param = params_to_sweep{p, 1};
            psa = ParamSpaceAnalysis2('n_levels', ctx.n_levels, 'batch_size', 25, ...
                'note', sprintf('sensitivity_%s', param), 'randomize_order', false, 'verbose', ctx.verbose);
            psa.folder_prefix  = '1D_sensitivity';
            psa.model_class    = ctx.model_class;
            psa.integer_params = ctx.integer_params;
            psa.model_defaults = ctx.model_defaults;
            psa.output_dir     = ctx.output_dir;
            psa.set_conditions(ctx.conditions);
            psa.add_grid_parameter(param, params_to_sweep{p, 2});
            psa.add_grid_levels('reps', 1:ctx.n_reps);
            S(end + 1) = entry(param, psa, ctx, ''); %#ok<AGROW>
        end

    case 'tau'
        ctx = context('tau_sensitivity', cfg, run_dir, verbose, plan, 'tau');
        cond_names = cellfun(@(c) c.name, ctx.conditions, 'UniformOutput', false);
        full_names = full_adaptation_conditions(ctx.conditions);
        [~, idx]   = ismember(full_names, cond_names);
        condition  = ctx.conditions(idx);
        for k = 2:numel(condition)
            if ~isequal(condition{k}.tau_a, condition{1}.tau_a)
                error('rust_sweeps_setup:LadderMismatch', ['The fully-adapted conditions %s and %s carry different ' ...
                    'SFA ladders; one tau sweep cannot vary both.'], full_names{1}, full_names{k});
            end
        end
        same_ladder = iscell(condition{1}.tau_a) && numel(condition{1}.tau_a) >= 2 && ~isempty(condition{1}.tau_a{1}) && ...
            all(cellfun(@(r) isequal(reshape(r, 1, []), reshape(condition{1}.tau_a{1}, 1, [])), condition{1}.tau_a));
        if ~same_ladder
            error('rust_sweeps_setup:TauAxis', ['The tau sweep of a condition whose cell types have different SFA ' ...
                'ladders (the axis tau_a_E) is not ported to the crate.']);
        end
        tau_axis = 'tau_a_EI';
        n_elements = numel(condition{1}.tau_a{1});
        psa = ParamSpaceAnalysis2('n_levels', ctx.n_levels, 'batch_size', 25, ...
            'note', sprintf('tau_timescales_%s_max', tau_axis), 'randomize_order', false, 'verbose', ctx.verbose);
        psa.folder_prefix  = 'tau_sensitivity';
        psa.model_class    = ctx.model_class;
        psa.integer_params = ctx.integer_params;
        psa.model_defaults = ctx.model_defaults;
        psa.output_dir     = ctx.output_dir;
        psa.set_conditions(condition);
        psa.add_vector_parameter(tau_axis, 'vary_element', 'last', 'fixed_value', 0.25, 'vary_range', [1, 30], ...
            'n_elements', n_elements, 'spacing', 'log', 'level_spacing', 'linear');
        psa.add_grid_levels('reps', 1:ctx.n_reps);
        S = entry('tau', psa, ctx, '');

    case 'param_space'
        ctx = context('param_space', cfg, run_dir, verbose, plan, 'param_space');
        psa = ParamSpaceAnalysis2('n_levels', ctx.n_levels, 'batch_size', 25, 'note', '', 'verbose', ctx.verbose);
        psa.model_class    = ctx.model_class;
        psa.integer_params = ctx.integer_params;
        psa.model_defaults = ctx.model_defaults;
        psa.output_dir     = ctx.output_dir;
        psa.add_grid_parameter('n',              n_range);
        psa.add_grid_parameter(ctx.f_param,      [0.2, 0.8]);
        psa.add_grid_parameter('level_of_chaos', [0.25, 1.75]);
        mu_ranges = mu_block_from_preset(ctx.preset_defaults);
        for b = 1:size(mu_ranges, 1)
            psa.add_grid_parameter(mu_ranges{b, 1}, mu_ranges{b, 2});
        end
        n_target = ctx.cfg.n_grid_points;
        n_full   = ctx.n_levels ^ numel(psa.grid_params);
        psa.subset_fraction = min(1, n_target / n_full);
        if ~isempty(ctx.param_space_seed)
            psa.sample_seed = ctx.param_space_seed;
        end
        psa.set_conditions(ctx.conditions);
        S = entry('param_space', psa, ctx, '');

    case 'uncoupled_reference'
        stage_plan = uncoupled_reference_stage_plan(cfg);
        ctx = stage_plan.ctx;
        psa = ParamSpaceAnalysis2('n_levels', numel(stage_plan.gains), 'batch_size', 25, 'note', '', ...
            'randomize_order', false, 'verbose', verbose);
        psa.folder_prefix  = 'uncoupled_reference';
        psa.model_class    = ctx.model_class;
        psa.integer_params = ctx.integer_params;
        psa.model_defaults = ctx.model_defaults;
        psa.output_dir     = fullfile(run_dir, stage_plan.folder);
        psa.set_conditions(ctx.conditions);
        psa.add_grid_levels('level_of_chaos', stage_plan.gains);
        psa.add_grid_levels('reps', 1:stage_plan.n_reps);
        ctx.stage_plan = stage_plan;
        S = entry('sweep', psa, ctx, stage_plan.folder);
end
if ~strcmp(S(1).ctx.model_class, 'SRNNCellTypePairs')
    error('rust_sweeps_setup:ModelClass', 'The crate runs SRNNCellTypePairs presets; this one is written for %s.', ...
        S(1).ctx.model_class);
end
end

%% ------------------------------------------------------------------------
function e = entry(name, psa, ctx, below)
% The dated folder's name without its date, as run() forms it
% (ParamSpaceAnalysis2.run: <folder_prefix>[_<note>]_nLevs_<n_levels>_<date>).
if ~isempty(psa.note)
    stem = sprintf('%s_%s_nLevs_%d_', psa.folder_prefix, psa.note, psa.n_levels);
else
    stem = sprintf('%s_nLevs_%d_', psa.folder_prefix, psa.n_levels);
end
pattern = [stem '*'];
if ~isempty(below); pattern = [below '/' pattern]; end
e = struct('name', name, 'psa', psa, 'ctx', ctx, 'pattern', pattern);
end

function ctx = context(analysis, cfg, run_dir, verbose, plan, part)
% The run context of one sweep as run_all_analyses resolves it for the
% bundle (run_all_paper_analyses passes these of cfg), with the plan's
% sizes and model settings written over it.
args = {'preset_name', cfg.preset_name, 'run_mode', cfg.run_mode, 'output_dir', run_dir, 'save_figs', false, ...
    'verbose', verbose, 'conditions', bundle_run_conditions(cfg)};
if isfield(cfg, 'fs') && ~isempty(cfg.fs); args = [args, {'fs', cfg.fs}]; end
if isfield(cfg, 'ode_solver') && ~isempty(cfg.ode_solver); args = [args, {'ode_solver', cfg.ode_solver}]; end
if strcmp(analysis, 'param_space') && isfield(cfg, 'param_space_seed')
    args = [args, {'param_space_seed', cfg.param_space_seed}];
end
args = [args, stage_tau_d_args(bundle_tau_d_spread(cfg, 'sweeps'), 'rust_sweeps_setup')];   % {} when off
ctx = resolve_run_context(analysis, args{:});
if isfield(plan, 'model')
    names = fieldnames(plan.model);
    for k = 1:numel(names)
        v = plan.model.(names{k});
        if isnumeric(v) && isvector(v); v = reshape(double(v), 1, []); end
        ctx.model_defaults.(names{k}) = v;
    end
end
if ~isfield(plan, part); return; end
sizes = plan.(part);
if isfield(sizes, 'n_levels'); ctx.n_levels = double(sizes.n_levels); end
if isfield(sizes, 'n_reps'); ctx.n_reps = double(sizes.n_reps); end
if isfield(sizes, 'n_grid_points'); ctx.cfg.n_grid_points = double(sizes.n_grid_points); end
if isfield(sizes, 'T_range'); ctx.model_defaults.T_range = sizes.T_range; end
if isfield(sizes, 'lya_T_interval')
    if isempty(sizes.lya_T_interval)
        if isfield(ctx.model_defaults, 'lya_T_interval')
            ctx.model_defaults = rmfield(ctx.model_defaults, 'lya_T_interval');
        end
    else
        ctx.model_defaults.lya_T_interval = sizes.lya_T_interval;
    end
end
end
