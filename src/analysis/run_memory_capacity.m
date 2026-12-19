function mat_file = run_memory_capacity(opts)
% RUN_MEMORY_CAPACITY Paired-trial memory-capacity experiment across regimes.
%
%   mat_file = RUN_MEMORY_CAPACITY()
%   mat_file = RUN_MEMORY_CAPACITY('run_mode', 'fast')
%   mat_file = RUN_MEMORY_CAPACITY('run_mode', 'production', 'output_dir', d)
%
% Compares the preset's adaptation regimes -- however many it states -- on
% their ability to reconstruct a delayed input from a linear readout, and
% returns the path of the saved <run_tag>_results.mat.
%
% FAIRNESS. Within a trial every condition shares the same (W, W_in, u(t)) --
% same seeds, and only the adaptation counts differ -- so the comparison is
% paired. verify_shared_build asserts that invariant once, structurally, on the
% first seed pair. Trials differ only by seed, so parfor is order-independent.
%
% TWO KNOBS, KEPT APART, exactly as the sweep pipeline does it:
%   preset_name  WHICH NETWORK. srnn_param_preset('mc_pairs_dualStd') by default.
%   run_mode     HOW MUCH COMPUTE: trials, training/test duration, delay
%                horizon, bootstrap/permutation counts, and fs. See the table
%                in mc_run_config below.
%
% The MC protocol settings live in run_mode rather than in the preset because
% they size the EXPERIMENT, not the network -- which is what lets a 'fast' and a
% 'production' run be the same network measured with different effort.
%
% WAS A SCRIPT (looped_memory_capacity.m) with a 60-line config block, no
% arguments, and no way to be called from a master script.
%
% SRNNCellTypePairs ONLY, since 2026-09-02: SRNN_ESN_reservoir was re-parented
% off SRNNModel2, so memory capacity is no longer the one part of the paper on a
% different model class.
%
% A DENDRITIC TIME CONSTANT PER NEURON (opts.tau_d_spread, the bundle's
% cfg.tau_d_spread; off by default). Item 14 of
% docs/TAU_D_SPREAD_DEFINITIONS.md (FractionalReservoirRust), decided by
% Tom on 2026-12-18: the reservoir's hold time, input cutoff and release
% filter read the nominal tau_d and its noise is per neuron
% (SRNN_ESN_reservoir.build_stimulus). Every trial's network is built with
% the spread, drawn from its network seed, so the conditions of a trial
% share the values (checked with the rest of the shared build) and the
% comparison stays paired. Saved in addition, only with the option:
% results_all.settings.tau_d_spread and results_all.tau_d_vector, the
% realized values, n x n_trials (column k: trial k). settings.tau_d is the
% nominal value.
%
% See also: SRNN_ESN_reservoir, plot_memory_capacity, replot_memory_capacity,
%           srnn_param_preset, verify_shared_build

arguments
    opts.preset_name            (1,:) char    = 'mc_pairs_dualStd'
    opts.run_mode               (1,:) char    = 'production'
    opts.output_dir             (1,:) char    = ''
    opts.save_figs              (1,1) logical = true
    opts.verbose                   = 'minimal'   % 'verbose' | 'minimal' | 'near-none' (or a logical); see verbose_level
    opts.store_internal_results (1,1) logical = false
    % Integrator override. Empty means "decide from the preset": a deterministic
    % scheme at sigma_u_noise = 0, the stochastic one above it, the same rule
    % analysis_run_config applies to the sweeps. Name one explicitly to force it
    % -- 'sra1' at sigma = 0 is legal (sde_fixed_step treats an absent noise
    % tensor as zero) and is how an MC run is made to use the same integrator as
    % the rest of the analyses even with noise off.
    opts.ode_solver             (1,:) char    = ''
    % Parallel trials at once. 0 = from the client's available RAM at about
    % 16 GB per trial (2026-09-16: the medium run's 15 trials on 14 workers
    % ran out of memory -- each trial unpacks the full 760-s state series of
    % the n = 500 network, ~5 GB of states plus their per-variable copies;
    % fast's 5 trials had fitted). The cap is the parfor's M argument.
    opts.max_workers            (1,1) double  = 0
    % true: every trial takes SRNN_ESN_reservoir.run_memory_capacity_lean,
    % which integrates segment by segment and holds no state trajectory and
    % no n x T input table. The R^2 curves, capacities and horizons are the
    % same bits (fixed-step integrator; test_mc_lean_path), the statistics
    % therefore too, and a trial holds about 0.1 GB instead of about 16 GB,
    % so max_workers = 0 then allows the whole pool. Default false: the
    % existing path, unchanged. With store_internal_results the internal
    % struct has the lean path's fields (no state series).
    opts.lean                   (1,1) logical = false
    % The preset's conditions to simulate, by name (preset_with_conditions);
    % empty = every condition the preset states, as before (FD-030).
    opts.conditions                           = {}
    % Integration rate; 0 or [] -> mc_protocol's 200 Hz (stage_fs). The
    % paper bundles pass their cfg.fs, 500 Hz (Tom, 2026-11-17: every paper
    % simulation at SRA1 and 500 Hz). Use 'lean' with it: the full path
    % holds the 760-s state series, 2.5x larger at 500 Hz than at 200.
    opts.fs                                   = 0
    % Per-neuron spread of the dendritic time constant (the bundle's
    % cfg.tau_d_spread, stage_tau_d_args); [] or 0 = off, and the run and
    % its file are what they were, to the bit.
    opts.tau_d_spread                         = []
end

setup_paths();
% Figures this stage draws are created INVISIBLE (TR, 2026-09-14): a new figure
% window raises itself and takes keyboard and mouse focus, and a sweep draws
% many. They still save; with_graphics_defaults restores the root default when
% the guard goes out of scope.
fig_guard = with_graphics_defaults('DefaultFigureVisible', 'off'); %#ok<NASGU>

%% Resolve the two knobs
[preset, model_class, conditions] = preset_with_conditions(opts.preset_name, opts.conditions);
if ~strcmp(model_class, 'SRNNCellTypePairs')
    error('run_memory_capacity:BadModelClass', ...
        ['Preset ''%s'' is written for %s, but SRNN_ESN_reservoir now ' ...
        'subclasses SRNNCellTypePairs and cannot take its parameters.'], ...
        opts.preset_name, model_class);
end
cfg = mc_run_config(opts.run_mode, preset, opts.ode_solver);
cfg.fs = stage_fs(opts.fs, cfg.fs, 'run_memory_capacity');   % the bundle's rate replaces mc_protocol's

fs = cfg.fs;
T_wash  = round(cfg.T_wash_sec  * fs);
T_train = round(cfg.T_train_sec * fs);
T_test  = round(cfg.T_test_sec  * fs);
d_max   = round(cfg.d_max_sec   * fs);

vprintf(opts.verbose, 'minimal', '[memory_capacity] preset=%s  run_mode=%s\n', opts.preset_name, opts.run_mode);
vprintf(opts.verbose, 'verbose', '[memory_capacity] trials=%d  fs=%d  T_train=%gs  T_test=%gs  d_max=%gs\n', ...
    cfg.n_trials, fs, cfg.T_train_sec, cfg.T_test_sec, cfg.d_max_sec);

%% Output directory
project_root = fileparts(which('setup_paths'));
if isempty(opts.output_dir)
    out_dir = fullfile(project_root, 'data', 'memory_capacity');
else
    out_dir = fullfile(opts.output_dir, 'memory_capacity');
end
if ~exist(out_dir, 'dir'); mkdir(out_dir); end

timestamp = datestr(now, 'yyyymmdd_HHMMSS'); %#ok<TNOW1,DATST>
run_tag = sprintf('MC_%s_%s_trials%d', cfg.input_type, timestamp, cfg.n_trials);

%% Conditions
% From the preset, which states its conditions itself, rather than hardcoded here.
% They used to be four literal {'n_a_E', 0, 'n_b_E', 0} pairs, which was a
% second definition of the four regimes and could drift from the sweeps'.
%
% Names are now the project's snake_case KEYS (no_adaptation, sfa_only,
% std_only, sfa_and_std), not the MC figure's old display strings
% ('Baseline', 'SFA', ...). The keys are what gets saved, so an MC run
% directory names its conditions the same way every other run does;
% srnn_condition_titles supplies the display text at plot time.
condition_names = cellfun(@(c) c.name, conditions, 'UniformOutput', false);
condition_args  = cellfun(@(c) namevalue(rmfield(c, 'name')), conditions, ...
    'UniformOutput', false);
n_cond = numel(condition_names);

%% Base args: preset (the network) + protocol (the experiment)
% Nothing is stripped from the preset here. On SRNNModel2 tau_a_E had to be
% removed, because n_a_E was the settable property and tau_a_E auto-filled from
% it, so passing both would fight. SRNNCellTypePairs inverts that -- tau_a IS
% the property and n_a is Dependent on it, read-only -- so the conditions carry
% tau_a directly and there is nothing to strip.
base_args_template = [ ...
    namevalue(preset), ...
    {'fs',             fs, ...
    'ode_solver',     cfg.ode_solver, ...
    'input_type',     cfg.input_type, ...
    'u_f_cutoff',     cfg.u_f_cutoff, ...
    'u_alpha',        cfg.u_alpha, ...
    'T_hold',         cfg.T_hold, ...
    'T_wash',         T_wash, ...
    'T_train',        T_train, ...
    'T_test',         T_test, ...
    'd_max',          d_max}];
% The per-neuron spread, appended only when on ({} otherwise).
tau_d_args = stage_tau_d_args(opts.tau_d_spread, 'run_memory_capacity');
base_args_template = [base_args_template, tau_d_args];

%% Delay grid + preallocation
% Sized up front so R2_trials is fully allocated before the parfor (a sliced
% output cannot be lazily grown). mc_delay_axis is the hold-unit delay grid
% the reservoir scores, shared with run_mc_gain_sweep.
[delay_s, hold_len] = mc_delay_axis(cfg);
d_max_eff = numel(delay_s);

n_trials  = cfg.n_trials;
MC_trials = nan(n_trials, n_cond);
H_trials  = nan(n_trials, n_cond);
R2_trials = nan(n_trials, n_cond, d_max_eff);
tau_d_trials = cell(1, n_trials);   % the realized per-neuron tau_d of each trial (empty without the option)

seed_net  = cfg.seed_net_base  + (1:n_trials);
seed_stim = cfg.seed_stim_base + (1:n_trials);

internal_results = cell(n_trials, n_cond);
store_internal   = opts.store_internal_results;
readout_signal   = cfg.readout_signal;
R2_thresh        = cfg.R2_threshold_for_horizon;

%% One-time fairness check
vprintf(opts.verbose, 'verbose', '\nVerifying shared build (fairness check, trial 1)...\n');
chk_args = [{'rng_seeds', [seed_net(1), seed_stim(1)]}, base_args_template];
esn_chk = cell(1, n_cond);
for i = 1:n_cond
    esn_chk{i} = SRNN_ESN_reservoir(chk_args{:}, condition_args{i}{:});
    esn_chk{i}.build();
end
% tau_a and synapse_config are exactly what the conditions vary, so they are
% EXPECTED to differ; everything else -- the network, the input weights, the
% stimulus -- must be shared, which is what makes the trials paired.
shared_protected = {'W','W_in','u_scalar','u_ex','t_ex'};
if ~isempty(tau_d_args); shared_protected{end + 1} = 'tau_d_vector'; end   % one draw per network
verify_shared_build(esn_chk, {'tau_a','synapse_config'}, shared_protected);
clear esn_chk chk_args;

%% Main loop: paired trials
vprintf(opts.verbose, 'verbose', '\n==== Running %d paired trials (%s input) ====\n', n_trials, cfg.input_type);

max_workers = opts.max_workers;
if max_workers <= 0
    % GB a trial holds. Existing path: about 16 (see max_workers above).
    % Lean path: 0.5 allowed. Measured at n = 500 over 760 s (2026-11-13):
    % MATLAB's memory grew by 0.04 GB across a run and the process's peak
    % working set did not rise; the arrays it holds (the n x 2533 readout
    % matrix, one 600-sample segment of states with its unpacked copies,
    % the scoring's training matrix) sum to about 0.1 GB.
    if opts.lean
        max_workers = mc_workers_from_memory(0.5);
    else
        max_workers = mc_workers_from_memory(16);
    end
end
lean = opts.lean;
vprintf(opts.verbose, 'minimal', '[memory_capacity] %d trials, at most %d in parallel\n', n_trials, max_workers);

parfor (k = 1:n_trials, max_workers)
    vprintf(opts.verbose, 'minimal', '  trial %d/%d (net %d, stim %d)\n', ...
        k, n_trials, seed_net(k), seed_stim(k));

    base_args = [{'rng_seeds', [seed_net(k), seed_stim(k)]}, base_args_template];

    mc_row  = nan(1, n_cond);
    h_row   = nan(1, n_cond);
    r2_row  = nan(n_cond, d_max_eff);
    int_row = cell(1, n_cond);
    tau_d_k = [];

    for i = 1:n_cond
        if lean
            esn_i = SRNN_ESN_reservoir(base_args{:}, condition_args{i}{:}, 'lean_input', true);
            esn_i.build();
            [mc_i, r2_i, res_i] = esn_i.run_memory_capacity_lean( ...
                'verbose', verbose_level(opts.verbose) >= 2, ...
                'readout_signal', readout_signal);
        else
            esn_i = SRNN_ESN_reservoir(base_args{:}, condition_args{i}{:});
            esn_i.build();
            [mc_i, r2_i, res_i] = esn_i.run_memory_capacity( ...
                'store_timeseries', false, 'verbose', verbose_level(opts.verbose) >= 2, ...
                'readout_signal', readout_signal);
        end
        r2_i = r2_i(:)';
        if numel(r2_i) ~= d_max_eff
            error('Trial %d condition %s: expected %d delays, got %d', ...
                k, condition_names{i}, d_max_eff, numel(r2_i));
        end
        mc_row(i)   = mc_i;
        r2_row(i,:) = r2_i;

        idx = find(r2_i > R2_thresh, 1, 'last');
        if isempty(idx); h_row(i) = 0; else; h_row(i) = delay_s(idx); end

        if store_internal; int_row{i} = res_i; end
        if i == 1; tau_d_k = esn_i.tau_d_vector; end
        esn_i = []; %#ok<NASGU>  release before building the next condition
    end

    MC_trials(k,:)        = mc_row;
    H_trials(k,:)         = h_row;
    R2_trials(k,:,:)      = reshape(r2_row, [1, n_cond, d_max_eff]);
    internal_results(k,:) = int_row;
    tau_d_trials{k}       = tau_d_k;
end

vprintf(opts.verbose, 'verbose', '\n==== Done. Computing summary + figures... ====\n');

%% Summary statistics
MC_mean = mean(MC_trials, 1, 'omitnan');
MC_sem  = std(MC_trials, 0, 1, 'omitnan') / sqrt(n_trials);
H_mean  = mean(H_trials, 1, 'omitnan');
H_sem   = std(H_trials, 0, 1, 'omitnan') / sqrt(n_trials);

MC_ci = bootstrap_mean_ci(MC_trials, cfg.n_boot, 0.05);
H_ci  = bootstrap_mean_ci(H_trials,  cfg.n_boot, 0.05);

R2_mean = squeeze(mean(R2_trials, 1, 'omitnan'));            % [cond x d]
R2_ci   = bootstrap_mean_ci_3d(R2_trials, cfg.n_boot, 0.05); % lo/hi [cond x d]

%% Paired statistical tests (total MC)
% Every pair of conditions, however many the preset has. This was a literal
% four-condition matrix with mechanism labels ('Baseline vs SFA', ...), which
% indexed past the end on a three-condition preset -- the first time memory
% capacity was pointed at the paper's own network (2026-09-09) it died here --
% and whose labels had been wrong since the regime rename regardless. For four
% conditions nchoosek gives the same six pairs in the same order, so existing
% runs are unchanged except that each pair is now named by its conditions.
pairs = nchoosek(1:n_cond, 2);
pair_labels = arrayfun(@(p) sprintf('%s vs %s', ...
    condition_names{pairs(p,1)}, condition_names{pairs(p,2)}), ...
    1:size(pairs,1), 'UniformOutput', false);
stats = struct();
for p = 1:size(pairs,1)
    x = MC_trials(:, pairs(p,1));
    y = MC_trials(:, pairs(p,2));
    [pval, diff_mean, n_patterns, is_exact] = paired_signflip_permutation_pvalue( ...
        x, y, cfg.n_perm_max, cfg.perm_exact_max_N);
    stats(p).pair       = pair_labels{p};
    stats(p).mean_diff  = diff_mean;
    stats(p).p_perm     = pval;
    stats(p).n_patterns = n_patterns;   % sign patterns evaluated
    stats(p).exact      = is_exact;     % true: all 2^N enumerated, p is exact
    stats(p).cohens_dz  = paired_cohens_dz(x, y);
end

%% Assemble and save
% The settings struct is what plot_memory_capacity, plot_memory_capacity_combined
% and the figure READMEs read, and what makes a saved run self-describing. Every
% value below is taken from what ACTUALLY RAN. The old script hardcoded three of
% them and two were wrong: it recorded std_zero_floor = true when base_args set
% false, and ode_solver = 'ode_rk4' (a handle-era name) when the property was
% 'rk4'. It also stored the activation as a func2str'd handle; the nonlinearity
% is named data now, so the name is the honest record.
probe = SRNN_ESN_reservoir(base_args_template{:});

results_all = struct();
results_all.run_tag   = run_tag;
results_all.timestamp = timestamp;

s = struct();
s.preset_name = opts.preset_name;
s.run_mode    = opts.run_mode;
s.model_class = 'SRNN_ESN_reservoir';
s.n = probe.n;  s.f = probe.f;  s.fs = probe.fs;
s.level_of_chaos = probe.level_of_chaos;
s.tau_d = probe.tau_d;
s.S_c = probe.S_c;  s.S_a = probe.S_a;
s.activation = probe.activation;
s.std_zero_floor = probe.std_zero_floor;
s.ode_solver = probe.ode_solver;
s.sigma_u_noise = probe.sigma_u_noise;
% Per-cell-type now, not the E/I scalars: c is a 1 x C row, cell_type_names
% says what its entries mean, and the STD time constants live per ROUTE inside
% synapse_config rather than as tau_b_E_rec/tau_b_E_rel.
s.cell_type_names = probe.cell_type_names;
s.c = probe.c;
s.tau_a = probe.tau_a;
s.synapse_config = probe.synapse_config;
s.T_wash = T_wash;  s.T_train = T_train;  s.T_test = T_test;
s.T_wash_sec = cfg.T_wash_sec;  s.T_train_sec = cfg.T_train_sec;
s.T_test_sec = cfg.T_test_sec;
s.d_max = d_max;  s.d_max_sec = cfg.d_max_sec;
s.d_max_eff = d_max_eff;      % delays actually scored (hold units)
s.delay_s = delay_s;          % delay axis (seconds)
s.input_type = cfg.input_type;
s.T_hold = cfg.T_hold;  s.hold_len = hold_len;
s.u_f_cutoff = cfg.u_f_cutoff;  s.u_alpha = cfg.u_alpha;
s.readout_signal = readout_signal;
s.n_trials = n_trials;
s.R2_threshold_for_horizon = R2_thresh;
s.n_boot = cfg.n_boot;
s.n_perm_max = cfg.n_perm_max;  s.perm_exact_max_N = cfg.perm_exact_max_N;
s.seed_net_base = cfg.seed_net_base;  s.seed_stim_base = cfg.seed_stim_base;
% Recorded only when on, so a run on the existing path saves the settings
% it always has (a field added unconditionally would move the references).
if opts.lean; s.lean = true; end
if ~isempty(tau_d_args); s.tau_d_spread = tau_d_args{2}; end   % only with the option
results_all.settings = s;

results_all.conditions = condition_names;
results_all.seeds = table(seed_net(:), seed_stim(:), ...
    'VariableNames', {'seed_net','seed_stim'});
results_all.MC_trials = MC_trials;
results_all.H_trials  = H_trials;
results_all.R2_trials = R2_trials;
if ~isempty(tau_d_args)
    % Only with the option: column k is trial k's network (n x 1, network order).
    results_all.tau_d_vector = [tau_d_trials{:}];
end

results_all.summary = struct( ...
    'MC_mean', MC_mean, 'MC_sem', MC_sem, 'MC_ci95', MC_ci, ...
    'H_mean',  H_mean,  'H_sem',  H_sem,  'H_ci95',  H_ci, ...
    'R2_mean', R2_mean, 'R2_ci95', R2_ci, 'stats', stats);

if store_internal
    results_all.internal_results = internal_results;
end

mat_file = fullfile(out_dir, [run_tag '_results.mat']);
save(mat_file, 'results_all', '-v7.3');

% Compact CSV for total MC and horizon
T = array2table([MC_trials H_trials], 'VariableNames', ...
    [strcat('MC_', matlab.lang.makeValidName(condition_names)), ...
    strcat('H_',  matlab.lang.makeValidName(condition_names))]);
T.seed_net  = seed_net(:);
T.seed_stim = seed_stim(:);
T = movevars(T, {'seed_net','seed_stim'}, 'Before', 1);
writetable(T, fullfile(out_dir, [run_tag '_MC_Horizon.csv']));

write_summary_txt(fullfile(out_dir, [run_tag '_summary.txt']), run_tag, s, ...
    condition_names, MC_mean, MC_sem, MC_ci, H_mean, H_sem, H_ci, stats);

% Provenance (2026-09-14): a PNG without the commit, configuration, seeds
% and completed-trial count that produced it is not a completed result.
% capture_git_provenance writes git_provenance.txt (+ a patch when dirty)
% into out_dir; provenance.md next to the .mat gathers everything a reader
% needs in one place, from the same numbers the summary above used.
if verbose_level(opts.verbose) >= 2
    git_info = capture_git_provenance(out_dir, project_root);
else
    [~, git_info] = evalc('capture_git_provenance(out_dir, project_root)');
end
write_provenance_md(fullfile(out_dir, [run_tag '_provenance.md']), run_tag, s, git_info, ...
    condition_names, seed_net, seed_stim, MC_trials, H_trials, MC_mean, MC_ci, H_mean, H_ci, stats, ...
    mat_file, fullfile(out_dir, [run_tag '_MC_Horizon.csv']), fullfile(out_dir, [run_tag '_summary.txt']));

%% Plot
if opts.save_figs
    plot_memory_capacity(results_all, out_dir);
end

vprintf(opts.verbose, 'minimal', '[memory_capacity] saved %s\n', mat_file);
end

%% ======================================================================
%  RUN-MODE TABLE
%  ======================================================================
function cfg = mc_run_config(run_mode, preset_defaults, ode_solver_override)
% Cost/fidelity settings for one MC run. The analogue of analysis_run_config,
% kept separate because the MC protocol has no n_levels/n_reps and its cost is
% driven by trials x training duration rather than by a grid.
%
% Trials buy statistical power on the paired tests; T_train buys a well-posed
% readout (N_train = T_train_sec/T_hold hold-samples must exceed n features);
% d_max_sec sets how far the horizon can reach.
%
% preset_defaults is read ONLY to choose the integrator -- see select_solver
% below. It is the same third-argument arrangement analysis_run_config uses, and
% for the same reason: sigma_u_noise lives in the preset while the integrator is
% a run-mode setting, so the one place they meet has to see both.
if nargin < 2; preset_defaults = struct(); end
if nargin < 3; ode_solver_override = ''; end
% THE MODES DIFFER IN n_trials AND NOTHING ELSE (TR, 2026-09-09). Trials are
% what buy statistical power, and they are the cost: one trial is one full
% simulation per condition. Everything else -- the durations, the delay
% horizon, the resampling counts -- is the same in every mode, because none of
% it is worth trading away:
%
%   T_train_sec  decides whether MC means anything at all. The ridge readout is
%                fit on N_train = T_train_sec / T_hold hold-samples and needs
%                more of them than it has features, which is the preset's n --
%                300 for mc_pairs_dualStd, 500 for the paper's celltype_pairs
%                presets. 600 s gives 2000, well posed for both. It used to be
%                60 s at 'fast' (200 samples: UNDER-DETERMINED for every
%                preset) and 300 s at 'medium' (1000: only 2x n = 500).
%   d_max_sec    caps the horizon that can be measured. Observed STD horizons
%                are 5.5-5.7 s, so the old 5 s at 'fast' CLIPPED them; 15 s
%                everywhere costs only a few more delays scored.
%   n_boot, n_perm  are resampling of the n_trials numbers already in hand --
%                milliseconds at any value -- so they are protocol constants
%                below, not knobs. See with_protocol_constants.
%
% What n_trials cannot be rescued from: the sign-flip test has 2^n outcomes,
% so at 5 trials the smallest two-sided p is 2/32 = 0.0625 and NOTHING can
% reach 0.05 at 'fast'. That is a property of five trials, stated honestly by
% the exact enumeration in paired_signflip_permutation_pvalue rather than
% blurred by random draws.
cfg = struct();
switch run_mode
    case 'essential'
        % THREE TRIALS (Tom, 2026-11-12): enough for a rough interval on a
        % first look, and nothing else is cut. The durations below are the
        % same in every mode and stay so here: with a shorter training
        % window the readout has fewer hold-samples than features and memory
        % capacity is under-determined. With 3 trials the sign-flip test has
        % 2^3 = 8 outcomes, so the smallest two-sided p is 2/8 = 0.25 and no
        % paired test can reach significance; the bootstrap interval is over
        % three numbers. It shows where the conditions sit, no more.
        cfg.n_trials = 3;
    case 'fast'
        cfg.n_trials = 5;      % plumbing check; p cannot go below 0.0625
    case {'fastmedium', 'medium', 'medium2'}
        % 'fastmedium' takes medium's 15 trials (Tom, 2026-11-14): fast's 5
        % lean trials ran as one round of 7.4 min (mu7chain_AC, 2026-11-13),
        % so 15 on 12 workers are two rounds, about 15 min.
        % medium2 runs at medium effort here. It differs from medium only in
        % SWEEP dimensions -- more grid levels, fewer reps, a finer fs for the
        % stochastic integrator -- and memory capacity has no grid and no reps.
        % Collapsing is what run_dc_lle_analysis already does, and is honest:
        % there is nothing for the extra fidelity to buy.
        cfg.n_trials = 15;
    case 'production'
        cfg.n_trials = 30;      % the paper's setting
    otherwise
        % Every name in run_mode_names() must be handled above; test_run_modes
        % asserts it. Reaching here means a mode was added to the sweeps and this
        % table was not taught about it -- which is how a 'fast2' run lost this
        % stage entirely, after the sweeps had already completed.
        error('run_memory_capacity:badMode', ...
            'Unknown run_mode ''%s'' (expected %s).', ...
            run_mode, strjoin(run_mode_names(), ', '));
end

% The experiment, identical in every mode: durations, fs, the input, the
% readout signal, the horizon threshold and the seed bases. They are
% mc_protocol's (src/analysis), the one place they are written, shared with
% run_mc_gain_sweep.
cfg = mc_protocol(cfg);

cfg = with_protocol_constants(cfg);
cfg.ode_solver = select_solver(cfg, preset_defaults, ode_solver_override);
end

function solver = select_solver(cfg, preset_defaults, override)
% Pick the integrator, mirroring analysis_run_config's rule.
%
% This used to be a hardcoded cfg.ode_solver = 'rk4', which meant a preset with
% sigma_u_noise > 0 could not run MC at all: the model rejects a deterministic
% scheme above sigma = 0, so the run died at the first build.
%
% Auto (override empty): the deterministic scheme at sigma = 0, the stochastic
% one above it. Explicit: whatever is named, still validated against sigma.
%
% WHY AN OVERRIDE AND NOT JUST AUTO-SELECTION. 'sra1' is legal at sigma = 0 --
% sde_fixed_step reads has_noise = ~isempty(noise) && noise.sigma ~= 0, so with
% no noise tensor it runs as a deterministic two-stage scheme -- and naming it
% is how an MC run uses the SAME integrator as the sweeps even with noise off.
% Auto-selection alone cannot express that, because at sigma = 0 it has no
% reason to prefer sra1 over rk4.
if ~isempty(override)
    solver = override;
else
    is_stochastic = isstruct(preset_defaults) && ...
        isfield(preset_defaults, 'sigma_u_noise') && ...
        any(preset_defaults.sigma_u_noise(:) > 0);
    if is_stochastic
        solver = cfg.sde_solver;
    else
        solver = cfg.det_solver;
    end
end

% Fail here rather than at the first build, and through the check both model
% classes and ParamSpaceAnalysis2's pre-flight already share.
sigma = 0;
if isstruct(preset_defaults) && isfield(preset_defaults, 'sigma_u_noise')
    sigma = preset_defaults.sigma_u_noise;
end
check_noise_settings(sigma, solver, 'run_memory_capacity');
end

function cfg = with_protocol_constants(cfg)
% The constants of THIS stage's statistics and integrator choice -- identical
% in every mode, so they are not knobs. (The task itself is mc_protocol's.)
% Resampling counts. Both are Monte Carlo over the n_trials numbers already in
% hand and cost milliseconds, so there is no reason for a mode to skimp.
%
% n_boot is NOT tied to n_trials: the draws needed to pin down a 2.5% tail are
% a property of the quantile, not of N, and ~2000 is right at any N. (With 5
% trials there are only 126 distinct resamples, so most draws repeat -- harmless.
% Too FEW draws is what hurts: at 200 the CI edges wander between reruns.)
%
% The permutation test IS tied to n_trials, through 2^N. When 2^N is at most
% 2^perm_exact_max_N, every sign pattern is enumerated and the p-value is exact
% and deterministic -- no rand, identical on every rerun. Above that, n_perm_max
% random patterns. At N = 20 the enumeration is 1M x 20 doubles (170 MB, 0.2 s);
% N = 22 would be 740 MB, which is why there is a cap.
cfg.n_boot           = 2000;
cfg.n_perm_max       = 10000;  % Monte Carlo draws when 2^N exceeds the cap
cfg.perm_exact_max_N = 20;     % enumerate exactly up to 2^20 patterns
% The two integrators this run mode would use, deterministic and stochastic.
% select_solver picks between them from the preset's sigma_u_noise, or takes an
% explicit override. Named here rather than chosen here so the choice sits in
% one place -- the same split analysis_run_config uses.
cfg.det_solver     = 'rk4';    % fixed-step; fast and adequate at sigma = 0
cfg.sde_solver     = 'sra1';   % Rossler SRA1: same cost as heun, strong order 1.5
end

%% ======================================================================
%  HELPERS
%  ======================================================================
function nv = namevalue(s)
f = fieldnames(s);
nv = cell(1, 2*numel(f));
for i = 1:numel(f); nv{2*i-1} = f{i}; nv{2*i} = s.(f{i}); end
end

function write_summary_txt(path, run_tag, s, condition_names, MC_mean, MC_sem, ...
    MC_ci, H_mean, H_sem, H_ci, stats)
fid = fopen(path, 'w');
cleanup = onCleanup(@() fclose(fid));   %#ok<*NASGU> closes fid on any exit path
fprintf(fid, 'Run: %s\n', run_tag);
fprintf(fid, 'Preset: %s | run_mode: %s\n', s.preset_name, s.run_mode);
fprintf(fid, 'Input: %s | n=%d | fs=%d Hz | trials=%d | d_max=%.2f s\n\n', ...
    s.input_type, s.n, s.fs, s.n_trials, s.d_max_sec);
fprintf(fid, 'Total MC (mean +/- SEM) and 95%% CI:\n');
for i = 1:numel(condition_names)
    fprintf(fid, '  %s: %.3f +/- %.3f | CI [%.3f, %.3f]\n', ...
        condition_names{i}, MC_mean(i), MC_sem(i), MC_ci.lo(i), MC_ci.hi(i));
end
fprintf(fid, '\nHorizon (R^2>%.2f) (mean +/- SEM) and 95%% CI:\n', ...
    s.R2_threshold_for_horizon);
for i = 1:numel(condition_names)
    fprintf(fid, '  %s: %.3f +/- %.3f s | CI [%.3f, %.3f]\n', ...
        condition_names{i}, H_mean(i), H_sem(i), H_ci.lo(i), H_ci.hi(i));
end
fprintf(fid, '\nPaired permutation tests (sign-flip) on Total MC:\n');
for p = 1:numel(stats)
    if stats(p).exact; how = 'exact'; else; how = 'Monte Carlo'; end
    fprintf(fid, '  %s: mean diff = %.3f | p_perm = %.4g (%s, %d patterns) | Cohen''s dz = %.3f\n', ...
        stats(p).pair, stats(p).mean_diff, stats(p).p_perm, how, stats(p).n_patterns, ...
        stats(p).cohens_dz);
end
end

function write_provenance_md(path, run_tag, s, git_info, condition_names, seed_net, seed_stim, ...
    MC_trials, H_trials, MC_mean, MC_ci, H_mean, H_ci, stats, mat_file, csv_file, summary_file)
% One markdown record per run: commit, configuration, seeds, completion,
% the summary statistics and the output paths. The numbers are the same
% locals the summary .txt was written from -- nothing is recomputed.
%
% COMPLETION. The parfor errors out on any failed trial (a trial that
% produced the wrong number of delays throws), so a saved run has either
% every trial or none; completed is counted from finite MC rows anyway, so
% a NaN that slipped through would show here as an incomplete trial.
fid = fopen(path, 'w');
cleanup = onCleanup(@() fclose(fid));
n_trials = size(MC_trials, 1);
complete = all(isfinite(MC_trials) & isfinite(H_trials), 2);
fprintf(fid, '# Memory capacity run %s\n\n', run_tag);
fprintf(fid, '## Source\n\n');
fprintf(fid, '- commit: `%s` (%s%s) on branch `%s`\n', git_info.commit, git_info.commit_short, ...
    ternary_txt(git_info.is_dirty, ', DIRTY working tree -- see working_changes.patch', ''), git_info.branch);
fprintf(fid, '- host: %s (%s), MATLAB %s\n', git_info.hostname, git_info.platform, version('-release'));
fprintf(fid, '- preset: `%s` (%s), run mode `%s`\n', s.preset_name, s.model_class, s.run_mode);
fprintf(fid, '- captured: %s\n\n', char(datetime('now')));
fprintf(fid, '## Protocol\n\n');
fprintf(fid, '- n = %d, fs = %d Hz, integrator `%s`, sigma_u_noise = %g\n', s.n, s.fs, s.ode_solver, s.sigma_u_noise);
fprintf(fid, '- input `%s`, T_hold = %g s (MC in hold units), T_wash = %g s, T_train = %g s, T_test = %g s, d_max = %g s (%d delays scored)\n', ...
    s.input_type, s.T_hold, s.T_wash_sec, s.T_train_sec, s.T_test_sec, s.d_max_sec, s.d_max_eff);
fprintf(fid, '- readout `%s`, horizon threshold R^2 > %.2f\n', s.readout_signal, s.R2_threshold_for_horizon);
fprintf(fid, '- bootstrap %d samples; sign-flip test exact up to N = %d, else %d Monte Carlo patterns\n', ...
    s.n_boot, s.perm_exact_max_N, s.n_perm_max);
fprintf(fid, '- seed bases: net %d, stim %d\n\n', s.seed_net_base, s.seed_stim_base);
fprintf(fid, '## Trials\n\n');
fprintf(fid, 'Attempted %d, completed %d, failed %d (a failed trial aborts the run; see the header of write_provenance_md).\n\n', ...
    n_trials, nnz(complete), nnz(~complete));
fprintf(fid, '| trial | seed_net | seed_stim | complete |%s\n', sprintf(' MC %s |', condition_names{:}));
fprintf(fid, '|---|---|---|---|%s\n', repmat('---|', 1, numel(condition_names)));
for k = 1:n_trials
    fprintf(fid, '| %d | %d | %d | %d |%s\n', k, seed_net(k), seed_stim(k), complete(k), ...
        sprintf(' %.3f |', MC_trials(k, :)));
end
fprintf(fid, '\n## Summary\n\n');
fprintf(fid, '| Condition | Total MC mean [95%% CI] | Horizon (s) mean [95%% CI] |\n|---|---|---|\n');
for i = 1:numel(condition_names)
    fprintf(fid, '| %s | %.3f [%.3f, %.3f] | %.3f [%.3f, %.3f] |\n', condition_names{i}, ...
        MC_mean(i), MC_ci.lo(i), MC_ci.hi(i), H_mean(i), H_ci.lo(i), H_ci.hi(i));
end
fprintf(fid, '\n| Pair | mean diff | p (sign-flip) | patterns | Cohen''s d_z |\n|---|---|---|---|---|\n');
for p = 1:numel(stats)
    fprintf(fid, '| %s | %+.3f | %.4g | %d%s | %.3f |\n', stats(p).pair, stats(p).mean_diff, stats(p).p_perm, ...
        stats(p).n_patterns, ternary_txt(stats(p).exact, ' (exact)', ' (Monte Carlo)'), stats(p).cohens_dz);
end
fprintf(fid, '\n## Outputs\n\n- `%s`\n- `%s`\n- `%s`\n- `%s`\n', mat_file, csv_file, summary_file, ...
    fullfile(fileparts(mat_file), 'git_provenance.txt'));
end

function v = ternary_txt(c, a, b)
if c; v = a; else; v = b; end
end

function ci = bootstrap_mean_ci(X, n_boot, alpha)

% X: [N x C]. Returns ci.lo, ci.hi per column (bootstrap CI of the mean).
[N, C] = size(X);
boot_means = nan(n_boot, C);
for b = 1:n_boot
    idx = randi(N, N, 1);
    boot_means(b,:) = mean(X(idx,:), 1, 'omitnan');
end
ci.lo = quantile(boot_means, alpha/2, 1);
ci.hi = quantile(boot_means, 1-alpha/2, 1);
end

function ci = bootstrap_mean_ci_3d(R2_trials, n_boot, alpha)
% R2_trials: [N x C x D]. Returns ci.lo/ci.hi as [C x D].
[N, C, D] = size(R2_trials);
boot_means = nan(n_boot, C, D);
for b = 1:n_boot
    idx = randi(N, N, 1);
    boot_means(b,:,:) = reshape(mean(R2_trials(idx,:,:), 1, 'omitnan'), [1, C, D]);
end
ci.lo = reshape(quantile(boot_means, alpha/2,   1), [C, D]);
ci.hi = reshape(quantile(boot_means, 1-alpha/2, 1), [C, D]);
end

function [pval, mean_diff, n_patterns, is_exact] = ...
        paired_signflip_permutation_pvalue(x, y, n_perm_max, exact_max_N)
% Paired permutation test via sign flips on the differences. H0: mean(x-y) = 0.
% Two-sided.
%
% EXACT when it can be. There are only 2^N sign patterns, so for N up to
% exact_max_N every one is enumerated and the p-value is exact and
% deterministic -- the same number on every rerun, with no rand involved.
% Before this it always drew n_perm random patterns, which at N = 5 meant 500
% draws from a space of 32 (mostly repeats) and at N = 15 a p-value that moved
% by +/-0.025 between reruns of the SAME data. Above the cap, Monte Carlo with
% n_perm_max draws, as before. The cap is memory: the pattern matrix is
% 2^N x N doubles, 170 MB at N = 20 and 740 MB at N = 22.
%
% The exact p includes the observed pattern itself (it is one of the 2^N), so
% the smallest possible value is 2/2^N two-sided -- 0.0625 at N = 5.
d = x(:) - y(:);
d = d(~isnan(d));
mean_diff = mean(d);
N = numel(d);
if N == 0; pval = NaN; n_patterns = 0; is_exact = false; return; end
if N <= exact_max_N
    n_patterns = 2^N;
    S = 2 * (dec2bin(0:n_patterns-1, N) - '0') - 1;    % every +/-1 pattern
    perm_stats = S * d / N;
    is_exact = true;
else
    n_patterns = n_perm_max;
    S = 2 * (rand(n_patterns, N) > 0.5) - 1;
    perm_stats = S * d / N;
    is_exact = false;
end
% A tolerance on the comparison, so the observed pattern and its mirror image
% always count: with exact arithmetic they tie |mean_diff| exactly, and a
% floating-point sum in a different order could otherwise drop one of them.
pval = mean(abs(perm_stats) >= abs(mean_diff) - 1e-12);
end

function dz = paired_cohens_dz(x, y)
% Cohen's dz for paired designs: mean(diff)/std(diff).
d = x(:) - y(:);
d = d(~isnan(d));
dz = mean(d) / std(d, 0);
end

%% ------------------------------------------------------------------------
function m = mc_workers_from_memory(gb_per_trial)
% How many MC trials fit side by side: available physical RAM over the
% per-trial footprint, at least 1, at most the session's pool size. The pool
% comes from pool_ensure: the one that is up, else the session's allocation,
% opened now. (With no pool up this used to read the DEFAULT profile's size,
% a pool the parfor below would then never have had.) With no pool to be had
% the trials run serially and this is 1. The `memory` function exists on
% Windows only; elsewhere the pool size is used unchanged.
pool = pool_ensure();
if isempty(pool)
    m = 1;
else
    m = pool.NumWorkers;
end
try
    [~, sys] = memory;
    avail_gb = sys.PhysicalMemory.Available / 2^30;
    m = max(1, min(m, floor(avail_gb / gb_per_trial)));
catch
    % not Windows: no cheap RAM query; keep the pool size
end
end
