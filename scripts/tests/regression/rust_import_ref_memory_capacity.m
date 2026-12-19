function mat_file = rust_import_ref_memory_capacity(out_root, opts)
%RUST_IMPORT_REF_MEMORY_CAPACITY run_memory_capacity's lines at a plan's sizes, for the Rust importer's reference.
%
%   mat_file = rust_import_ref_memory_capacity(out_root, 'preset_name', p, 'run_mode', m, ...
%       'conditions', c, 'ode_solver', s, 'lean', true, 'fs', 500, 'plan', settings)
%
% A FIXTURE HELPER of make_rust_import_reference (as make_preset_golden is
% a generator, not a test). run_memory_capacity takes no network size and
% no task length (its preset is the bundle's 500 neurons and mc_protocol's
% 760 s), so a tiny reference of the stage cannot come from calling it.
% These are ITS LINES, copied from src/analysis/run_memory_capacity.m with
% the plan's sizes laid in, and its .mat written as it writes it:
%   <out_root>/memory_capacity/MC_<input_type>_<yyyymmdd_HHMMSS>_trials<N>_results.mat
% one variable results_all, -v7.3, the same fields in the same order.
%
% COPIED, word for word unless said: the resolution of the preset and the
% conditions; mc_run_config's run-mode table (n_trials), with_protocol_constants
% and the bundle's fs; the blocks "Base args", "Delay grid +
% preallocation", "One-time fairness check", the parfor's body on the lean
% path (run here as a for loop in the client), "Summary statistics",
% "Paired statistical tests" and "Assemble and save" up to the save; the
% four local functions bootstrap_mean_ci, bootstrap_mean_ci_3d,
% paired_signflip_permutation_pvalue and paired_cohens_dz, at the end.
% With the option tau_d_spread (run_memory_capacity's, 2026-12-18) its
% lines for it are copied too: the argument appended to the base args, the
% shared draw checked, settings.tau_d_spread and tau_d_vector saved.
% NOT COPIED: the CSV, the summary text, the provenance files and the
% plots (no figure of the paper reads them), max_workers.
%
% WHAT THE PLAN CHANGES (plan, the plan file's settings; every knob is
% optional):
%   n_trials          in place of the run mode's
%   model_args        name-value overrides of the preset (the network's
%                     size and gain), after the preset in the base args,
%                     as run_mc_gain_sweep places its model_args
%   protocol          struct of mc_protocol fields (T_wash_sec,
%                     T_train_sec, T_test_sec, d_max_sec, fs, ...) in place
%                     of mc_protocol's and the bundle's fs
%   n_boot, n_perm_max, perm_exact_max_N   in place of
%                     with_protocol_constants'
%
% THE STREAM OF THE BOOTSTRAP. run_memory_capacity draws its bootstrap and
% its Monte Carlo sign patterns from the global stream, unseeded. On a
% parallel pool, as in the paper's run, the trials run on the workers and
% the client's stream stays where the fairness check's last build left it.
% Here the trials run in the client, so the stream is put back there after
% them: the pool's behavior, which the crate ports (its ISSUES FR-025).
%
% See also: run_memory_capacity, make_rust_import_reference, rust_import_ref_mc_example

arguments
    out_root (1,:) char
    opts.preset_name (1,:) char
    opts.run_mode (1,:) char
    opts.conditions = {}
    opts.ode_solver (1,:) char = ''
    opts.lean (1,1) logical = true
    opts.fs = 0
    opts.plan (1,1) struct = struct()
    opts.tau_d_spread = []          % run_memory_capacity's option of that name (the bundle's cfg.tau_d_spread)
end
if ~opts.lean
    error('rust_import_ref_memory_capacity:Lean', 'Only the lean path is copied (the bundle''s, cfg.mc_lean).');
end
plan = opts.plan;

%% Resolve the two knobs (run_memory_capacity)
[preset, model_class, conditions] = preset_with_conditions(opts.preset_name, opts.conditions);
if ~strcmp(model_class, 'SRNNCellTypePairs')
    error('rust_import_ref_memory_capacity:BadModelClass', 'Preset ''%s'' is written for %s.', opts.preset_name, model_class);
end
cfg = struct();
switch opts.run_mode                                       % mc_run_config's table
    case 'essential', cfg.n_trials = 3;
    case 'fast', cfg.n_trials = 5;
    case {'fastmedium', 'medium', 'medium2'}, cfg.n_trials = 15;
    case 'production', cfg.n_trials = 30;
    otherwise, error('rust_import_ref_memory_capacity:badMode', 'Unknown run_mode ''%s''.', opts.run_mode);
end
cfg = mc_protocol(cfg);
cfg.n_boot = 2000; cfg.n_perm_max = 10000; cfg.perm_exact_max_N = 20;   % with_protocol_constants
cfg.ode_solver = opts.ode_solver;
if isempty(cfg.ode_solver)
    error('rust_import_ref_memory_capacity:Solver', 'Name the integrator (the bundle''s mc_solver).');
end
cfg.fs = stage_fs(opts.fs, cfg.fs, 'run_memory_capacity');   % the bundle's rate replaces mc_protocol's
% The plan.
model_args = {};
if isfield(plan, 'model_args'); model_args = reshape(plan.model_args, 1, []); end
if isfield(plan, 'protocol')
    for f = reshape(fieldnames(plan.protocol), 1, [])
        if ~isfield(cfg, f{1}); error('rust_import_ref_memory_capacity:Protocol', 'mc_protocol has no field %s.', f{1}); end
        cfg.(f{1}) = plan.protocol.(f{1});
    end
end
for f = {'n_trials', 'n_boot', 'n_perm_max', 'perm_exact_max_N'}
    if isfield(plan, f{1}); cfg.(f{1}) = double(plan.(f{1})); end
end
unknown = setdiff(fieldnames(plan), {'n_trials', 'n_boot', 'n_perm_max', 'perm_exact_max_N', 'model_args', 'protocol'});
if ~isempty(unknown)
    error('rust_import_ref_memory_capacity:Knob', 'Unknown setting(s) %s.', strjoin(unknown, ', '));
end

fs = cfg.fs;
T_wash  = round(cfg.T_wash_sec  * fs);
T_train = round(cfg.T_train_sec * fs);
T_test  = round(cfg.T_test_sec  * fs);
d_max   = round(cfg.d_max_sec   * fs);

out_dir = fullfile(out_root, 'memory_capacity');
if ~exist(out_dir, 'dir'); mkdir(out_dir); end
timestamp = datestr(now, 'yyyymmdd_HHMMSS'); %#ok<TNOW1,DATST>
run_tag = sprintf('MC_%s_%s_trials%d', cfg.input_type, timestamp, cfg.n_trials);

%% Conditions
condition_names = cellfun(@(c) c.name, conditions, 'UniformOutput', false);
condition_args  = cellfun(@(c) namevalue(rmfield(c, 'name')), conditions, 'UniformOutput', false);
n_cond = numel(condition_names);

%% Base args: preset (the network) + the plan's model_args + protocol (the experiment)
base_args_template = [ ...
    namevalue(preset), model_args, ...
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
tau_d_args = stage_tau_d_args(opts.tau_d_spread, 'run_memory_capacity');
base_args_template = [base_args_template, tau_d_args];

%% Delay grid + preallocation
[delay_s, hold_len] = mc_delay_axis(cfg);
d_max_eff = numel(delay_s);
n_trials  = cfg.n_trials;
MC_trials = nan(n_trials, n_cond);
H_trials  = nan(n_trials, n_cond);
R2_trials = nan(n_trials, n_cond, d_max_eff);
tau_d_trials = cell(1, n_trials);
seed_net  = cfg.seed_net_base  + (1:n_trials);
seed_stim = cfg.seed_stim_base + (1:n_trials);
readout_signal   = cfg.readout_signal;
R2_thresh        = cfg.R2_threshold_for_horizon;

%% One-time fairness check
chk_args = [{'rng_seeds', [seed_net(1), seed_stim(1)]}, base_args_template];
esn_chk = cell(1, n_cond);
for i = 1:n_cond
    esn_chk{i} = SRNN_ESN_reservoir(chk_args{:}, condition_args{i}{:});
    esn_chk{i}.build();
end
shared_protected = {'W','W_in','u_scalar','u_ex','t_ex'};
if ~isempty(tau_d_args); shared_protected{end + 1} = 'tau_d_vector'; end   % one draw per network
verify_shared_build(esn_chk, {'tau_a','synapse_config'}, shared_protected);
clear esn_chk chk_args;
stream_after_check = rng;                    % where a pool leaves the client's stream (see the header)

%% Main loop: paired trials (the parfor's body, lean path, in the client)
for k = 1:n_trials
    base_args = [{'rng_seeds', [seed_net(k), seed_stim(k)]}, base_args_template];
    mc_row  = nan(1, n_cond);
    h_row   = nan(1, n_cond);
    r2_row  = nan(n_cond, d_max_eff);
    for i = 1:n_cond
        esn_i = SRNN_ESN_reservoir(base_args{:}, condition_args{i}{:}, 'lean_input', true);
        esn_i.build();
        [mc_i, r2_i] = esn_i.run_memory_capacity_lean('verbose', false, 'readout_signal', readout_signal);
        r2_i = r2_i(:)';
        if numel(r2_i) ~= d_max_eff
            error('Trial %d condition %s: expected %d delays, got %d', k, condition_names{i}, d_max_eff, numel(r2_i));
        end
        mc_row(i)   = mc_i;
        r2_row(i,:) = r2_i;
        idx = find(r2_i > R2_thresh, 1, 'last');
        if isempty(idx); h_row(i) = 0; else; h_row(i) = delay_s(idx); end
        if i == 1; tau_d_trials{k} = esn_i.tau_d_vector; end
        esn_i = []; %#ok<NASGU>
    end
    MC_trials(k,:)        = mc_row;
    H_trials(k,:)         = h_row;
    R2_trials(k,:,:)      = reshape(r2_row, [1, n_cond, d_max_eff]);
end
rng(stream_after_check);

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
    stats(p).n_patterns = n_patterns;
    stats(p).exact      = is_exact;
    stats(p).cohens_dz  = paired_cohens_dz(x, y);
end

%% Assemble and save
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
s.cell_type_names = probe.cell_type_names;
s.c = probe.c;
s.tau_a = probe.tau_a;
s.synapse_config = probe.synapse_config;
s.T_wash = T_wash;  s.T_train = T_train;  s.T_test = T_test;
s.T_wash_sec = cfg.T_wash_sec;  s.T_train_sec = cfg.T_train_sec;
s.T_test_sec = cfg.T_test_sec;
s.d_max = d_max;  s.d_max_sec = cfg.d_max_sec;
s.d_max_eff = d_max_eff;
s.delay_s = delay_s;
s.input_type = cfg.input_type;
s.T_hold = cfg.T_hold;  s.hold_len = hold_len;
s.u_f_cutoff = cfg.u_f_cutoff;  s.u_alpha = cfg.u_alpha;
s.readout_signal = readout_signal;
s.n_trials = n_trials;
s.R2_threshold_for_horizon = R2_thresh;
s.n_boot = cfg.n_boot;
s.n_perm_max = cfg.n_perm_max;  s.perm_exact_max_N = cfg.perm_exact_max_N;
s.seed_net_base = cfg.seed_net_base;  s.seed_stim_base = cfg.seed_stim_base;
if opts.lean; s.lean = true; end
if ~isempty(tau_d_args); s.tau_d_spread = tau_d_args{2}; end
results_all.settings = s;
results_all.conditions = condition_names;
results_all.seeds = table(seed_net(:), seed_stim(:), ...
    'VariableNames', {'seed_net','seed_stim'});
results_all.MC_trials = MC_trials;
results_all.H_trials  = H_trials;
results_all.R2_trials = R2_trials;
if ~isempty(tau_d_args); results_all.tau_d_vector = [tau_d_trials{:}]; end
results_all.summary = struct( ...
    'MC_mean', MC_mean, 'MC_sem', MC_sem, 'MC_ci95', MC_ci, ...
    'H_mean',  H_mean,  'H_sem',  H_sem,  'H_ci95',  H_ci, ...
    'R2_mean', R2_mean, 'R2_ci95', R2_ci, 'stats', stats);
mat_file = fullfile(out_dir, [run_tag '_results.mat']);
save(mat_file, 'results_all', '-v7.3');
end

%% ======================================================================
%  run_memory_capacity's local functions, word for word
%  ======================================================================
function nv = namevalue(s)
f = fieldnames(s);
nv = cell(1, 2*numel(f));
for i = 1:numel(f); nv{2*i-1} = f{i}; nv{2*i} = s.(f{i}); end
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
pval = mean(abs(perm_stats) >= abs(mean_diff) - 1e-12);
end

function dz = paired_cohens_dz(x, y)
% Cohen's dz for paired designs: mean(diff)/std(diff).
d = x(:) - y(:);
d = d(~isnan(d));
dz = mean(d) / std(d, 0);
end
