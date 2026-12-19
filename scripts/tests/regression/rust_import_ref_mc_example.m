function mat_file = rust_import_ref_mc_example(out_dir, opts)
%RUST_IMPORT_REF_MC_EXAMPLE run_memory_capacity_example's lines at a plan's sizes, for the Rust importer's reference.
%
%   mat_file = rust_import_ref_mc_example(out_dir, 'preset_name', p, 'run_mode', m, ...
%       'conditions', c, 'ode_solver', s, 'lean', true, 'fs', 500, 'plan', settings)
%
% A FIXTURE HELPER of make_rust_import_reference. run_memory_capacity_example
% takes no network size and no task length (the preset's 500 neurons, its
% own table of durations by run mode), so a tiny reference of the stage
% cannot come from calling it. These are ITS LINES, copied from
% src/analysis/run_memory_capacity_example.m with the plan's sizes laid in,
% and its file written as it writes it: <out_dir>/mc_example_data.mat, the
% variables results, MC, R2, delay_s, condition_names, base_args,
% condition_args and settings (save without a version flag).
%
% COPIED, word for word unless said: the resolution of the preset and the
% conditions; the run-mode table of durations, the fixed washout, hold,
% input and readout; the choice of the integrator; base_args; the build of
% every condition, the fairness check and the runs (lean path); what is kept
% of each result, the settings and the save. NOT COPIED: the messages.
%
% WHAT THE PLAN CHANGES (plan, the plan file's settings; each optional):
%   model_args   name-value overrides of the preset (the network's size and
%                gain), after the preset in base_args
%   protocol     struct of T_wash_sec, T_train_sec, T_test_sec, d_max_sec,
%                fs, T_hold in place of the stage's
%
% See also: run_memory_capacity_example, make_rust_import_reference,
%           rust_import_ref_memory_capacity

arguments
    out_dir (1,:) char
    opts.preset_name (1,:) char
    opts.run_mode (1,:) char
    opts.conditions = {}
    opts.ode_solver (1,:) char = ''
    opts.lean (1,1) logical = true
    opts.fs = 0
    opts.plan (1,1) struct = struct()
    opts.tau_d_spread = []          % run_memory_capacity_example's option of that name (the bundle's cfg.tau_d_spread)
end
plan = opts.plan;
unknown = setdiff(fieldnames(plan), {'model_args', 'protocol'});
if ~isempty(unknown)
    error('rust_import_ref_mc_example:Knob', 'Unknown setting(s) %s.', strjoin(unknown, ', '));
end

[preset, model_class, conditions] = preset_with_conditions(opts.preset_name, opts.conditions);
if ~strcmp(model_class, 'SRNNCellTypePairs')
    error('rust_import_ref_mc_example:BadModelClass', 'Preset ''%s'' is written for %s.', opts.preset_name, model_class);
end
switch opts.run_mode
    case {'essential', 'fast'}, T_train_sec = 120; T_test_sec = 75;  d_max_sec = 5;
    case {'fastmedium', 'medium', 'medium2'}, T_train_sec = 300; T_test_sec = 90;  d_max_sec = 10;
    case 'production',          T_train_sec = 600; T_test_sec = 150; d_max_sec = 15;
    otherwise
        error('rust_import_ref_mc_example:badMode', 'Unknown run_mode ''%s''.', opts.run_mode);
end
fs         = stage_fs(opts.fs, mc_protocol().fs, 'run_memory_capacity_example');
T_wash_sec = 10;
T_hold     = 0.3;
input_type = 'sample_hold';
readout_signal = 'synaptic';
% The plan.
model_args = {};
if isfield(plan, 'model_args'); model_args = reshape(plan.model_args, 1, []); end
if isfield(plan, 'protocol')
    P = plan.protocol;
    for f = reshape(fieldnames(P), 1, [])
        switch f{1}
            case 'T_wash_sec', T_wash_sec = P.T_wash_sec;
            case 'T_train_sec', T_train_sec = P.T_train_sec;
            case 'T_test_sec', T_test_sec = P.T_test_sec;
            case 'd_max_sec', d_max_sec = P.d_max_sec;
            case 'fs', fs = P.fs;
            case 'T_hold', T_hold = P.T_hold;
            otherwise, error('rust_import_ref_mc_example:Protocol', 'The stage takes no protocol field %s.', f{1});
        end
    end
end

if ~isempty(opts.ode_solver)
    solver = opts.ode_solver;
elseif isfield(preset, 'sigma_u_noise') && any(preset.sigma_u_noise(:) > 0)
    solver = 'sra1';
else
    solver = 'rk4';
end
sigma_probe = 0;
if isfield(preset, 'sigma_u_noise'); sigma_probe = preset.sigma_u_noise; end
check_noise_settings(sigma_probe, solver, 'run_memory_capacity_example');

base_args = [ ...
    namevalue(preset), model_args, ...
    {'fs',         fs, ...
     'ode_solver', solver, ...
     'rng_seeds',  [3, 4], ...     % fixed: one representative network + stimulus
     'input_type', input_type, ...
     'T_hold',     T_hold, ...
     'T_wash',     round(T_wash_sec  * fs), ...
     'T_train',    round(T_train_sec * fs), ...
     'T_test',     round(T_test_sec  * fs), ...
     'd_max',      round(d_max_sec   * fs)}];
% The per-neuron spread of tau_d, appended only when on (item 14: the
% reservoir's hold, cutoff and release filter at the nominal tau_d).
tau_d_args = stage_tau_d_args(opts.tau_d_spread, 'run_memory_capacity_example');
base_args = [base_args, tau_d_args];

condition_names = cellfun(@(c) c.name, conditions, 'UniformOutput', false);
condition_args  = cellfun(@(c) namevalue(rmfield(c, 'name')), conditions, ...
    'UniformOutput', false);
n_cond = numel(condition_names);

esn = cell(1, n_cond);
for i = 1:n_cond
    esn{i} = SRNN_ESN_reservoir(base_args{:}, condition_args{i}{:}, 'lean_input', opts.lean);
    esn{i}.build();
end
shared_protected = {'W', 'W_in', 'u_scalar', 'u_ex', 't_ex'};
if ~isempty(tau_d_args); shared_protected{end + 1} = 'tau_d_vector'; end   % one draw for the network
verify_shared_build(esn, ...
    {'tau_a', 'synapse_config'}, ...
    shared_protected);

MC = zeros(1, n_cond);
R2 = cell(1, n_cond);
results = cell(1, n_cond);
for i = 1:n_cond
    if opts.lean
        [MC(i), R2{i}, results{i}] = esn{i}.run_memory_capacity_lean( ...
            'readout_signal', readout_signal, 'verbose', false);
    else
        [MC(i), R2{i}, results{i}] = esn{i}.run_memory_capacity( ...
            'readout_signal', readout_signal, 'verbose', false);
    end
end

delay_s = results{1}.delay_s;
plot_fields = {'predictions', 't_pred', 'R2_d', 'd', 'delay_s', 'hold_len', 'MC'};
results = cellfun(@(r) keep_fields(r, plot_fields), results, 'UniformOutput', false);

settings = struct('preset_name', opts.preset_name, 'run_mode', opts.run_mode, ...
    'fs', fs, 'T_hold', T_hold, 'input_type', input_type, ...
    'readout_signal', readout_signal, 'T_train_sec', T_train_sec, ...
    'T_test_sec', T_test_sec, 'T_wash_sec', T_wash_sec, 'd_max_sec', d_max_sec);
if opts.lean; settings.lean = true; end
save_extra = {};
if ~isempty(tau_d_args)
    % Only with the option: the setting, and the network's realized values
    % (n x 1, network order; every condition has the same).
    settings.tau_d_spread = tau_d_args{2};
    tau_d_vector = esn{1}.tau_d_vector; %#ok<NASGU>
    save_extra = {'tau_d_vector'};
end

if ~exist(out_dir, 'dir'); mkdir(out_dir); end
mat_file = fullfile(out_dir, 'mc_example_data.mat');
save(mat_file, 'results', 'MC', 'R2', 'delay_s', 'condition_names', ...
    'base_args', 'condition_args', 'settings', save_extra{:});
end

function nv = namevalue(s)
f = fieldnames(s);
nv = cell(1, 2*numel(f));
for i = 1:numel(f); nv{2*i-1} = f{i}; nv{2*i} = s.(f{i}); end
end

function out = keep_fields(s, fields)
% A struct with only the named fields of s that actually exist.
out = struct();
for i = 1:numel(fields)
    if isfield(s, fields{i}); out.(fields{i}) = s.(fields{i}); end
end
end
