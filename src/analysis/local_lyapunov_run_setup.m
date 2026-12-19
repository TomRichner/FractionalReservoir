function S = local_lyapunov_run_setup(o)
% LOCAL_LYAPUNOV_RUN_SETUP The switching run of the local_lyapunov stage as model arguments: the one place they are assembled.
%
%   S = LOCAL_LYAPUNOV_RUN_SETUP(o)
%   args = S.args_for(condition_name)
%   m = build_from_preset(S.preset_name, condition_name, args{:}, 'lya_method', ...)
%
% run_local_lyapunov builds its models from this, and so does every stage
% that has to make THE SAME RUN again (run_switch_boundary_stage rebuilds
% the trajectory to take its states): one definition, so the two cannot
% drift apart. The arguments, their order and their values are those
% run_local_lyapunov assembled inline before this function existed; with
% no input_directions the models, their input and their numbers are
% unchanged bit for bit.
%
% o is a struct with run_local_lyapunov's options of the same names:
%   preset_name, T, step_duration_s (0 = the preset's input cadence),
%   accumulation_start_s (NaN = T/2), warmup_s (NaN = T/4),
%   simulation_start_s, n_override (0 = the preset's size), conditions
%   ({} = all), fs (0 or [] = 400 Hz), ode_solver ('' = build_from_preset's),
%   verbose, and optionally
%   input_directions    {} (default: the random step input as it always
%                       was) or one name per input step, 'random' |
%                       'push_pull' | 'shared' | 'worst_case'
%                       (switch_direction_input)
%   input_worst_case    what a 'worst_case' step uses: the path of a
%                       transient_gain_data.mat (the optimal input direction
%                       of the active propagator of the SAME network and
%                       condition; worst_case_direction below), or an n x 1
%                       vector used for every condition
%   input_direction_norm  [] (default: the random patterns' rms L2 norm) or
%                       the L2 norm of every directional step
%   tau_d_spread        [] or 0 (default: one dendritic time constant, the
%                       arguments as they always were) or the per-neuron
%                       spread of it (stage_tau_d_args), which goes last
%                       among the model's arguments
%
% S fields
%   preset_name, cond_names, titles, seeds ([1 2]), T, fs, solver,
%   acc_start, warmup, simulation_start_s, step_duration_s, n_override
%   input_directions   1 x n_steps cellstr, or {} when the option is off
%   tau_d_args         {} or {'tau_d_spread', spread}: what args_for appends
%   args_for           @(condition_name) -> the name-value arguments of the
%                      model for that condition (all but the Lyapunov
%                      method and what goes with it)
%   direction_info     @(model) -> switch_direction_input's info for a
%                      built model (the norms per step); [] when off
%
% See also: run_local_lyapunov, run_switch_boundary_stage, switch_direction_input

arguments
    o (1,1) struct
end
o = with_default(o, 'input_directions', {});
o = with_default(o, 'input_worst_case', []);
o = with_default(o, 'input_direction_norm', []);
o = with_default(o, 'conditions', {});
o = with_default(o, 'verbose', 'minimal');
o = with_default(o, 'tau_d_spread', []);
tau_d_args = stage_tau_d_args(o.tau_d_spread, 'run_local_lyapunov');   % {} = off: the arguments as they always were

fs = stage_fs(o.fs, 400, 'run_local_lyapunov');
solver = stage_solver(o.ode_solver, '', 'run_local_lyapunov');   % '' = build_from_preset's
T = o.T;
acc_start = o.accumulation_start_s; if isnan(acc_start), acc_start = T / 2; end
warmup = o.warmup_s; if isnan(warmup), warmup = T / 4; end
assert(isfinite(acc_start) && acc_start >= 0 && acc_start < T && ...
    isfinite(warmup) && warmup >= 0 && isfinite(o.simulation_start_s) && ...
    o.simulation_start_s <= acc_start - warmup, ...
    'run_local_lyapunov:Window', 'Simulation must include the full alignment before accumulation.');

[preset_defaults, ~, conditions] = preset_with_conditions(o.preset_name, o.conditions);
cond_names = cellfun(@(c) c.name, conditions, 'UniformOutput', false);
title_map  = srnn_condition_titles();
titles     = cellfun(@(n) title_map(n), cond_names, 'UniformOutput', false);
seeds  = [1 2];
head = {'rng_seeds', seeds, 'fs', fs, 'T_range', [o.simulation_start_s T], 'lya_T_interval', [acc_start T], ...
        'lya_warmup', warmup, 'verbose', o.verbose};
if ~isempty(solver); head = [head, {'ode_solver', solver}]; end

% The input: the preset's, with the cadence asked for, and with the
% directional generator when steps are named.
input = [];
if o.step_duration_s > 0
    n_steps = round(T / o.step_duration_s);
    assert(n_steps >= 1 && abs(n_steps * o.step_duration_s - T) < 1e-9, ...
        'run_local_lyapunov:Cadence', 'Duration must contain an integer number of stimulus steps.');
    input = preset_defaults.input_config;
    input.n_steps = n_steps; input.no_stim_pattern = false(1, n_steps);
end
directions = {};
if ~isempty(o.input_directions)
    if isempty(input); input = preset_defaults.input_config; end
    directions = reshape(cellstr(o.input_directions), 1, []);
    assert(numel(directions) == input.n_steps, 'run_local_lyapunov:InputDirections', ...
        'input_directions names %d steps; the run has %d.', numel(directions), input.n_steps);
    assert(~(isfield(input, 'generator') && isa(input.generator, 'function_handle')), ...
        'run_local_lyapunov:InputDirections', ...
        'The preset''s input already has a generator; input_directions replaces steps of the class''s own step input.');
    input.generator = @switch_direction_input;
    input.directions = directions;
    if ~isempty(o.input_direction_norm); input.direction_norm = o.input_direction_norm; end
    if any(strcmp(directions, 'worst_case')) && isempty(o.input_worst_case)
        error('run_local_lyapunov:InputDirections', ...
            'A ''worst_case'' step needs input_worst_case: a transient_gain_data.mat, or an n x 1 direction.');
    end
end

tail = {};
if o.n_override > 0
    tail = {'n', o.n_override, 'indegree', max(2, round(0.2 * o.n_override)), 'F_tracks_network', true};
end
tail = [tail, tau_d_args];

S = struct('preset_name', o.preset_name, 'cond_names', {cond_names}, 'titles', {titles}, 'seeds', seeds, ...
    'T', T, 'fs', fs, 'solver', solver, 'acc_start', acc_start, 'warmup', warmup, ...
    'simulation_start_s', o.simulation_start_s, 'step_duration_s', o.step_duration_s, 'n_override', o.n_override, ...
    'input_directions', {directions}, 'tau_d_args', {tau_d_args});
worst = o.input_worst_case;
S.args_for = @(name) condition_args(head, input, tail, directions, worst, name, seeds);
if isempty(directions)
    S.direction_info = [];
else
    S.direction_info = @direction_info;
end
end

%% ------------------------------------------------------------------------
function args = condition_args(head, input, tail, directions, worst, name, seeds)
% The model arguments of one condition, in the order the stage always
% used: the common head, the input (when it is not the preset's own), the
% size override.
args = head;
if ~isempty(input)
    if any(strcmp(directions, 'worst_case'))
        if ischar(worst) || isstring(worst)
            input.worst_case = worst_case_direction(char(worst), name, seeds);
        else
            input.worst_case = worst(:);
        end
    end
    args = [args, {'input_config', input}];
end
args = [args, tail];
end

function info = direction_info(m)
% The per-step norms of a built model's input (switch_direction_input's
% third output, made again from the model's own parameters and seeds).
[~, ~, info] = switch_direction_input(m.get_params(), m.T_range(2), m.fs, m.rng_seeds(2), m.input_config);
end

function v = worst_case_direction(file, name, seeds)
% The optimal input direction of the ACTIVE dendritic propagator that the
% transient_gain stage saved for this condition on the network of these
% seeds (v_opt_active: the top right singular vector of the propagator at
% its peak gain; sign fixed by the class so that its entries sum to a
% positive number). One vector is needed and the stage saves one per
% sampled state, so the choice is stated: among the regular states, the one
% whose peak active gain is the largest.
assert(isfile(file), 'run_local_lyapunov:InputDirections', 'input_worst_case names no file: %s', file);
D = load(file, 'results', 'settings');
k = find(strcmp({D.results.name}, name));
assert(isscalar(k), 'run_local_lyapunov:InputDirections', '%s holds no condition ''%s''.', file, name);
ia = find(strcmp(D.settings.variants, 'active'));
assert(isscalar(ia), 'run_local_lyapunov:InputDirections', '%s has no ''active'' propagator variant.', file);
smp = D.results(k).samples;
keep = strcmp({smp.kind}, 'regular') & arrayfun(@(s) isequal(s.seeds(:)', seeds(:)'), smp(:)');
assert(any(keep), 'run_local_lyapunov:InputDirections', ...
    '%s holds no regular state of ''%s'' on seeds [%d %d]: the worst case must come from the same network.', ...
    file, name, seeds);
smp = smp(keep);
[~, best] = max(arrayfun(@(s) s.G_max(ia), smp));
v = smp(best).v_opt_active(:);
end

function o = with_default(o, name, value)
if ~isfield(o, name); o.(name) = value; end
end
