function [u_ex, t_ex, info] = switch_direction_input(params, T, fs, rng_seed, config)
% SWITCH_DIRECTION_INPUT The step input of the switching run with some steps replaced by named spatial directions of equal norm.
%
%   [u_ex, t_ex] = SWITCH_DIRECTION_INPUT(params, T, fs, rng_seed, config)
%   [u_ex, t_ex, info] = SWITCH_DIRECTION_INPUT(...)
%
% An input generator for SRNNCellTypePairs (input_config.generator; the
% class calls it with these five arguments). run_local_lyapunov installs it
% for its option 'input_directions' (Plan 4, package F3: the merged figure
% shows the expansion after a switch to the directions whose gain its
% bottom row shows).
%
% WHAT IT DOES. It first makes the class's own step input for this config
% (SRNNCellTypePairs.generate_external_input without the generator field:
% same seed, same draws, same global stream afterwards), then replaces the
% pattern of every step whose entry of config.directions is not 'random':
%
%   'random'      the step's own random pattern, untouched
%   'push_pull'   ei_direction_vectors' ei_diff: excite E / inhibit I
%   'shared'      ei_direction_vectors' ei_sum: excite E / excite I
%   'worst_case'  config.worst_case, an n x 1 direction the caller supplies
%                 (run_local_lyapunov reads the optimal input direction of
%                 the active propagator from the transient_gain stage)
%
% A replaced pattern is the direction, normalized to unit L2 norm, times ONE
% norm for all replaced
% steps: config.direction_norm when given, otherwise the root mean square,
% over the steps that carry a stimulus, of the L2 norms of the random
% patterns the class drew (so a directional step puts the same input power
% into the network as the random steps do on average). The replaced
% pattern drives every neuron: the per-type step density of the random
% patterns does not thin it. The intrinsic drive is kept; a step of
% config.no_stim_pattern stays without stimulus whatever its entry says.
% With every entry 'random' the output is the class's own, bit for bit.
%
% config fields used here (beside the class's own):
%   directions      1 x n_steps cellstr of the four names above
%   worst_case      n x 1, needed when a step is 'worst_case'; normalized here
%   direction_norm  optional positive scalar
%
% info (third output; the class does not ask for it):
%   directions    the names, one per step
%   step_norm     1 x n_steps: the L2 norm of each step's pattern as returned
%   random_norm   1 x n_steps: the L2 norm of the random pattern the class drew
%   target_norm   the norm the replaced steps were given
%
% See also: ei_direction_vectors, run_local_lyapunov,
%           SRNNCellTypePairs.generate_external_input

NAMES = {'random', 'push_pull', 'shared', 'worst_case'};
base = rmfield(config, 'generator');
[u_ex, t_ex] = SRNNCellTypePairs.generate_external_input(params, T, fs, rng_seed, base);

n = params.n; n_steps = config.n_steps; nt = numel(t_ex);
if ~isfield(config, 'directions') || ~iscellstr(config.directions) || numel(config.directions) ~= n_steps
    error('switch_direction_input:Directions', ...
        'config.directions must name one direction per step (%d steps): %s.', n_steps, strjoin(NAMES, ', '));
end
directions = reshape(config.directions, 1, []);
unknown = setdiff(directions, NAMES);
if ~isempty(unknown)
    error('switch_direction_input:Directions', 'Unknown direction(s) %s; the names are %s.', ...
        strjoin(unknown, ', '), strjoin(NAMES, ', '));
end

% The class's step edges (generate_external_input), and its patterns read
% back from what it returned: every step is constant, which is checked.
drive = config.intrinsic_drive;
if isscalar(drive); drive = repmat(drive, n, 1); end
edges = round(linspace(1, nt + 1, n_steps + 1));
pattern = zeros(n, n_steps);
for k = 1:n_steps
    idx = edges(k):min(edges(k + 1) - 1, nt);
    pattern(:, k) = u_ex(:, idx(1)) - drive;
    assert(all(u_ex(:, idx) == u_ex(:, idx(1)), 'all'), 'switch_direction_input:NotSteps', ...
        'The class''s input is not constant within step %d: its step layout is not the one assumed here.', k);
end
random_norm = vecnorm(pattern, 2, 1);
stimulated = ~reshape(logical(config.no_stim_pattern), 1, []);
replace = stimulated & ~strcmp(directions, 'random');

target = NaN;
if any(replace)
    if isfield(config, 'direction_norm') && ~isempty(config.direction_norm)
        target = config.direction_norm;
        assert(isscalar(target) && isfinite(target) && target > 0, 'switch_direction_input:Norm', ...
            'config.direction_norm must be a positive scalar.');
    else
        target = sqrt(mean(random_norm(stimulated) .^ 2));
    end
    dirs = ei_direction_vectors(n, numel(params.type_indices{1}));
    for k = find(replace)
        switch directions{k}
            case 'push_pull', v = dirs.ei_diff / norm(dirs.ei_diff);   % ei_diff has norm sqrt(2)
            case 'shared',    v = dirs.ei_sum / norm(dirs.ei_sum);
            case 'worst_case'
                if ~isfield(config, 'worst_case') || numel(config.worst_case) ~= n || ~all(isfinite(config.worst_case)) ...
                        || norm(config.worst_case) == 0
                    error('switch_direction_input:WorstCase', ...
                        'A ''worst_case'' step needs config.worst_case, a nonzero n x 1 direction (n = %d).', n);
                end
                v = config.worst_case(:) / norm(config.worst_case);
        end
        pattern(:, k) = target * v;
        idx = edges(k):min(edges(k + 1) - 1, nt);
        u_ex(:, idx) = repmat(pattern(:, k) + drive, 1, numel(idx));
    end
end
if nargout >= 3
    info = struct('directions', {directions}, 'step_norm', vecnorm(pattern, 2, 1), ...
        'random_norm', random_norm, 'target_norm', target);
end
end
