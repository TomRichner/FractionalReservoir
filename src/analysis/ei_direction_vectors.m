function dirs = ei_direction_vectors(n, n_E)
% EI_DIRECTION_VECTORS The two population directions of dendritic space: push-pull (excite E / inhibit I) and shared (excite E / excite I).
%
%   dirs = EI_DIRECTION_VECTORS(n, n_E)
%
% n neurons, the first n_E of them excitatory (the model's ordering).
% Column vectors, n x 1, exactly as run_transient_gain had them inline:
%   dirs.ei_diff   +1/sqrt(n_E) on every E neuron, -1/sqrt(n - n_E) on every
%                  I neuron: "Excite E / inhibit I", the difference mode.
%                  NOT A UNIT VECTOR: each population's part has unit
%                  norm, so its L2 norm is sqrt(2). THAT NORM REACHES NO
%                  RESULT: both users normalize the vector themselves.
%                  SRNNCellTypePairs.transient_gain divides every direction
%                  by its norm before it measures norm(Phi * v) and
%                  cos_opt, so the saved G_ei_diff starts at exactly 1 and
%                  is comparable with G_ei_sum and G_worst as it stands;
%                  switch_direction_input normalizes before it scales.
%                  (This header said on 2026-12-01 that the saved gain
%                  carried a factor sqrt(2). That was wrong: it was read
%                  off the figure, whose first marker is at 0.02 s, where
%                  the push-pull gain has already risen to 1.3 to 2.3. The
%                  saved medians at t = 0 are 1.0000 in every condition,
%                  and worst case >= push-pull at every sample and time;
%                  test_transient_gain pins both.) The values are left as
%                  they are so that the stage's bytes do not move.
%   dirs.ei_sum    1/sqrt(n) on every neuron: "Excite E / excite I", the
%                  sum mode, unit L2 norm
%
% THE ONE DEFINITION (Plan 4, package F3). run_transient_gain measures the
% gain of the tangent flow along these two, and run_local_lyapunov's
% 'input_directions' switches the input to them ('push_pull' is ei_diff,
% 'shared' is ei_sum), so the panels of the merged figure that show the
% gain along a direction and the expansion after a switch to it use the
% same vectors. The expressions are those run_transient_gain had inline.
%
% See also: run_transient_gain, switch_direction_input, run_local_lyapunov

arguments
    n   (1,1) double {mustBeInteger, mustBePositive}
    n_E (1,1) double {mustBeInteger, mustBePositive}
end
assert(n_E < n, 'ei_direction_vectors:Types', 'The directions need E and I neurons (n = %d, n_E = %d).', n, n_E);
dirs = struct('ei_diff', [ones(n_E, 1) / sqrt(n_E); -ones(n - n_E, 1) / sqrt(n - n_E)], ...
    'ei_sum', ones(n, 1) / sqrt(n));
end
