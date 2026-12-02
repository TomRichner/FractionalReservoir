function B = switch_boundary_load(run_dir, conditions)
% SWITCH_BOUNDARY_LOAD Read the switch_boundary stage's result: the one place a figure reads it.
%
%   B = SWITCH_BOUNDARY_LOAD(run_dir)
%   B = SWITCH_BOUNDARY_LOAD(run_dir, conditions)
%
% Reads <run_dir>/switch_boundary/switch_boundary_data.mat (through
% resolve_data_file: one run directory or an error, no fallback) and
% returns
%   B.file        the file read
%   B.settings    the stage's settings (run, grid sigma and w, pooling)
%   B.results     1 x n struct, the conditions asked for in that order
%                 (select_conditions; empty = all saved): name, tau_d,
%                 has_slow, t, R_frozen, R_frozen_median, R_median
%                 (n_sigma x n_w, upper half plane), edge_states,
%                 edge_median, match. The per-state planes (R_states) are
%                 left in the file.
%
% The contour a figure draws is the zero level of
%   h = switch_boundary_height(B.results(i), B.settings)
% (R_median - |1 + tau_d z| on the grid, mirrored into the lower half
% plane).
%
% See also: run_switch_boundary_stage, switch_boundary_height, fig_main_transients

arguments
    run_dir (1,:) char
    conditions = {}
end
f = resolve_data_file('', run_dir, {fullfile(run_dir, 'switch_boundary')}, 'switch_boundary_data.mat', ...
    'Run the opt-in stage switch_boundary (run_switch_boundary_stage) first');
D = load(f, 'results', 'settings');
[~, idx] = select_conditions({D.results.name}, conditions);
results = rmfield(D.results(idx), 'R_states');
B = struct('file', f, 'settings', D.settings, 'results', results);
end
