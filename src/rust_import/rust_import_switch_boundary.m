function files = rust_import_switch_boundary(run_dir, h5_files)
%RUST_IMPORT_SWITCH_BOUNDARY The crate's switch_boundary stage as the file MATLAB's stage writes.
%
%   files = rust_import_switch_boundary(run_dir, h5_files)
%
%   run_dir    the run folder
%   h5_files   the crate's file, absolute:
%              <run_dir>/switch_boundary/switch_boundary.h5
%   files      what was written, relative to run_dir:
%              switch_boundary/switch_boundary_data.mat
%
% Writes the three variables of run_switch_boundary_stage (results,
% cond_names, settings; -v7.3), field for field, so that
% switch_boundary_load and switch_boundary_height (Figure 5 C and its
% table) read an imported run as they read MATLAB's own.
%
% NOTHING IS COMPUTED HERE. Every number is the crate's; what changes is
% where it sits and how it is typed:
%   - results is 1 x conditions in the order of the root attribute
%     conditions; t, rms_gain, R_frozen and edge_states are rows;
%   - R_states stays single (states x sigma x w), as MATLAB keeps it;
%     R_median is sigma x w;
%   - has_slow and match.checked are logical;
%   - match.text is the crate's sentence (MATLAB's words and %.3g number,
%     which the crate writes); match.file is the path of the imported
%     local_lyapunov_spectra.mat of this run folder when the check was made,
%     '' when not;
%   - settings.input_directions is {} when the run had none (the crate's
%     '[]').
%
% WHAT THE CRATE DOES NOT HAVE and is left out (properties of a MATLAB
% run): settings.n_workers and settings.minutes. results.seconds is the
% crate's time of the condition.
%
% See also: import_rust_run, h5_group_attrs, h5_group_datasets, run_switch_boundary_stage

arguments
    run_dir (1,:) char
    h5_files (1,:) cell
end
FOLDER = 'switch_boundary';
FILE = 'switch_boundary_data.mat';
file = h5_files{1};
G = h5_group_attrs(file, '/');
R = h5_group_datasets(file, '/');
cond_names = rust_import_text_list(G.conditions);
directions = rust_import_text_list(G.input_directions);
if isempty(directions); directions = {}; end

rows = cell(1, numel(cond_names));
for i = 1:numel(cond_names)
    g = ['/' cond_names{i}];
    A = h5_group_attrs(file, g);
    D = h5_group_datasets(file, g);
    spectra_file = '';
    if A.match_checked; spectra_file = fullfile(run_dir, 'local_lyapunov', 'local_lyapunov_spectra.mat'); end
    rows{i} = struct('name', cond_names{i}, 'tau_d', A.tau_d, 'has_slow', logical(A.has_slow), 't', D.t.', ...
        'rms_gain', D.rms_gain.', 'R_frozen', D.R_frozen.', 'R_frozen_median', A.R_frozen_median, ...
        'R_states', D.R_states, 'R_median', D.R_median, 'edge_states', D.edge_states.', 'edge_median', A.edge_median, ...
        'match', struct('checked', logical(A.match_checked), 'max_rel_diff', A.match_max_rel_diff, ...
            'file', spectra_file, 'text', A.match_text), ...
        'seconds', A.seconds);
    if isfield(D, 'R_frozen_plane')
        % A dendritic time constant per neuron (run_switch_boundary_stage, item 10).
        rows{i}.R_frozen_plane = D.R_frozen_plane;
        rows{i}.edge_frozen_states = D.edge_frozen_states.';
        rows{i}.edge_frozen_median = A.edge_frozen_median;
        rows{i}.tau_d_vector = D.tau_d_vector(:);
    end
end
results = [rows{:}]; %#ok<NASGU>
settings = struct('preset_name', G.local_lyapunov_preset_name, 'run_mode', G.run_mode, 'seeds', G.seeds.', 'T', G.T, 'fs', G.fs, ...
    'ode_solver', G.ode_solver, 'lya_T_interval', G.lya_T_interval.', 'simulation_start_s', G.simulation_start_s, ...
    'step_duration_s', G.step_duration_s, 'n_override', G.n_override, 'n_samples', G.n_samples, ...
    'state_times', R.state_times.', 'sigma', R.sigma.', 'w', R.w.', 'input_directions', {directions}, ...
    'match_rtol', G.match_rtol, 'trajectory', G.trajectory, 'pooling', G.pooling);
if isfield(G, 'tau_d_spread'); settings.tau_d_spread = reshape(G.tau_d_spread, 1, []); end   % only with the option
cond_names = reshape(cond_names, 1, []); %#ok<NASGU>

out_dir = fullfile(run_dir, FOLDER);
if ~isfolder(out_dir); mkdir(out_dir); end
save(fullfile(out_dir, FILE), 'results', 'cond_names', 'settings', '-v7.3');
files = {[FOLDER '/' FILE]};
end
