function files = rust_import_local_lyapunov(run_dir, h5_files)
%RUST_IMPORT_LOCAL_LYAPUNOV The crate's local_lyapunov stage as the two files MATLAB's stage writes.
%
%   files = rust_import_local_lyapunov(run_dir, h5_files)
%
%   run_dir    the run folder
%   h5_files   the crate's file, absolute:
%              <run_dir>/local_lyapunov/local_lyapunov.h5
%   files      what was written, relative to run_dir:
%              local_lyapunov/local_lyapunov_data.mat, and
%              local_lyapunov_spectra.mat when the stage sampled states
%
% Writes what run_local_lyapunov saves (-v7.3, as it saves them):
%   local_lyapunov_data.mat     results, cond_names, condition_titles, settings
%   local_lyapunov_spectra.mat  evals_by_cond, ritz_by_cond, cond_names,
%                               condition_titles, lle_by_cond, lle_window,
%                               lya_T_interval, num_abscissa_by_cond,
%                               spec_abscissa_by_cond, J_times_by_cond,
%                               disk_by_cond, state_times, state_step, settings
% so that Figure 5 (fig_main_transients, fig_main3_stability,
% fig_eig_heatmap and fig_eig_real_histogram with 'spectra_source',
% 'local_lyapunov') and the switch_boundary stage read an imported run as
% they read MATLAB's own.
%
% NOTHING IS COMPUTED HERE. Every number is the crate's; what changes is
% where it sits and how it is typed:
%   - results(i).u_ex, the input on the integration grid (n x nt), is the
%     crate's table of the input at its changes put on the grid: column k
%     is the change at or before grid row k (the crate writes the grid,
%     t_ex, and the grid row of each change). The input is constant between
%     its changes, so this is indexing, not interpolation; the file of
%     MATLAB's bundle holds it in full (110 MB a condition at fastmedium);
%   - type_indices{c} are the neurons whose type the crate writes as c - 1;
%   - indices count from 1 (topk.sort_idx, ritz sort_idx and sample_idx);
%   - topk.params.N_sys_eqs is the state dimension, topk.N likewise;
%     D_KY_resolved and ritz valid are logical;
%   - a state's eigenvalues, the crate's [state][eigenvalue] pairs, are one
%     column with the states one after another (MATLAB's evals(:)); the
%     Ritz values are K x states, H and JQ_gram K x K x states; complex,
%     and real where every imaginary part is zero;
%   - the scales' constant kinds, the crate's '[]' when there are none,
%     are {};
%   - condition_titles and results.title are the stage's display text,
%     looked up by name (rust_import_condition_titles: the data file's from
%     srnn_condition_titles, the spectra file's from manuscript_style);
%   - settings.input_worst_case is the source as the run gave it: when the
%     crate read the run folder's transient_gain file, the path of the
%     imported transient_gain_data.mat in this run folder; a vector as the
%     crate states it; [] for none. settings.spectra_start_s of the spectra
%     file is there only when it differs from the accumulation start, as
%     MATLAB writes it.
%
% WHAT THE CRATE DOES NOT HAVE and is left out (properties of a MATLAB
% run): settings.minutes, settings.spectra_seconds and the seconds of the
% top-K pass and of the projected pass. results.seconds is the crate's
% time of the condition. What the crate has and MATLAB's files not (the
% expansion in bits, the growth windows, the real-axis histogram, the
% chosen worst-case sample) is not imported.
%
% See also: import_rust_run, h5_group_attrs, h5_group_datasets, run_local_lyapunov

arguments
    run_dir (1,:) char
    h5_files (1,:) cell
end
FOLDER = 'local_lyapunov';
file = h5_files{1};
G = h5_group_attrs(file, '/');
cond_names = rust_import_text_list(G.conditions);
n_cond = numel(cond_names);
type_names = rust_import_text_list(G.cell_type_names);
directions = {};
if isfield(G, 'input_directions'); directions = rust_import_text_list(G.input_directions); end
with_spectra = G.spectra_n_samples > 0;
% A run with a dendritic time constant per neuron (the plan's tau_d_spread,
% the bundle's cfg.tau_d_spread): MATLAB's stage then saves each
% condition's realized values and the setting, and its uniform-disk
% reference is at the nominal tau_d, with the text that says so
% (tau_d_nominal: frozen_gain_disk_at_states, item 12).
with_tau_d = isfield(G, 'tau_d_spread');

results = struct('name', cond_names, 'title', rust_import_condition_titles(cond_names, 'srnn_condition_titles'), ...
    'topk', [], 'ben', [], 'u_ex', [], 't_ex', [], 'type_indices', [], 'cell_type_names', [], 'seconds', NaN);
ritz_by_cond = cell(1, n_cond); evals_by_cond = cell(1, n_cond); disk_by_cond = cell(1, n_cond);
num_abscissa_by_cond = cell(1, n_cond); spec_abscissa_by_cond = cell(1, n_cond); J_times_by_cond = cell(1, n_cond);
state_step = [];
for i = 1:n_cond
    g = ['/' cond_names{i}];
    A = h5_group_attrs(file, g);
    D = h5_group_datasets(file, g);
    B = h5_group_datasets(file, [g '/benettin']);
    I = h5_group_datasets(file, [g '/input']);
    results(i).topk = struct('LE_spectrum', D.spectrum, 'local_LE_spectrum_t', D.local, ...
        'finite_LE_spectrum_t', D.finite, 't_lya', D.t_lya, 'sort_idx', D.sort_idx + 1, 'LLE', number(A.lle), ...
        'K', A.K, 'N', A.n_state, 'n_positive', A.n_positive, 'h_KS', number(A.h_ks), 'h_KS_bits', number(A.h_ks_bits), ...
        'D_KY', number(A.d_ky), 'D_KY_resolved', logical(A.d_ky_resolved), 'cond_t', D.cond_t, ...
        'cond_max', number(A.cond_max), 'orth_defect_max', A.orth_defect_max, 'Q_final', D.q_final, ...
        'lya_dt', G.lya_dt, 'lya_fs', G.lya_fs, 'K_requested', A.K_requested, 'retries', A.retries, ...
        'params', struct('N_sys_eqs', A.n_state));
    results(i).ben = struct('LLE', number(A.benettin_lle), 'local_lya', B.local, 'finite_lya', B.finite, ...
        't_lya', B.t_lya, 'lya_dt', A.benettin_lya_dt, 'lya_fs', A.benettin_lya_fs);
    % The input on the grid: column k is the change at or before row k.
    at = zeros(1, numel(I.t_ex));
    at(I.row + 1) = 1;
    results(i).u_ex = I.u(cumsum(at), :).';
    results(i).t_ex = I.t_ex;
    results(i).type_indices = arrayfun(@(c) find(D.neuron_type == c - 1).', 1:numel(type_names), 'UniformOutput', false);
    results(i).cell_type_names = type_names;
    results(i).seconds = A.seconds;
    if ~isempty(directions)
        results(i).input_directions = directions;
        results(i).input_step_norm = I.step_norm.';
        results(i).input_random_norm = I.random_norm.';
    end
    if with_tau_d; results(i).tau_d_vector = D.tau_d; end
    if ~with_spectra; continue; end
    P = h5_group_attrs(file, [g '/spectra']);
    Sp = h5_group_datasets(file, [g '/spectra']);
    Ra = h5_group_attrs(file, [g '/ritz']);
    Rd = h5_group_datasets(file, [g '/ritz']);
    evals_by_cond{i} = as_eig(reshape(Sp.eig_re.', [], 1), reshape(Sp.eig_im.', [], 1));
    num_abscissa_by_cond{i} = Sp.num_abscissa;
    spec_abscissa_by_cond{i} = Sp.spec_abscissa;
    J_times_by_cond{i} = Sp.t;
    disk_by_cond{i} = struct('n', P.n, 'tau_d', P.tau_d, 'R', P.bulk_radius, 'rms_gain', Sp.rms_gain, 't', Sp.t);
    if isfield(P, 'tau_d_nominal'); disk_by_cond{i}.tau_d_nominal = P.tau_d_nominal; end
    if i == 1; state_step = Sp.state_step; end
    constant = rust_import_text_list(Ra.scale_constant);
    if isempty(constant); constant = {}; end
    ritz_by_cond{i} = struct('K', Ra.K, 'N', A.n_state, 'scalings', {rust_import_text_list(Ra.scalings)}, ...
        'H', permute(Rd.h, [2 3 1]), 'values', as_eig(Rd.values_re.', Rd.values_im.'), 'valid', logical(Rd.valid), ...
        'sample_idx', Sp.row + 1, 't', Sp.t, 'LE_spectrum', D.spectrum, 'n_positive', A.n_positive, ...
        'cond_max', number(A.cond_max), 'x_fraction', Rd.x_fraction, 'block_fractions', Rd.block_fractions, ...
        'scales', struct('kinds', {rust_import_text_list(Ra.scale_kinds)}, 'sd', Rd.scale_sd.', 'constant', {constant}), ...
        'warmup_s', Ra.warmup_s, 'interval', Ra.interval.', 'lya_dt', G.lya_dt, 'seed', Ra.seed, ...
        'JQ_gram', permute(Rd.gram, [2 3 1]), 'full_num_abscissa', Rd.full_num_abscissa, 'full_max_re', Rd.full_max_re, ...
        'full_n_positive', Rd.full_n_positive, 'sort_idx', D.sort_idx.' + 1, ...
        'local_rates_before', Rd.local_rates_before, 'local_rates_after', Rd.local_rates_after);
end

% The settings of the data file, which the spectra file repeats with its own.
lya_T_interval = G.lya_T_interval.';
settings = struct('preset_name', G.local_lyapunov_preset_name, 'run_mode', G.fracres_mode, 'seeds', G.seeds.', 'T', G.T, 'K', G.K, ...
    'lya_T_interval', lya_T_interval, 'lya_warmup', G.lya_warmup, 'fs', G.fs, 'ode_solver', G.ode_solver, ...
    'simulation_start_s', G.simulation_start_s, 'step_duration_s', G.step_duration_s, 'n_override', G.n_override);
if ~isempty(directions)
    settings.input_directions = directions;
    switch G.input_worst_case
        case 'none'; worst = [];
        case 'vector'; worst = h5_group_datasets(file, ['/' cond_names{1} '/input']); worst = worst.worst_case;
        otherwise; worst = fullfile(run_dir, 'transient_gain', 'transient_gain_data.mat');   % this run folder's
    end
    settings.input_worst_case = worst;
    if isfield(G, 'input_direction_norm'); settings.input_direction_norm = G.input_direction_norm; end
end
if with_tau_d; settings.tau_d_spread = reshape(G.tau_d_spread, 1, []); end
if with_spectra; settings.spectra_n_samples = G.spectra_n_samples; end
cond_names_row = reshape(cond_names, 1, []);

out_dir = fullfile(run_dir, FOLDER);
if ~isfolder(out_dir); mkdir(out_dir); end
files = {[FOLDER '/local_lyapunov_data.mat']};
if with_spectra
    S = struct();
    S.evals_by_cond = evals_by_cond;
    S.ritz_by_cond = ritz_by_cond;
    S.cond_names = cond_names_row;
    S.condition_titles = rust_import_condition_titles(cond_names_row, 'manuscript_style_or_name');
    S.lle_by_cond = arrayfun(@(r) r.topk.LLE, results);
    S.lle_window = G.lle_window;
    S.lya_T_interval = lya_T_interval;
    S.num_abscissa_by_cond = num_abscissa_by_cond;
    S.spec_abscissa_by_cond = spec_abscissa_by_cond;
    S.J_times_by_cond = J_times_by_cond;
    S.disk_by_cond = disk_by_cond;
    S.state_times = J_times_by_cond{1};
    S.state_step = state_step;
    S.settings = settings;
    S.settings.trajectory = G.trajectory;
    S.settings.ritz_K = G.K;
    Ra = h5_group_attrs(file, ['/' cond_names{1} '/ritz']);
    S.settings.ritz_scalings = rust_import_text_list(Ra.scalings);
    S.settings.n_samples = G.spectra_n_samples;
    if G.spectra_start_s ~= lya_T_interval(1); S.settings.spectra_start_s = G.spectra_start_s; end
    save(fullfile(out_dir, 'local_lyapunov_spectra.mat'), '-struct', 'S', '-v7.3');
    files{end + 1} = [FOLDER '/local_lyapunov_spectra.mat'];
end
cond_names = cond_names_row; %#ok<NASGU>
condition_titles = rust_import_condition_titles(cond_names_row, 'srnn_condition_titles'); %#ok<NASGU>
save(fullfile(out_dir, 'local_lyapunov_data.mat'), 'results', 'cond_names', 'condition_titles', 'settings', '-v7.3');
end

%% ------------------------------------------------------------------------
function z = as_eig(re, im)
% An output of eig: real where every imaginary part is zero.
if any(im(:)); z = complex(re, im); else; z = re; end
end

function v = number(v)
% A number the crate writes as text when it is not finite ('NaN', 'inf').
if ischar(v); v = str2double(v); end
end
