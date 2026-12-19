function files = rust_import_memory_capacity(run_dir, h5_files)
%RUST_IMPORT_MEMORY_CAPACITY The crate's memory_capacity stage as the file MATLAB's stage writes.
%
%   files = rust_import_memory_capacity(run_dir, h5_files)
%
%   run_dir    the run folder
%   h5_files   the crate's file, absolute:
%              <run_dir>/memory_capacity/memory_capacity.h5
%   files      what was written, relative to run_dir:
%              memory_capacity/MC_sample_hold_<yyyymmdd_HHMMSS>_trials<N>_results.mat
%
% Writes the one variable of run_memory_capacity, results_all (-v7.3),
% field for field, so that fig_memory_capacity (Figure 6 A to C, through
% fig_main7_memory) reads an imported run as it reads MATLAB's own: it
% finds the file by the pattern *_results.mat, the newest by date.
%
% NOTHING IS COMPUTED HERE. Every number is the crate's; what changes is
% where it sits and how it is typed:
%   - matrices in MATLAB's dimension order (h5_tree_read); the delays, the
%     per-condition statistics and their intervals are rows, as MATLAB's
%     mean(..., 1) and quantile(..., 1) return them;
%   - seeds is the table MATLAB makes of the two seed columns;
%   - summary.stats is the 1 x P struct array of the paired tests (the
%     crate's labels, joined by commas, split; exact as logical);
%   - the intervals are the structs ci95.lo, ci95.hi of the crate's
%     *_ci_lo, *_ci_hi;
%   - settings by MATLAB's names: preset_name and model_class are the
%     stage's network (the crate's mc_preset_name, mc_model_class; its root
%     preset_name is the run's); lean is logical;
%   - THE FILE NAME. MATLAB's run_tag and timestamp are the time the stage
%     saved, a property of the run and not a result. The crate's file has
%     no such time, so the HDF5 file's modification time stands for it
%     (local time, yyyymmdd_HHMMSS, as datestr(now) gives MATLAB's). An
%     earlier import's file in the folder is removed first, so the folder
%     holds one (the figure takes the newest).
% Left out: the probe reservoir's description in settings (f, tau_d, S_c,
% S_a, activation, std_zero_floor, cell_type_names, c, tau_a,
% synapse_config). They describe the preset the crate's preset_name names
% and no figure reads them; rust_import_tol_settings excludes them by name.
% With a per-neuron tau_d (root attribute tau_d_spread): settings.tau_d_spread
% and results_all.tau_d_vector, the realized values of each trial (n x
% n_trials), as MATLAB's stage saves them since 2026-12-18 (item 14).
% What the crate's file has and MATLAB's has not (seconds, the medians, the
% cumulative curves, stats/pair, the root attributes of the format) is not
% imported.
%
% See also: import_rust_run, h5_tree_read, run_memory_capacity, fig_memory_capacity

arguments
    run_dir (1,:) char
    h5_files (1,:) cell
end
FOLDER = 'memory_capacity';
ROW = {'^delay_s$', '^summary/(MC|H)_(mean|sem|ci_lo|ci_hi)$'};
R = h5_tree_read(h5_files{1}, '/', 'row', ROW);
need(R, {'mc_preset_name', 'mc_model_class', 'level_of_chaos', 'ode_solver', 'sigma_u_noise', 'lean', ...
    'u_f_cutoff', 'u_alpha', 'T_wash', 'T_train', 'T_test', 'd_max', 'd_max_eff'}, h5_files{1});

listing = dir(h5_files{1});
timestamp = datestr(listing.datenum, 'yyyymmdd_HHMMSS'); %#ok<DATST>
run_tag = sprintf('MC_%s_%s_trials%d', R.input_type, timestamp, R.n_trials);

s = struct();
s.preset_name = R.mc_preset_name;
s.run_mode = R.run_mode;
s.model_class = R.mc_model_class;
s.n = R.n;
s.fs = R.fs;
s.level_of_chaos = R.level_of_chaos;
s.ode_solver = R.ode_solver;
s.sigma_u_noise = R.sigma_u_noise;
s.T_wash = R.T_wash;  s.T_train = R.T_train;  s.T_test = R.T_test;
s.T_wash_sec = R.T_wash_sec;  s.T_train_sec = R.T_train_sec;
s.T_test_sec = R.T_test_sec;
s.d_max = R.d_max;  s.d_max_sec = R.d_max_sec;
s.d_max_eff = R.d_max_eff;
s.delay_s = R.delay_s;
s.input_type = R.input_type;
s.T_hold = R.T_hold;  s.hold_len = R.hold_len;
s.u_f_cutoff = R.u_f_cutoff;  s.u_alpha = R.u_alpha;
s.readout_signal = R.readout_signal;
s.n_trials = R.n_trials;
s.R2_threshold_for_horizon = R.R2_threshold_for_horizon;
s.n_boot = R.n_boot;
s.n_perm_max = R.n_perm_max;  s.perm_exact_max_N = R.perm_exact_max_N;
s.seed_net_base = R.seed_net_base;  s.seed_stim_base = R.seed_stim_base;
if R.lean; s.lean = true; end
% A run with a dendritic time constant per neuron (the crate's root
% attribute tau_d_spread, the bundle's cfg.tau_d_spread): MATLAB's stage
% then saves the setting and each trial's realized values, n x n_trials
% (the crate writes them [trial][neuron]: transposed here, no arithmetic).
with_tau_d = isfield(R, 'tau_d_spread');
if with_tau_d; s.tau_d_spread = reshape(R.tau_d_spread, 1, []); end

S = R.summary;
R2_mean = S.R2_mean;
if size(R2_mean, 1) == 1; R2_mean = R2_mean(:); end        % squeeze of 1 x 1 x D, as MATLAB's stage gives it
labels = strsplit(R.stats.pairs, ',');
stats = struct('pair', labels, 'mean_diff', num2cell(R.stats.mean_diff(:)'), ...
    'p_perm', num2cell(R.stats.p_perm(:)'), 'n_patterns', num2cell(R.stats.n_patterns(:)'), ...
    'exact', num2cell(logical(R.stats.exact(:)')), 'cohens_dz', num2cell(R.stats.cohens_dz(:)'));

results_all = struct();
results_all.run_tag = run_tag;
results_all.timestamp = timestamp;
results_all.settings = s;
results_all.conditions = strsplit(R.conditions, ',');
results_all.seeds = table(R.seed_net(:), R.seed_stim(:), 'VariableNames', {'seed_net', 'seed_stim'});
results_all.MC_trials = R.MC_trials;
results_all.H_trials = R.H_trials;
results_all.R2_trials = R.R2_trials;
if with_tau_d; results_all.tau_d_vector = R.tau_d.'; end
results_all.summary = struct( ...
    'MC_mean', S.MC_mean, 'MC_sem', S.MC_sem, 'MC_ci95', struct('lo', S.MC_ci_lo, 'hi', S.MC_ci_hi), ...
    'H_mean',  S.H_mean,  'H_sem',  S.H_sem,  'H_ci95',  struct('lo', S.H_ci_lo, 'hi', S.H_ci_hi), ...
    'R2_mean', R2_mean, 'R2_ci95', struct('lo', S.R2_ci_lo, 'hi', S.R2_ci_hi), 'stats', stats);

out_dir = fullfile(run_dir, FOLDER);
if ~isfolder(out_dir); mkdir(out_dir); end
old = dir(fullfile(out_dir, 'MC_*_results.mat'));             % an earlier import's (import_rust_run refuses others)
for k = 1:numel(old); delete(fullfile(old(k).folder, old(k).name)); end
name = [run_tag '_results.mat'];
save(fullfile(out_dir, name), 'results_all', '-v7.3');
files = {[FOLDER '/' name]};
end

function need(R, fields, file)
missing = fields(~isfield(R, fields));
if ~isempty(missing)
    error('rust_import_memory_capacity:Missing', ['The crate''s file %s lacks %s: it was written by a crate ' ...
        'older than this importer.'], file, strjoin(missing, ', '));
end
end
