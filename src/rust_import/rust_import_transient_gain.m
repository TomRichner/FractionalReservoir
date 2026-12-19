function files = rust_import_transient_gain(run_dir, h5_files)
%RUST_IMPORT_TRANSIENT_GAIN The crate's transient_gain stage as the two files MATLAB's stage writes.
%
%   files = rust_import_transient_gain(run_dir, h5_files)
%
%   run_dir    the run folder
%   h5_files   the crate's file, absolute:
%              <run_dir>/transient_gain/transient_gain.h5
%   files      what was written, relative to run_dir:
%              transient_gain/transient_gain_data.mat and transient_gain_trials.mat
%
% Writes what run_transient_gain saves (-v7.3, as it saves them):
%   transient_gain_data.mat    results, cond_names, condition_titles, settings
%   transient_gain_trials.mat  R (one trial struct per condition and seed,
%                              with its samples), trial_cond, trial_seed,
%                              cond_names, P
% so that draw_margin_and_gain (Figure 5 F) and local_lyapunov's worst-case
% input step (local_lyapunov_run_setup) read an imported run as they read
% MATLAB's own.
%
% NOTHING IS COMPUTED HERE. Every number is the crate's; what changes is
% where it sits and how it is typed:
%   - results(i).samples is n x 1, the samples of every seed one after
%     another, as the crate lists them; each sample's arrays are cut out of
%     the crate's [sample][variant][...] datasets: G_* variants x reports,
%     G_max and the others 1 x variants, cos_opt split by the root
%     attribute directions into cos_opt_ei_diff, cos_opt_ei_sum and
%     align_opt_lyap, v_opt by variant into v_opt_active and
%     v_opt_frozen_x (columns); the report grid, which the crate holds
%     once per condition, is every sample's t;
%   - a sample's kind is the name of the crate's code (root attribute
%     kinds), its seeds the row of the condition's trial_seeds whose first
%     seed is the sample's;
%   - results(i).trials is 1 x seeds; a trial's LLE, K_used,
%     frac_local_positive and mean_positive_excursion_s are columns of the
%     crate's trial_lya by the names of lya_measures;
%   - the trials file's R holds the trials of every condition and seed,
%     condition fastest (MATLAB's ndgrid order), each with its samples;
%     P is the stage's settings by the names run_transient_gain gives them;
%   - condition_titles and results.title are the stage's display text,
%     looked up by name (rust_import_condition_titles);
%   - settings.n is the preset's size (the crate's root preset_n), the
%     trials' n the run's.
%
% WHAT THE CRATE DOES NOT HAVE and is left out (properties of a MATLAB
% run): settings.n_workers, settings.minutes and P.verbose. What the crate
% has and MATLAB's files not (the medians of the figure's table, the
% sampled rows, frozen_full's directions) is not imported.
%
% See also: import_rust_run, h5_group_attrs, h5_group_datasets, run_transient_gain

arguments
    run_dir (1,:) char
    h5_files (1,:) cell
end
FOLDER = 'transient_gain';
file = h5_files{1};
G = h5_group_attrs(file, '/');
cond_names = rust_import_text_list(G.conditions);
titles = rust_import_condition_titles(cond_names, 'manuscript_style');
variants = rust_import_text_list(G.variants);
directions = rust_import_text_list(G.directions);
gains = rust_import_text_list(G.gains);
kinds = rust_import_text_list(G.kinds);
measures = rust_import_text_list(G.lya_measures);
ia = find(strcmp(variants, 'active'));
ix = find(strcmp(variants, 'frozen_x'));
n_cond = numel(cond_names);
% A run with a dendritic time constant per neuron (the plan's tau_d_spread,
% the bundle's cfg.tau_d_spread): MATLAB's stage then saves each trial's
% realized values and the setting, and nothing of either otherwise.
with_tau_d = isfield(G, 'tau_d_spread');

results = struct('name', cond_names, 'title', titles, 'trials', [], 'samples', [], 'n_onset_found', NaN, ...
    'n_quiet_found', NaN, 'N', NaN, 'n', NaN);
by_trial = cell(n_cond, G.n_seeds);                       % trials with their samples
for i = 1:n_cond
    g = ['/' cond_names{i}];
    A = h5_group_attrs(file, g);
    D = h5_group_datasets(file, g);
    n_s = numel(D.sample_t);
    samples = cell(n_s, 1);
    for s = 1:n_s
        seeds = D.trial_seeds(D.trial_seeds(:, 1) == D.sample_seed(s), :);
        smp = struct('t_sample', D.sample_t(s), 'kind', kinds{D.sample_kind(s) + 1}, 'seeds', seeds(1, :), ...
            'local_rate_at_sample', D.local_rate_at_sample(s), 't', D.t.');
        for k = 1:numel(gains)
            smp.(gains{k}) = reshape(D.(gains{k})(s, :, :), numel(variants), []);
        end
        smp.G_max = D.G_max(s, :);
        smp.t_peak = D.t_peak(s, :);
        smp.align_opt_lyap = D.cos_opt(s, :, strcmp(directions, 'lyap'));
        smp.cos_opt_ei_diff = D.cos_opt(s, :, strcmp(directions, 'ei_diff'));
        smp.cos_opt_ei_sum = D.cos_opt(s, :, strcmp(directions, 'ei_sum'));
        smp.frac_E_opt = D.frac_E_opt(s, :);
        smp.participation_opt = D.participation_opt(s, :);
        smp.v_opt_active = reshape(D.v_opt(s, ia, :), [], 1);
        smp.v_opt_frozen_x = reshape(D.v_opt(s, ix, :), [], 1);
        smp.lyap_block_fracs = D.lyap_block_fracs(s, :);
        smp.alpha_xx = D.alpha_xx(s);
        smp.omega_xx = D.omega_xx(s);
        smp.alpha_full = D.alpha_full(s);
        smp.seconds = D.sample_seconds(s);
        samples{s} = smp;
    end
    samples = vertcat(samples{:});
    n_tr = size(D.trial_seeds, 1);
    trials = cell(1, n_tr);
    for t = 1:n_tr
        lya = @(name) D.trial_lya(t, strcmp(measures, name));
        trial = struct('seeds', D.trial_seeds(t, :), 'N', A.n_state, 'n', A.n, 'LLE', lya('LLE'), ...
            'K_used', lya('K_used'), 'frac_local_positive', lya('frac_local_positive'), ...
            'mean_positive_excursion_s', lya('mean_positive_excursion_s'), 'n_onset_found', D.trial_n_onset_found(t), ...
            'n_quiet_found', D.trial_n_quiet_found(t), 'n_onset_used', D.trial_n_onset_used(t), ...
            'n_quiet_used', D.trial_n_quiet_used(t), 'sigma_u_noise', A.sigma_u_noise, 'ode_solver', G.ode_solver, ...
            'run_seconds', D.trial_run_seconds(t), 'seconds', D.trial_seconds(t));
        if with_tau_d; trial.tau_d_vector = D.trial_tau_d(t, :).'; end
        trials{t} = trial;
        trial.samples = samples(arrayfun(@(x) x.seeds(1) == D.trial_seeds(t, 1), samples));
        by_trial{i, t} = trial;
    end
    results(i).trials = [trials{:}];
    results(i).samples = samples;
    results(i).n_onset_found = A.n_onset_found;
    results(i).n_quiet_found = A.n_quiet_found;
    results(i).N = A.n_state;
    results(i).n = A.n;
end
condition_titles = titles; %#ok<NASGU>
settings = struct('preset_name', G.preset_name, 'run_mode', G.fracres_mode, 'model_class', G.model_class, ...
    'n', G.preset_n, 'n_override', G.n_override, 'T', G.T, 'lya_T_interval', G.lya_T_interval.', ...
    'lya_warmup', G.lya_warmup, 'lya_dt', G.lya_dt, 'K', G.K, 'K_max', G.K_max, 'fs', G.fs, 'n_seeds', G.n_seeds, ...
    'n_regular', G.n_regular, 'n_excursion', G.n_excursion, 'horizon_s', G.horizon_s, 'report_dt', G.report_dt, ...
    'min_pos_segments', G.min_pos_segments, 'min_quiet_segments', G.min_quiet_segments, ...
    'dir_warmup_s', G.dir_warmup_s, 'sample_window', G.sample_window.', 'variants', {variants}, ...
    'directions', {directions});
if with_tau_d; settings.tau_d_spread = reshape(G.tau_d_spread, 1, []); end

% The trials file: condition fastest.
[trial_cond, trial_seed] = ndgrid(1:n_cond, 1:G.n_seeds);
trial_cond = trial_cond(:);
trial_seed = trial_seed(:);
R = cell(numel(trial_cond), 1);
for k = 1:numel(trial_cond); R{k} = by_trial{trial_cond(k), trial_seed(k)}; end %#ok<NASGU>
P = struct('preset_name', G.preset_name, 'T', G.T, 'T_range', [0 G.T], 'lya_T_interval', G.lya_T_interval.', ...
    'lya_warmup', G.lya_warmup, 'lya_dt', G.lya_dt, 'K', G.K, 'K_max', G.K_max, 'fs', G.fs, ...
    'ode_solver', G.ode_solver, 'n_override', G.n_override, 'horizon', G.horizon_s, 'report_dt', G.report_dt, ...
    'n_regular', G.n_regular, 'n_exc', G.n_excursion, 'min_pos', G.min_pos_segments, ...
    'min_quiet', G.min_quiet_segments, 'dir_warmup', G.dir_warmup_s, 'variants', {variants}, ...
    't_lo', G.sample_window(1), 't_hi', G.sample_window(2));
if with_tau_d; P.tau_d_spread = reshape(G.tau_d_spread, 1, []); end

out_dir = fullfile(run_dir, FOLDER);
if ~isfolder(out_dir); mkdir(out_dir); end
save(fullfile(out_dir, 'transient_gain_trials.mat'), 'R', 'trial_cond', 'trial_seed', 'cond_names', 'P', '-v7.3');
save(fullfile(out_dir, 'transient_gain_data.mat'), 'results', 'cond_names', 'condition_titles', 'settings', '-v7.3');
files = {[FOLDER '/transient_gain_data.mat'], [FOLDER '/transient_gain_trials.mat']};
end
