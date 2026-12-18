function files = rust_import_numerics(run_dir, h5_files)
%RUST_IMPORT_NUMERICS The crate's numerics stage as the file MATLAB's run_numerics_verification writes.
%
%   files = rust_import_numerics(run_dir, h5_files)
%
%   run_dir    the run folder
%   h5_files   the crate's file, absolute: <run_dir>/numerics/numerics.h5
%   files      what was written, relative to run_dir:
%              numerics_verification/numerics_verification_data.mat
%
% Writes the five variables of run_numerics_verification (results,
% cond_names, condition_titles, settings, verdict; -v7.3, as the stage
% saves them), field for field in the stage's order, so that
% fig_numerics_verification (S3, through fig_supp2_grouped) reads an
% imported run as it reads MATLAB's own.
%
% NOTHING IS COMPUTED HERE. Every number is the crate's; what changes is
% where it sits, what it is called and how it is typed:
%   - names: the crate's lle, local, spectrum, n_state, le_start,
%     err_total_<s>, err_rms_<s>, steps_short, families are MATLAB's LLE,
%     local_lya or local_LE_spectrum_t, LE_spectrum, N_sys_eqs, LE_start,
%     err_<s>_total, err_<s>_rms, seg_short_steps, block_names;
%   - order: the crate's groups come back alphabetically (rates '1600',
%     '400', '800'; trial_10 before trial_2): the rates are read in the
%     order of the root's fs_ladder and the trials by their number, the
%     conditions in the order of the root's conditions;
%   - values the crate writes once that MATLAB repeats: seg_long (root) in
%     every rate's struct, T_small (root) as every qr trial's T_range,
%     n_small, h_jac (root) and n_state_small (the condition's) in every
%     Jacobian check, n_trials_* (root) in every summary;
%   - the Jacobian checks are the crate's columns as a 1 x n_jac struct
%     array; the neurons each left out are the crate's one list of all of
%     them, cut by the counts n_excluded, as a row each;
%   - indices count from 1 (qr's start_col, the excluded neurons:
%     h5_tree_read 'index'); D_KY_resolved, L_within_scatter and all_pass
%     are logical; seeds, the ladder, the windows, block_names and the
%     summaries' series are rows, the series of a run columns (L's t too:
%     pd.t is a column, which the field map had as a row);
%   - noisy is [] where the crate wrote no group (a preset without noise).
%
% Not written, as the crate does not state them: settings.n_workers and
% settings.minutes (properties of MATLAB's run, which no figure reads).
% What the crate's file has and MATLAB's has not (the groups figure/, the
% root's format, stage, generator, n_override, trace_stats, the columns
% row of the Jacobian checks, steps_long, every condition's all_pass) is
% not imported.
%
% See also: import_rust_run, h5_tree_read, run_numerics_verification, fig_numerics_verification

arguments
    run_dir (1,:) char
    h5_files (1,:) cell
end
FOLDER = 'numerics_verification';
FILE = 'numerics_verification_data.mat';
file = h5_files{1};
A = h5_group_attrs(file, '/');
cond_names = rust_import_text_list(A.conditions);
condition_titles = rust_import_text_list(A.condition_titles);
ladder = reshape(A.fs_ladder, 1, []);

rows = cell(1, numel(cond_names));
for i = 1:numel(cond_names)
    c = cond_names{i};
    C = h5_group_attrs(file, ['/' c]);
    r = struct('name', c, 'title', C.title);
    r.reshoot = reshoot_trials(file, c, A, ladder);
    L = h5_tree_read(file, ['/' c '/lle'], 'row', {'(^|/)seeds$'});
    r.lle = trials(L, A.n_trials_lle, @(T) struct('seeds', T.seeds, 'ode45', lle_run(T.ode45), 'sra1', lle_run(T.sra1)));
    Q = h5_tree_read(file, ['/' c '/qr'], 'row', {'(^|/)seeds$'}, 'index', {'/qr/start_col$'}, 'logical', {'/D_KY_resolved$'});
    r.qr = trials(Q, A.n_trials_lle, @(T) qr_trial(T, A));
    r.jacobian = jacobian_checks(file, c, A, C);
    r.summary = summary(file, c, A, r);
    rows{i} = r;
end
results = [rows{:}];

acceptance = struct('fixed_on', A.acceptance_fixed_on, 'A_slope_free_min', A.A_slope_free_min, ...
    'B_slope_noisy_min', A.B_slope_noisy_min, 'L_abs_diff_max', A.L_abs_diff_max, ...
    'L_within_scatter', logical(A.L_within_scatter), 'C_benettin_qr_max', A.C_benettin_qr_max, ...
    'C_topk_qr_max', A.C_topk_qr_max, 'J_rel_fro_max', A.J_rel_fro_max, 'J_eig_err_max', A.J_eig_err_max, ...
    'amendments', {rust_import_text_list(A.acceptance_amendments)});
settings = struct('preset_name', A.preset_name, 'run_mode', A.run_mode, 'model_class', A.model_class, 'n', A.n, ...
    'sigma_u_noise', A.sigma_u_noise, 'fs_ladder', ladder, 'fs_noisy_ref', A.fs_noisy_ref, 'ref_tol', A.ref_tol, ...
    'seg_long', A.seg_long, 'seg_short_steps', A.seg_short_steps, 'T_free', A.T_free, 'win_free', row(A.win_free), ...
    'T_noisy', A.T_noisy, 'win_noisy', row(A.win_noisy), 'T_lle', A.T_lle, 'fs_lle', A.fs_lle, 'n_small', A.n_small, ...
    'T_small', row(A.T_small), 'lya_small_warmup', A.lya_small_warmup, 'K_small', A.K_small, ...
    'max_restarts', A.max_restarts, 'block_names', {rust_import_text_list(A.families)}, ...
    'n_trials_reshoot', A.n_trials_reshoot, 'n_trials_lle', A.n_trials_lle, 'n_jac', A.n_jac, 'h_jac', A.h_jac, ...
    'jac_kink_margin', A.jac_kink_margin, 'acceptance', acceptance);

per = cell(1, numel(cond_names));
for i = 1:numel(cond_names)
    V = h5_group_attrs(file, ['/' cond_names{i} '/verdict']);
    p = struct('name', cond_names{i});
    for X = {'A', 'B', 'L', 'C', 'J'}
        p.(X{1}) = struct('value', row(V.([X{1} '_value'])), 'threshold', V.([X{1} '_threshold']), ...
            'pass', V.([X{1} '_pass']), 'text', V.([X{1} '_text']));
    end
    per{i} = p;
end
verdict = struct('fixed_on', A.acceptance_fixed_on, 'amendments', {rust_import_text_list(A.acceptance_amendments)}, ...
    'conditions', {cond_names}, 'per_condition', [per{:}], 'all_pass', logical(A.all_pass));

out_dir = fullfile(run_dir, FOLDER);
if ~isfolder(out_dir); mkdir(out_dir); end
save(fullfile(out_dir, FILE), 'results', 'cond_names', 'condition_titles', 'settings', 'verdict', '-v7.3');
files = {[FOLDER '/' FILE]};
end

%% ------------------------------------------------------------------------
function S = trials(G, n, make)
% The groups trial_1 ... trial_n of G, in that order, each made into a
% struct by MAKE, as a 1 x n struct array.
rows = cell(1, n);
for k = 1:n
    name = sprintf('trial_%d', k);
    if ~isfield(G, name)
        error('rust_import_numerics:Trial', 'The crate''s file lacks %s.', name);
    end
    rows{k} = make(G.(name));
end
S = [rows{:}];
end

function T = reshoot_trials(file, c, A, ladder)
% Sub-experiments A and B: per trial its seeds and one struct per rate of
% the ladder, without noise and with ([] where the crate has no group).
rows = cell(1, A.n_trials_reshoot);
for k = 1:A.n_trials_reshoot
    g = sprintf('/%s/reshoot/trial_%d', c, k);
    G = h5_group_attrs(file, g);
    t = struct('seeds', row(G.seeds), 'free', [], 'noisy', []);
    info = h5info(file, g);
    kinds = arrayfun(@(x) x.Name(find(x.Name == '/', 1, 'last') + 1:end), info.Groups, 'UniformOutput', false);
    for kind = {'free', 'noisy'}
        if ~ismember(kind{1}, kinds); continue; end
        rates = cell(1, numel(ladder));
        for j = 1:numel(ladder)
            R = h5_tree_read(file, sprintf('%s/%s/%d', g, kind{1}, ladder(j)), 'row', {'^(block_rms|err_rms_short|err_rms_long)$'});
            rates{j} = struct('fs', R.fs, 'seg_short_steps', R.steps_short, 'seg_long', A.seg_long, ...
                'block_rms', R.block_rms, ...
                't_short', R.t_short, 'err_short', R.err_short, 'err_short_total', R.err_total_short, ...
                'err_short_rms', R.err_rms_short, 'err_short_total_rms', R.err_short_total_rms, ...
                't_long', R.t_long, 'err_long', R.err_long, 'err_long_total', R.err_total_long, ...
                'err_long_rms', R.err_rms_long, 'err_long_total_rms', R.err_long_total_rms);
        end
        t.(kind{1}) = [rates{:}];
    end
    rows{k} = t;
end
T = [rows{:}];
end

function s = lle_run(R)
% One integrator's run of sub-experiment L.
s = struct('LLE', R.lle, 't_lya', R.t_lya, 'local_lya', R.local, 't', R.t, 'x_examples', R.x_examples, ...
    'mean_rate', R.mean_rate, 'seconds', R.seconds);
end

function s = qr_trial(T, A)
% One trial of sub-experiment C.
B = T.benettin; Q = T.qr; K = T.topk;
s = struct('seeds', T.seeds, 'n', T.n, 'T_range', row(A.T_small), ...
    'benettin', struct('LLE', B.lle, 't_lya', B.t_lya, 'local_lya', B.local, 'seconds', B.seconds), ...
    'qr', struct('LE_spectrum', Q.spectrum, 't_lya', Q.t_lya, 'local_LE_spectrum_t', Q.local, ...
        'start_col', Q.start_col, 'local_start', Q.local_start, 'LE_start', Q.le_start, 'N_sys_eqs', Q.n_state, ...
        'seconds', Q.seconds), ...
    'topk', struct('LE_spectrum', K.spectrum, 'LLE', K.lle, 'K', K.K, 'h_KS', K.h_KS, 'h_KS_bits', K.h_KS_bits, ...
        'n_positive', K.n_positive, 'D_KY', K.D_KY, 'D_KY_resolved', K.D_KY_resolved, 'cond_max', K.cond_max, ...
        't_lya', K.t_lya, 'local_LE_spectrum_t', K.local, 'seconds', K.seconds), ...
    'start_vector', T.start_vector, 'start_vector_how', T.start_vector_how);
end

function J = jacobian_checks(file, c, A, C)
% Sub-experiment J: the crate's columns, one struct per check.
G = h5_tree_read(file, ['/' c '/jacobian'], 'row', {'^seeds$'}, 'index', {'^excluded$'});
counts = G.n_excluded;
last = cumsum(counts);
rows = cell(1, numel(G.t));
for k = 1:numel(G.t)
    excluded = reshape(G.excluded(last(k) - counts(k) + 1:last(k)), 1, []);
    rows{k} = struct('seeds', G.seeds, 'n', A.n_small, 'N', C.n_state_small, 't', G.t(k), 'h', A.h_jac, ...
        'max_abs_err', G.max_abs_err(k), 'rel_fro_err', G.rel_fro_err(k), 'eig_err', G.eig_err(k), ...
        'n_excluded', counts(k), 'excluded_rows', excluded, 'seconds', G.seconds(k));
end
J = [rows{:}];
end

function S = summary(file, c, A, r)
% The per-trial scalars (summarise), the seeds as the trials hold them.
G = h5_tree_read(file, ['/' c '/summary']);
S = struct('n_trials_lle', A.n_trials_lle, 'n_trials_reshoot', A.n_trials_reshoot, ...
    'seeds_lle', vertcat(r.lle.seeds), 'seeds_reshoot', vertcat(r.reshoot.seeds));
for f = {'lle_ode45', 'lle_sra1', 'qr_benettin', 'qr_lambda1', 'topk_lambda1'}
    S.(f{1}) = row(G.(f{1}));
end
S.topk_hKS = row(G.topk_hKS);
S.fs_paper = G.fs_paper;
for f = {'err_free_paper', 'slope_free', 'err_noisy_paper', 'slope_noisy'}
    S.(f{1}) = row(G.(f{1}));
end
S.jac_rel_fro_max = G.jac_rel_fro_max;
S.jac_eig_err_max = G.jac_eig_err_max;
S.jac_excluded_total = G.jac_excluded_total;
end

function v = row(v)
v = reshape(v, 1, []);
end
