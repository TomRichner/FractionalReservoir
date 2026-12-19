% test_tau_d_spread_stages.m - A dendritic time constant per neuron through the analysis stages:
% the stages that run with it, and the stages that refuse it.
%
% The bundle's setting is cfg.tau_d_spread (bundle_tau_d_spread), off in every
% config. tau_d_spread_stage_table is the one list of which stages run a
% network with it ("opened") and which wait for a definition that is Tom's
% (docs/TAU_D_SPREAD_DEFINITIONS.md of FractionalReservoirRust; each refusal
% names its items).
%
% Checks:
%   A. The setting and the table: off for an absent, empty or zero value
%      (no model argument at all); a bad value is refused; the table names
%      every stage of paper_stage_names and its opt-in stages once, and the
%      opened ones are the six of the first part and the three memory stages.
%   B. Refusals. tau_d_spread_refuse names the stage and its items for every
%      stage that is not opened, and will not refuse an opened one; every
%      opt-in plan function of a stage that is not opened raises
%      tau_d_spread:NeedsDefinition for a config with the setting on and is
%      silent about it with the setting off; run_all_paper_analyses refuses
%      a bundle that sets it and selects such a stage, before any compute
%      (no run directory is made); require_one_tau_d passes a scalar and
%      refuses a vector, and every arithmetic site that reads one time
%      constant calls it (read from the files' text: a network with a
%      spread cannot be handed to those stages without a preset that
%      carries one, which no preset does); eigdens_run_measures refuses a
%      run with a vector tau_d; frozen_gain_disk_at_states keeps refusing by
%      default and with 'nan' saves tau_d = NaN and the reason.
%   C. The opened stages at a tiny size, each run with the spread off, with
%      a spread of exactly 0 and with 0.1: off and 0 save the same thing
%      (every field equal, wall times apart), and no field that belongs to
%      the option; 0.1 gives finite results that differ from the run
%      without, the realized values saved (n x 1, positive, not all equal,
%      THE SAME for every condition of a network: the draw is the network
%      seed's), and settings.tau_d_spread.
%        eig_heatmap           with disk_gains: the disk's tau_d is NaN and
%                              says why (the one quantity that waits)
%        transient_gain
%        local_lyapunov        with the spectra along the run: the same for
%                              its disk_by_cond
%        paper_illustrations   a copy of the stage with the two size edits
%                              of make_rust_import_reference; the network
%                              gets the spread, the single neuron does not
%        uncoupled_reference   through its plan (cfg.tau_d_spread)
%        sweeps                the run context (resolve_run_context) into
%                              a ParamSpaceAnalysis2 of one axis, and
%                              run_all_analyses' manifest
%   D. Properties, on a small network of the bundle's preset with a spread
%      of 0.3:
%        1. the dendritic block of compute_Jacobian_fast is
%           diag(1 ./ tau_i) (W diag(d) - I), with W, the frozen gains d
%           and tau_i taken from the model and nothing from the Jacobian
%           code; so the spectral and numerical abscissae
%           jacobian_spectra_at_states returns are those of that matrix
%           (what eig_heatmap and local_lyapunov save);
%        2. the transient gain: the frozen_x propagator against
%           expm(Jxx t) of that independent matrix, and the frozen_full
%           propagator against expm(J_fd t) with the FINITE-DIFFERENCE
%           Jacobian of the per-neuron dynamics (Heun's error at the
%           stage's step is the tolerance);
%        3. uncoupled neurons: with the recurrent weights at 1e-4 of the
%           preset's and no adaptation, lambda_1 of the uncoupled_reference
%           stage is -1 / max(tau_i) of each network (rebuilt from the
%           job's seeds), not -1 / tau_d: item 15 of the definitions
%           document, which predicts it.
%        3b. (item 12) a silenced neuron's eigenvalue of the FULL Jacobian
%           is its own -1/tau_i, exactly: the spike at -1/tau_d is a band.
%   E. Item 12 in the figure (Tom's decisions of 2026-12-18 from here on):
%      fig_eig_real_histogram on local_lyapunov's spectra with a spread
%      draws the disk at the NOMINAL tau_d (frozen_gain_disk_at_states saves
%      it, with tau_d_nominal), with numbers where there were NaN, and its
%      table says "nominal" and names the band; without a spread neither.
%   F. Item 14, the memory stages: the reservoir (a spread of 0 is none; the
%      noise per neuron; the default hold and the release filter at the
%      nominal tau_d, the lean and the full path agreeing); memory_capacity
%      and mc_example through their lines at a tiny size
%      (rust_import_ref_*), mc_gain_sweep through its plan, each off, 0 and
%      0.1. Item 1: the stages outside the paper's scope are refused with
%      tau_d_spread:OutsideScope.
%
% About two minutes. Prints PASS/FAIL per check and a final banner. Assumes
% setup_paths. No pool is needed (the stages' parfor loops run in the
% client, or in the session's pool when it holds one).
%
% See also: tau_d_spread_stage_table, bundle_tau_d_spread, stage_tau_d_args,
%           tau_d_spread_refuse, require_one_tau_d, test_SRNNCellTypePairs_tau_d

fprintf('=== Testing the tau_d spread through the analysis stages ===\n\n');
all_passed = true;
ID = 'tau_d_spread:NeedsDefinition';
cfg0 = mu7chain_AC_config('essential', '3cond');
cfg0.verbose = 'near-none';
P = cfg0.preset_name;
CONDS = {'no_adaptation', 'sfa3_stdc2'};
OPENED = {'sweeps', 'paper_illustrations', 'uncoupled_reference', 'eig_heatmap', 'transient_gain', 'local_lyapunov', ...
    'memory_capacity', 'mc_example', 'mc_gain_sweep'};
SCOPE_ID = 'tau_d_spread:OutsideScope';   % item 1, decided 2026-12-18: the scope keeps one time constant
SPREAD = 0.1;
work = tempname; mkdir(work);
cleanup = onCleanup(@() rmdir(work, 's'));
guard = with_graphics_defaults('DefaultFigureVisible', 'off');

%% A. The setting and the table
all_passed = check('off: absent, empty and zero give no model argument', ...
    isempty(bundle_tau_d_spread(struct())) && isempty(bundle_tau_d_spread(struct('tau_d_spread', []))) && ...
    isempty(bundle_tau_d_spread(struct('tau_d_spread', 0))) && isempty(bundle_tau_d_spread(struct('tau_d_spread', [0 0]))) && ...
    isempty(stage_tau_d_args([], 't')) && isempty(stage_tau_d_args(0, 't'))) && all_passed;
all_passed = check('on: the value as given, and the model argument', ...
    isequal(bundle_tau_d_spread(struct('tau_d_spread', 0.1)), 0.1) && ...
    isequal(stage_tau_d_args([0.1; 0], 't'), {'tau_d_spread', [0.1 0]})) && all_passed;
all_passed = check('a negative, NaN, complex or non-numeric value is refused', ...
    throws_id(@() stage_tau_d_args(-0.1, 't'), 't:BadTauDSpread') && throws_id(@() stage_tau_d_args(NaN, 't'), 't:BadTauDSpread') && ...
    throws_id(@() stage_tau_d_args(1i, 't'), 't:BadTauDSpread') && throws_id(@() stage_tau_d_args('x', 't'), 't:BadTauDSpread') && ...
    throws_id(@() bundle_tau_d_spread(struct('tau_d_spread', -1)), 'bundle_tau_d_spread:BadTauDSpread')) && all_passed;
T = tau_d_spread_stage_table();
[stages, ~, opt_in] = paper_stage_names();
bundle_stages = [stages, opt_in];
all_passed = check('the table names every stage of the bundle once', ...
    isempty(setdiff(bundle_stages, {T.name})) && numel(unique({T.name})) == numel(T)) && all_passed;
all_passed = check(sprintf('the opened stages are the %d, and each other one names its items and what it computes', numel(OPENED)), ...
    isequal(sort({T([T.opened]).name}), sort(OPENED)) && ...
    all(arrayfun(@(r) r.opened || (~isempty(r.items) && all(r.items >= 1 & r.items <= 16) && ~isempty(r.what)), T))) && all_passed;

%% B. Refusals
waiting = T(~[T.opened]);
ok = true;
n_scope = 0;
for k = 1:numel(waiting)
    msg = message_of(@() tau_d_spread_refuse(waiting(k).name));
    if isequal(waiting(k).items, 1)
        % Item 1 is decided: the scope's refusal, which says so.
        n_scope = n_scope + 1;
        ok = ok && throws_id(@() tau_d_spread_refuse(waiting(k).name), SCOPE_ID) && contains(msg, ['''' waiting(k).name '''']) && ...
            contains(msg, 'scope keeps one time constant') && contains(msg, 'item 1 of docs/TAU_D_SPREAD_DEFINITIONS.md') && ...
            contains(msg, 'decided by Tom') && ~contains(msg, 'Until he has');
    else
        ok = ok && throws_id(@() tau_d_spread_refuse(waiting(k).name), ID) && contains(msg, ['''' waiting(k).name '''']) && ...
            contains(msg, 'Tom''s') && contains(msg, 'TAU_D_SPREAD_DEFINITIONS.md') && ...
            all(arrayfun(@(i) ~isempty(regexp(msg, sprintf('items? [0-9, ]*\\<%d\\>', i), 'once')), waiting(k).items));
    end
end
all_passed = check(sprintf(['each of the %d stages that do not run with it is refused with its stage and its items ' ...
    '(%d outside the scope of item 1, decided)'], numel(waiting), n_scope), ok) && all_passed;
all_passed = check('item 1: concept_examples, burst_mode, ied_stim_blocks and numerics keep one time constant (the scope''s refusal)', ...
    all(cellfun(@(st) throws_id(@() tau_d_spread_refuse(st), SCOPE_ID), {'concept_examples', 'burst_mode', 'ied_stim_blocks', 'numerics'}))) && all_passed;
all_passed = check('an opened stage is not refused, and an unknown one is an error of the table', ...
    throws_id(@() tau_d_spread_refuse('eig_heatmap'), 'tau_d_spread:Opened') && ...
    throws_id(@() tau_d_spread_refuse('no_such_stage'), 'tau_d_spread:UnknownStage')) && all_passed;

on = cfg0; on.tau_d_spread = SPREAD;
registry = paper_opt_in_stages();
ok = true; n_plans = 0;
for k = 1:numel(registry)
    row = T(strcmp({T.name}, registry(k).name));
    if row.opened; continue; end
    n_plans = n_plans + 1;
    ok = ok && refused(@() registry(k).plan(on)) && ~refused(@() registry(k).plan(cfg0));
end
all_passed = check(sprintf('the %d opt-in plan functions of stages that wait refuse the setting, and only when it is on', n_plans), ok) && all_passed;

run_dir = fullfile(work, 'bundle_refused');
on_bundle = on; on_bundle.run_dir = run_dir;
msg = message_of(@() run_all_paper_analyses(on_bundle));
all_passed = check('run_all_paper_analyses refuses the bundle before any compute, naming the stages', ...
    refused(@() run_all_paper_analyses(on_bundle)) && ~isfolder(run_dir) && contains(msg, 'concept_examples') && ...
    contains(msg, 'outlier_spectra')) && all_passed;

all_passed = check('require_one_tau_d: a scalar and an empty pass, a vector is the stage''s refusal', ...
    require_one_tau_d(0.1, 'outlier_spectra') == 0.1 && isempty(require_one_tau_d([], 'switch_boundary')) && ...
    throws_id(@() require_one_tau_d([0.1; 0.2], 'outlier_spectra', 'ospec_run'), ID) && ...
    contains(message_of(@() require_one_tau_d([0.1; 0.2], 'burst_mode', 'bm_run_network')), 'bm_run_network') && ...
    throws_id(@() require_one_tau_d([0.1; 0.2], 'burst_mode', 'bm_run_network'), SCOPE_ID)) && all_passed;
SITES = {'ospec_run', 'outlier_spectra'; 'run_concept_examples_stage', 'concept_examples'; 'bm_run_network', 'burst_mode'; ...
    'run_switch_boundary_stage', 'switch_boundary'; 'fresp_run_one', 'frequency_response'; ...
    'eigdens_run_measures', 'eigenvalue_density'; 'eigdens_load_runs', 'eigenvalue_density'};
ok = true;
for k = 1:size(SITES, 1)
    text = fileread(which(SITES{k, 1}));
    ok = ok && ~isempty(regexp(text, ['require_one_tau_d\([^\n]*''' SITES{k, 2} ''''], 'once'));
end
all_passed = check(sprintf('the %d sites that read one time constant ask for it through require_one_tau_d', size(SITES, 1)), ok) && all_passed;
all_passed = check('eigdens_run_measures refuses a run with a time constant per neuron', ...
    throws_id(@() eigdens_run_measures(struct('tau_d', [0.1; 0.11], 'file', 'x.mat')), ID)) && all_passed;

%% D (set up first: the small network the properties and the disk check use)
size_args = {'n', 24, 'indegree', 6, 'F_tracks_network', true};
m = build_from_preset(P, 'sfa3_stdc2', size_args{:}, 'tau_d_spread', 0.3, 'rng_seeds', [3 4], 'fs', 500, ...
    'T_range', [0 3], 'lya_method', 'none', 'store_full_state', true, 'verbose', 'near-none');
m.run();
params = m.get_params();
tau = m.tau_d_vector;
idx = round(linspace(0.5, 1, 4) * size(m.S_out, 1));
disk = frozen_gain_disk_at_states(m, idx);
all_passed = check('frozen_gain_disk_at_states (item 12): the nominal tau_d, said so, and the gains; the obsolete third argument changes nothing', ...
    disk.tau_d == m.tau_d && m.tau_d == 0.1 && contains(disk.tau_d_nominal, 'item 12') && contains(disk.tau_d_nominal, 'NOMINAL') && ...
    all(isfinite(disk.rms_gain)) && disk.R == m.R && disk.n == m.n && ...
    isequal(frozen_gain_disk_at_states(m, idx, 'nan'), disk) && isequal(frozen_gain_disk_at_states(m, idx, 'refuse'), disk)) && all_passed;

%% C. The opened stages
% eig_heatmap
eig_args = {'preset_name', P, 'run_mode', 'essential', 'verbose', 'near-none', 'n_override', 24, 'n_samples', 3, ...
    'use_parallel', false, 'conditions', CONDS, 'disk_gains', true, ...
    'examples', struct('label', 'reference', 'overrides', struct())};
E = run_three(@(d, extra) run_eig_heatmap(eig_args{:}, 'out_dir', d, extra{:}), work, 'eig_heatmap', SPREAD);
tv = E.on.tau_d_by_cond;
all_passed = check('eig_heatmap: off and a spread of 0 save the same file, with nothing of the option', ...
    same_but_time(E.off, E.zero) && ~isfield(E.off, 'tau_d_by_cond') && ~isfield(E.off.settings, 'tau_d_spread') && ...
    ~isfield(E.off.disk_by_cond{1}, 'tau_d_nominal') && E.off.disk_by_cond{1}.tau_d == 0.1 && ...
    isequal(fieldnames(E.off.disk_by_cond{1}), {'n'; 'tau_d'; 'R'; 'rms_gain'; 't'})) && all_passed;
all_passed = check('eig_heatmap: with 0.1 the spectra are finite and differ, and the realized values are saved, shared by the conditions', ...
    all(cellfun(@(e) all(isfinite(e)), E.on.evals_by_cond)) && all(isfinite(E.on.lle_by_cond)) && ...
    ~isequal(E.on.evals_by_cond, E.off.evals_by_cond) && ~isequal(E.on.spec_abscissa_by_cond, E.off.spec_abscissa_by_cond) && ...
    good_tau(tv{1}, 24) && isequal(tv{1}, tv{2}) && isequal(E.on.examples(1).tau_d_by_cond, tv) && ...
    E.on.settings.tau_d_spread == SPREAD) && all_passed;
all_passed = check('eig_heatmap: with 0.1 the disk is at the nominal tau_d and says so (item 12); its gains are finite', ...
    E.on.disk_by_cond{1}.tau_d == 0.1 && contains(E.on.disk_by_cond{1}.tau_d_nominal, 'item 12') && ...
    all(isfinite(E.on.disk_by_cond{2}.rms_gain))) && all_passed;

% transient_gain
tg_args = {'preset_name', P, 'run_mode', 'essential', 'verbose', 'near-none', 'n_override', 24, 'duration_s', 12, ...
    'horizon_s', 0.5, 'n_seeds', 1, 'n_regular', 2, 'n_excursion', 1, 'conditions', CONDS, 'fs', 500, 'ode_solver', 'sra1'};
G = run_three(@(d, extra) run_transient_gain(tg_args{:}, 'out_dir', d, extra{:}), work, 'transient_gain', SPREAD);
g_on = arrayfun(@(s) s.G_max, G.on.results(1).samples, 'UniformOutput', false);
g_off = arrayfun(@(s) s.G_max, G.off.results(1).samples, 'UniformOutput', false);
all_passed = check('transient_gain: off and a spread of 0 save the same file, with nothing of the option', ...
    same_but_time(G.off, G.zero) && ~isfield(G.off.results(1).trials, 'tau_d_vector') && ~isfield(G.off.settings, 'tau_d_spread')) && all_passed;
all_passed = check('transient_gain: with 0.1 the gains are finite and differ, and the realized values are saved, shared by the conditions', ...
    all(isfinite([g_on{:}])) && ~isequal(g_on, g_off) && good_tau(G.on.results(1).trials(1).tau_d_vector, 24) && ...
    isequal(G.on.results(1).trials(1).tau_d_vector, G.on.results(2).trials(1).tau_d_vector) && ...
    isequal(G.on.results(1).trials(1).tau_d_vector, tv{1}) && G.on.settings.tau_d_spread == SPREAD) && all_passed;

% local_lyapunov, with the spectra along the run
ll_args = {'preset_name', cfg0.local_lyapunov_preset, 'run_mode', 'essential', 'verbose', 'near-none', 'K', 6, 'T', 4, ...
    'step_duration_s', 1, 'warmup_s', 1, 'simulation_start_s', -2, 'n_override', 24, 'spectra_n_samples', 3, ...
    'spectra_start_s', 2, 'use_parallel', false, 'conditions', CONDS, 'fs', 500, 'ode_solver', 'sra1'};
L = run_three(@(d, extra) run_local_lyapunov(ll_args{:}, 'out_dir', d, extra{:}), work, 'local_lyapunov', SPREAD);
S_on = load(fullfile(work, 'local_lyapunov_on', 'local_lyapunov_spectra.mat'));
S_off = load(fullfile(work, 'local_lyapunov_off', 'local_lyapunov_spectra.mat'));
S_zero = load(fullfile(work, 'local_lyapunov_zero', 'local_lyapunov_spectra.mat'));
all_passed = check('local_lyapunov: off and a spread of 0 save the same two files, with nothing of the option', ...
    same_but_time(L.off, L.zero) && same_but_time(S_off, S_zero) && ~isfield(L.off.results, 'tau_d_vector') && ...
    ~isfield(L.off.settings, 'tau_d_spread') && ~isfield(S_off.disk_by_cond{1}, 'tau_d_nominal')) && all_passed;
all_passed = check('local_lyapunov: with 0.1 both estimators and the spectra are finite and differ, and the realized values are saved, shared by the conditions', ...
    all(arrayfun(@(r) isfinite(r.topk.LLE) && isfinite(r.ben.LLE), L.on.results)) && ...
    ~isequal(L.on.results(1).topk.LE_spectrum, L.off.results(1).topk.LE_spectrum) && ...
    all(cellfun(@(e) all(isfinite(e)), S_on.evals_by_cond)) && ~isequal(S_on.evals_by_cond, S_off.evals_by_cond) && ...
    good_tau(L.on.results(1).tau_d_vector, 24) && isequal(L.on.results(1).tau_d_vector, L.on.results(2).tau_d_vector) && ...
    L.on.settings.tau_d_spread == SPREAD && S_on.settings.tau_d_spread == SPREAD) && all_passed;
all_passed = check('local_lyapunov: with 0.1 the disk is at the nominal tau_d and says so (item 12); H and the abscissae are finite', ...
    S_on.disk_by_cond{1}.tau_d == 0.1 && contains(S_on.disk_by_cond{1}.tau_d_nominal, 'item 12') && ...
    all(isfinite(S_on.ritz_by_cond{1}.H(:))) && all(isfinite(S_on.num_abscissa_by_cond{2}))) && all_passed;

% paper_illustrations: a copy with the two size edits of make_rust_import_reference
ill = cfg0;
ill.fs = 200; ill.illustration_display_window = [0 1.5]; ill.illustration_step_window = [0.5 1];
ill.illustration_neurons_per_type = 3; ill.illustration_lya_start_s = 0; ill.illustration_lya_warmup_s = 0.5;
ill.illustration_T_start = -1;
ill.illustration_size_args = {'n', 24, 'indegree', 6, 'F_tracks_network', true};
noise_line = 'if ~isempty(sigma_u), noise_args={''sigma_u_noise'',sigma_u}; end';
edits = {'''T_range'',[-15 cfg.illustration_display_window(2)]', '''T_range'',[cfg.illustration_T_start cfg.illustration_display_window(2)]'; ...
    noise_line, [noise_line '; noise_args=[noise_args, cfg.illustration_size_args];']};
[ill_stage, ill_cleanup] = rust_stage_copy('run_paper_illustrations', edits);
I = struct();
for v = {'off', 'zero', 'on'}
    c = ill;
    if strcmp(v{1}, 'zero'); c.tau_d_spread = 0; elseif strcmp(v{1}, 'on'); c.tau_d_spread = SPREAD; end
    d = fullfile(work, ['illustrations_' v{1}]); mkdir(d);
    ill_stage(c, d);
    I.(v{1}).net = load(fullfile(d, 'representative_dynamics', 'representative_dynamics_data.mat'));
    I.(v{1}).one = load(fullfile(d, 'single_neuron', 'single_neuron_data.mat'));
end
clear ill_cleanup
all_passed = check('paper_illustrations: off and a spread of 0 save the same two files, with nothing of the option', ...
    same_but_time(I.off, I.zero) && ~isfield(I.off.net.results, 'tau_d_vector') && ~isfield(I.off.net.settings, 'tau_d_spread')) && all_passed;
all_passed = check('paper_illustrations: with 0.1 the network''s traces are finite and differ, and the realized values are saved, shared by the conditions', ...
    all(arrayfun(@(r) all(isfinite(r.x(:))) && isfinite(r.LLE), I.on.net.results)) && ~isequal(I.on.net.results(1).x, I.off.net.results(1).x) && ...
    good_tau(I.on.net.results(1).tau_d_vector, 24) && isequal(I.on.net.results(1).tau_d_vector, I.on.net.results(end).tau_d_vector) && ...
    I.on.net.settings.tau_d_spread == SPREAD) && all_passed;
all_passed = check('paper_illustrations: the single neuron is not given the spread (its file is the one without)', ...
    same_but_time(I.on.one, I.off.one)) && all_passed;

% uncoupled_reference, through its plan; also property D3
unc = cfg0;
unc.run_conditions = {'no_adaptation', 'sfa1_std1'};
unc.uncoupled_reference = struct('gains', 1e-4, 'n_reps', 2, 'model', struct('n', 24, 'indegree', 6, 'F_ref_n', 24, ...
    'F_ref_indegree', 6, 'T_range', [0 30], 'lya_T_interval', [20 30], 'lya_warmup', 15));
U = struct();
for v = {'off', 'zero', 'on'}
    c = unc;
    if strcmp(v{1}, 'zero'); c.tau_d_spread = 0; elseif strcmp(v{1}, 'on'); c.tau_d_spread = SPREAD; end
    d = fullfile(work, ['uncoupled_' v{1}]); mkdir(d);
    plan = uncoupled_reference_stage_plan(c);
    run_uncoupled_reference_stage(c, d, plan);
    U.(v{1}) = load(fullfile(d, 'uncoupled_reference', 'uncoupled_reference_data.mat'));
    U.(v{1}).psa_dir = U.(v{1}).settings.psa_dir;
end
all_passed = check('uncoupled_reference: off and a spread of 0 give the same exponents, with nothing of the option', ...
    isequaln(U.off.ref, U.zero.ref) && ~isfield(U.off.settings, 'tau_d_spread')) && all_passed;
lam_on = U.on.ref(1).lambda_1(:); lam_off = U.off.ref(1).lambda_1(:);
all_passed = check('uncoupled_reference: with 0.1 the exponents are finite, the passive one moves and the setting is saved', ...
    all(isfinite(lam_on)) && all(abs(lam_on - lam_off) > 0.3) && U.on.settings.tau_d_spread == SPREAD) && all_passed;
% D3. lambda_1 against -1 / max(tau_i) of each network, rebuilt from the job's seeds.
psa = ParamSpaceAnalysis2.from_dir(U.on.psa_dir);
R = psa.results.no_adaptation;
err = nan(numel(R), 1); slowest = err; paired = true;
for k = 1:numel(R)
    mk = psa.rebuild_model(R{k}); mk.build();
    slowest(k) = -1 / max(mk.tau_d_vector);
    err(k) = R{k}.LLE - slowest(k);
    R2 = psa.results.sfa1_std1{k};
    m2 = psa.rebuild_model(R2); m2.build();
    paired = paired && isequal(R2.config, R{k}.config) && isequal(m2.tau_d_vector, mk.tau_d_vector);
end
fprintf('  (uncoupled, no adaptation: lambda_1 %s 1/s; -1/max(tau_i) %s; without the spread %s; -1/tau_d = -10)\n', ...
    mat2str(lam_on', 5), mat2str(slowest', 5), mat2str(lam_off', 5));
all_passed = check(sprintf('D3: uncoupled passive neurons decay at the slowest one''s rate, lambda_1 = -1/max(tau_i) (largest error %.2g 1/s, tolerance 0.05)', ...
    max(abs(err))), max(abs(err)) < 0.05 && all(abs(lam_off + 10) < 0.05) && all(slowest > -9.5)) && all_passed;
all_passed = check('uncoupled_reference: the conditions of a network share its time constants', paired) && all_passed;
all_passed = check('uncoupled_reference: the adapting condition is set by its slow variables and does not move (0.02 1/s)', ...
    max(abs(U.on.ref(2).lambda_1(:) - U.off.ref(2).lambda_1(:))) < 0.02) && all_passed;

% sweeps: the run context into the sweep driver, and the manifest
W = struct();
for v = {'off', 'zero', 'on'}
    extra = {};
    if strcmp(v{1}, 'zero'); extra = {'tau_d_spread', 0}; elseif strcmp(v{1}, 'on'); extra = {'tau_d_spread', SPREAD}; end
    ctx = resolve_run_context('sensitivity', 'preset_name', P, 'run_mode', 'essential', 'verbose', 'near-none', ...
        'conditions', CONDS, 'fs', 500, 'ode_solver', 'sra1', extra{:});
    md = ctx.model_defaults;
    md.n = 24; md.indegree = 6; md.F_ref_n = 24; md.F_ref_indegree = 6; md.T_range = [0 3]; md.lya_T_interval = [1.5 3]; md.lya_warmup = 1;
    d = fullfile(work, ['sweep_' v{1}]); mkdir(d);
    psa = ParamSpaceAnalysis2('n_levels', 2, 'batch_size', 25, 'note', '', 'randomize_order', false, 'verbose', 'near-none');
    psa.model_class = ctx.model_class; psa.integer_params = ctx.integer_params; psa.model_defaults = md;
    psa.output_dir = d; psa.set_conditions(ctx.conditions);
    psa.add_grid_levels('level_of_chaos', [0.6 1.2]); psa.add_grid_levels('reps', 1);
    psa.run();
    W.(v{1}).ctx = ctx; W.(v{1}).psa = psa;
    W.(v{1}).lle = cellfun(@(r) r.LLE, psa.results.no_adaptation);
    W.(v{1}).rate = cellfun(@(r) r.mean_rate, psa.results.sfa3_stdc2);
    mdir = fullfile(work, ['manifest_' v{1}]);
    run_all_analyses(P, 'essential', 'output_dir', mdir, 'save_figs', false, 'assemble', false, 'verbose', 'near-none', ...
        'sweeps', {}, 'conditions', CONDS, extra{:});
    Mf = load(fullfile(mdir, 'run_manifest.mat'));
    W.(v{1}).manifest = Mf.run_manifest;
end
all_passed = check('sweeps: off and a spread of 0 give the same context, the same jobs and the same manifest fields', ...
    isequal(W.off.ctx.model_defaults, W.zero.ctx.model_defaults) && ~isfield(W.off.ctx.model_defaults, 'tau_d_spread') && ...
    isequal(W.off.lle, W.zero.lle) && isequal(W.off.rate, W.zero.rate) && ~isfield(W.off.manifest, 'tau_d_spread') && ...
    isequal(fieldnames(W.off.manifest), fieldnames(W.zero.manifest))) && all_passed;
r1 = W.on.psa.results.no_adaptation{1}; r2 = W.on.psa.results.sfa3_stdc2{1};
m1 = W.on.psa.rebuild_model(r1); m1.build(); m2 = W.on.psa.rebuild_model(r2); m2.build();
all_passed = check('sweeps: with 0.1 every job runs with it (model defaults, resolved_defaults, manifest), finite and different, the conditions of a grid point sharing the values', ...
    W.on.ctx.model_defaults.tau_d_spread == SPREAD && isequal(W.on.psa.resolved_defaults.tau_d_spread, [SPREAD SPREAD]) && ...
    W.on.manifest.tau_d_spread == SPREAD && all(isfinite(W.on.lle)) && all(isfinite(W.on.rate)) && ...
    ~isequal(W.on.lle, W.off.lle) && good_tau(m1.tau_d_vector, 24) && isequal(m1.tau_d_vector, m2.tau_d_vector)) && all_passed;
all_passed = check('sweeps: the dc_lle context is refused with the setting on (not an opened stage)', ...
    refused(@() resolve_run_context('dc_lle', 'preset_name', P, 'tau_d_spread', SPREAD))) && all_passed;

%% E. Item 12 in the figure: the real-axis histogram of a run with a spread
% fig_eig_real_histogram on the local_lyapunov spectra of C: the disk is the
% nominal one (center -1/tau_d = -10, the expected curve sums to n over the
% disk, so share and expectation right of zero are numbers, not the NaN or
% 0 they were); its table and caption say "nominal" and name the band; the
% run without a spread gives a table without either word.
H_on = fig_eig_real_histogram('data_file', fullfile(work, 'local_lyapunov_on', 'local_lyapunov_spectra.mat'), ...
    'spectra_source', 'local_lyapunov', 'save', false, 'visible', false, 'verbose', 'near-none');
H_off = fig_eig_real_histogram('data_file', fullfile(work, 'local_lyapunov_off', 'local_lyapunov_spectra.mat'), ...
    'spectra_source', 'local_lyapunov', 'save', false, 'visible', false, 'verbose', 'near-none');
close([H_on.figs, H_off.figs]);
r_on = H_on.reference(1);
all_passed = check(sprintf(['item 12, the figure: the nominal disk (center %g 1/s, %.1f of n = %d eigenvalues per state ' ...
    'in the drawn window, %.3g expected right of zero), "nominal" and the band in the table; none without a spread'], ...
    r_on.c, sum(r_on.expected), r_on.n, r_on.pos_expected), ...
    H_on.nominal_tau_d && ~H_off.nominal_tau_d && r_on.c == -10 && all(isfinite(r_on.expected)) && ...
    isfinite(r_on.pos_expected) && contains(H_on.table_text, 'NOMINAL tau_d') && contains(H_on.table_text, 'band') && ...
    ~contains(H_off.table_text, 'nominal') && ~contains(H_off.table_text, 'band')) && all_passed;

%% F. The memory stages (item 14): the reservoir and the three stages
% F1. The reservoir. A spread of 0 is no spread (the same readout, to the
% bit); with 0.1 the network has its values, the noise coefficient is
% sigma_u / tau_i per neuron, and the three settings of the task and the
% readout read the NOMINAL tau_d: the default hold is round(3 tau_d fs)
% samples with and without, and the release-filtered readout of the lean
% path is the full path's (both call filter_release with obj.tau_d; a
% filter at tau_i on one of them would part them).
res_args = {'n', 24, 'indegree', 12, 'F_tracks_network', false, 'F_ref_n', 24, 'F_ref_indegree', 12, ...
    'level_of_chaos', 0.3, 'fs', 100, 'ode_solver', 'sra1', 'input_type', 'sample_hold', 'T_hold', [], ...
    'T_wash', 200, 'T_train', 3000, 'T_test', 1500, 'd_max', 150, 'rng_seeds', [3001 4001], 'verbose', 'near-none'};
[mc_preset_s, ~, mc_conds] = preset_with_conditions(cfg0.mc_preset, {'sfa3_stdc2'});
pre = namevalue(mc_preset_s); cond = namevalue(rmfield(mc_conds{1}, 'name'));
res = struct();
for v = {'off', 'zero', 'on'}
    extra = {};
    if strcmp(v{1}, 'zero'); extra = {'tau_d_spread', 0}; elseif strcmp(v{1}, 'on'); extra = {'tau_d_spread', SPREAD}; end
    e = SRNN_ESN_reservoir(pre{:}, res_args{:}, cond{:}, extra{:}, 'lean_input', true); e.build();
    [mc_lean, r2_lean] = e.run_memory_capacity_lean('readout_signal', 'release_filtered', 'verbose', false);
    f = SRNN_ESN_reservoir(pre{:}, res_args{:}, cond{:}, extra{:}); f.build();
    [mc_full, r2_full] = f.run_memory_capacity('readout_signal', 'release_filtered', 'verbose', false, 'store_timeseries', false);
    g = SRNN_ESN_reservoir(pre{:}, res_args{:}, cond{:}, extra{:}, 'sigma_u_noise', 0.01); g.build();   % the noise coefficient only
    res.(v{1}) = struct('mc', mc_lean, 'r2', r2_lean(:), 'mc_full', mc_full, 'r2_full', r2_full(:), 'hold', e.hold_len, ...
        'tau', e.tau_d_vector, 'sigma', g.sigma_x_raw, 'nominal', e.tau_d);
end
all_passed = check('F1 the reservoir: a spread of 0 is the run without, to the bit', ...
    isequal(res.off.r2, res.zero.r2) && isequal(res.off.mc, res.zero.mc) && isempty(res.off.tau)) && all_passed;
all_passed = check(sprintf(['F1 the reservoir with 0.1: its own values, noise sigma_u/tau_i, the hold at the nominal tau_d ' ...
    '(%d samples), the release filter nominal on both paths (lean against full: %.1e), and a readout that moves (MC %.4f against %.4f)'], ...
    res.on.hold, max(abs(res.on.r2 - res.on.r2_full)), res.on.mc, res.off.mc), ...
    good_tau(res.on.tau, 24) && isequal(res.on.sigma, 0.01 ./ res.on.tau) && res.on.hold == round(3 * 0.1 * 100) && ...
    res.on.hold == res.off.hold && res.on.nominal == 0.1 && max(abs(res.on.r2 - res.on.r2_full)) < 1e-10 && ...
    isfinite(res.on.mc) && res.on.mc ~= res.off.mc) && all_passed;
text = fileread(which('SRNN_ESN_reservoir'));
all_passed = check('F1 the reservoir: both calls of filter_release pass the nominal obj.tau_d, none params.tau_d', ...
    numel(regexp(text, 'filter_release\([^;]*obj\.tau_d, 1 / obj\.fs\)', 'match')) == 2 && ...
    isempty(regexp(text, 'filter_release\([^;]*params\.tau_d', 'once'))) && all_passed;

% F2. memory_capacity and mc_example, through their lines at the tiny plan's
% sizes (rust_import_ref_*: run_memory_capacity and
% run_memory_capacity_example take no network size), and mc_gain_sweep
% through its plan (cfg.tau_d_spread).
mem_plan = struct('model_args', {{'n', 24, 'indegree', 12, 'F_tracks_network', false, 'F_ref_n', 24, ...
    'F_ref_indegree', 12, 'level_of_chaos', 0.3}}, ...
    'protocol', struct('T_wash_sec', 2, 'T_train_sec', 30, 'T_test_sec', 15, 'd_max_sec', 1.5, 'fs', 100));
mc_cond = {'no_adaptation', 'sfa3_stdc2'};
MCAP = struct(); MEX = struct();
for v = {'off', 'zero', 'on'}
    extra = {};
    if strcmp(v{1}, 'zero'); extra = {'tau_d_spread', 0}; elseif strcmp(v{1}, 'on'); extra = {'tau_d_spread', SPREAD}; end
    d = fullfile(work, ['memory_' v{1}]);
    f = rust_import_ref_memory_capacity(d, 'preset_name', cfg0.mc_preset, 'run_mode', 'essential', ...
        'conditions', mc_cond, 'ode_solver', 'sra1', 'fs', 100, 'plan', setfield(mem_plan, 'n_trials', 3), extra{:}); %#ok<SFLD>
    L1 = load(f); MCAP.(v{1}) = L1.results_all;
    f = rust_import_ref_mc_example(fullfile(d, 'mc_example'), 'preset_name', cfg0.mc_preset, 'run_mode', 'essential', ...
        'conditions', mc_cond, 'ode_solver', 'sra1', 'fs', 100, 'plan', mem_plan, extra{:});
    MEX.(v{1}) = load(f);
end
all_passed = check('F2 memory_capacity: off and a spread of 0 save the same results, with nothing of the option', ...
    isequaln(rmfield(MCAP.off, {'run_tag', 'timestamp'}), rmfield(MCAP.zero, {'run_tag', 'timestamp'})) && ...
    ~isfield(MCAP.off, 'tau_d_vector') && ~isfield(MCAP.off.settings, 'tau_d_spread')) && all_passed;
tv = MCAP.on.tau_d_vector;
all_passed = check('F2 memory_capacity with 0.1: finite, different, the setting and one realized network per trial (n x n_trials, trials differ)', ...
    all(isfinite(MCAP.on.MC_trials(:))) && ~isequal(MCAP.on.MC_trials, MCAP.off.MC_trials) && isequal(size(tv), [24 3]) && ...
    good_tau(tv(:, 1), 24) && ~isequal(tv(:, 1), tv(:, 2)) && MCAP.on.settings.tau_d_spread == SPREAD && ...
    MCAP.on.settings.tau_d == 0.1) && all_passed;
all_passed = check('F2 mc_example: off and 0 the same file with nothing of the option; with 0.1 finite, different, its network''s values and the setting', ...
    isequaln(MEX.off, MEX.zero) && ~isfield(MEX.off, 'tau_d_vector') && ~isfield(MEX.off.settings, 'tau_d_spread') && ...
    all(isfinite(MEX.on.MC)) && ~isequal(MEX.on.MC, MEX.off.MC) && good_tau(MEX.on.tau_d_vector, 24) && ...
    MEX.on.settings.tau_d_spread == SPREAD && isequal(MEX.on.base_args(end - 1:end), {'tau_d_spread', SPREAD})) && all_passed;
% The tiny plan's grid selfcoupling, at one point (rust_plan_cfg_mc_gain_sweep
% lays it over the bundle's grids as make_rust_import_reference does).
sw = rust_plan_cfg_mc_gain_sweep(cfg0, struct('run_grids', {{'selfcoupling'}}, ...
    'grids', struct('tag', 'selfcoupling', 'first_levels', 0.3, 'second_levels', 0), 'seeds', 3001, ...
    'model_args', {mem_plan.model_args}, 'protocol', mem_plan.protocol, 'lya_T_sec', 4, 'lya_acc_sec', 2));
sw.mc_gain_sweep.conditions = mc_cond;
GS = struct();
for v = {'off', 'zero', 'on'}
    c = sw;
    if strcmp(v{1}, 'zero'); c.tau_d_spread = 0; elseif strcmp(v{1}, 'on'); c.tau_d_spread = SPREAD; end
    d = fullfile(work, ['mc_gain_sweep_' v{1}]); mkdir(d);
    sp = mc_gain_sweep_stage_plan(c);
    run_mc_gain_sweep_stage(c, d, sp);
    GS.(v{1}) = load(fullfile(d, sp.runs(1).folder, 'mc_gain_sweep', 'mc_gain_sweep_results.mat'));
    GS.(v{1}).args = sp.runs(1).args;
end
ma_on = GS.on.settings.model_args;
all_passed = check('F2 mc_gain_sweep: off and 0 plan and save the same; with 0.1 the stage''s model_args end with the spread, the runs finite and different', ...
    isequal(GS.off.args, GS.zero.args) && isequaln(GS.off.T(:, {'mc_total', 'lle_input'}), GS.zero.T(:, {'mc_total', 'lle_input'})) && ...
    isequal(ma_on(end - 1:end), {'tau_d_spread', SPREAD}) && ~any(strcmp(GS.off.settings.model_args, 'tau_d_spread')) && ...
    all(isfinite(GS.on.T.mc_total)) && ~isequal(GS.on.T.mc_total, GS.off.T.mc_total)) && all_passed;

%% D. Properties
% 1. The dendritic block is diag(1 ./ tau_i) (W diag(d) - I).
n = m.n; x = params.state_layout.x;
worst = 0; ab = 0;
[~, omega, alpha] = jacobian_spectra_at_states(m, idx, false);
for k = 1:numel(idx)
    S = m.S_out(idx(k), :)';
    d = SRNNCellTypePairs.frozen_gain(S, params);
    Jxx_ind = (full(params.W) .* d') ./ tau - diag(1 ./ tau);      % row i over tau_i; nothing from the Jacobian code
    J = full(SRNNCellTypePairs.compute_Jacobian_fast(S, params));
    worst = max(worst, max(abs(J(x, x) - Jxx_ind), [], 'all') / max(abs(Jxx_ind), [], 'all'));
    ab = max([ab, abs(alpha(k) - max(real(eig(Jxx_ind)))), abs(omega(k) - max(eig((Jxx_ind + Jxx_ind') / 2)))]);
end
all_passed = check(sprintf('D1: the Jacobian''s dendritic block is diag(1/tau_i) (W diag(d) - I) (relative %.1e), and the saved abscissae are its own (%.1e 1/s)', ...
    worst, ab), worst < 1e-12 && ab < 1e-9 && max(tau) / min(tau) > 1.5) && all_passed;

% 2. The transient gain's propagators against expm of an independent Jacobian.
i0 = idx(1); S = m.S_out(i0, :)'; horizon = 0.3;
d = SRNNCellTypePairs.frozen_gain(S, params);
Jxx_ind = (full(params.W) .* d') ./ tau - diag(1 ./ tau);
p_fd = params; p_fd.u_interpolant = m.u_interpolant;                % dynamics_fast reads the input from it
J_fd = SRNNCellTypePairs.finite_difference_jacobian(S, p_fd, 1e-6);
dirs = ei_direction_vectors(n, params.n_per_type(1)); dirs.lyap = dirs.ei_sum;
opts = struct('variant', 'frozen_x', 'report_dt', 0.1, 'directions', dirs, 'Jxx', Jxx_ind);
Gx = SRNNCellTypePairs.transient_gain(m.S_out, m.t_out, i0, params, horizon, opts);
opts = struct('variant', 'frozen_full', 'report_dt', 0.1, 'directions', dirs);
Gf = SRNNCellTypePairs.transient_gain(m.S_out, m.t_out, i0, params, horizon, opts);
ex = zeros(size(Gx.t)); ef = ex;
Px = zeros(n, numel(S)); Px(:, x) = eye(n);
for k = 1:numel(Gx.t)
    ex(k) = abs(Gx.worst(k) - norm(expm(Jxx_ind * Gx.t(k)))) / norm(expm(Jxx_ind * Gx.t(k)));
    ref = norm(Px * expm(J_fd * Gf.t(k)) * Px');
    ef(k) = abs(Gf.worst(k) - ref) / ref;
end
% The same with the NOMINAL time constant in place of the per-neuron ones must NOT agree: the check can tell.
Jxx_nom = (full(params.W) .* d') ./ m.tau_d - eye(n) ./ m.tau_d;
e_nom = abs(Gx.worst(end) - norm(expm(Jxx_nom * Gx.t(end)))) / norm(expm(Jxx_nom * Gx.t(end)));
all_passed = check(sprintf(['D2: the transient gain''s propagators with a time constant per neuron: frozen_x against expm(Jxx t) (%.1e), ' ...
    'frozen_full against expm of the finite-difference Jacobian (%.1e); the nominal tau_d would be off by %.2g'], max(ex), max(ef), e_nom), ...
    max(ex) < 1e-3 && max(ef) < 1e-3 && e_nom > 10 * max(ex)) && all_passed;

% 3 (item 12). A neuron whose gain is zero has the exact eigenvalue -1/tau_i
% of the FULL Jacobian: its x column holds only -1/tau_i on the diagonal
% (its rate, and so its adaptation, feel no change of x_i). Three neurons are
% silenced (x = -1000: the nonlinearity's slope is zero there) at a stored
% state; each -1/tau_i is an eigenvalue to rounding, and they are not the
% nominal -1/tau_d: the spike of pinned neurons is a band.
S = m.S_out(idx(end), :)';
pin = [2 9 17];
S(x(pin)) = -1000;
d_pin = SRNNCellTypePairs.frozen_gain(S, params);
J = full(SRNNCellTypePairs.compute_Jacobian_fast(S, params));
ev = eig(J);
miss = arrayfun(@(j) min(abs(ev + 1 / tau(j))), pin);
all_passed = check(sprintf(['D3b (item 12): a silenced neuron''s eigenvalue of the full Jacobian is its own -1/tau_i ' ...
    '(largest miss %.1e 1/s; the rates %s, against -1/tau_d = -10)'], max(miss), mat2str(-1 ./ tau(pin)', 4)), ...
    all(d_pin(pin) == 0) && max(miss) < 1e-9 && all(abs(-1 ./ tau(pin) + 10) > 0.1)) && all_passed;

%% Banner
fprintf('\n');
if all_passed
    fprintf('ALL TESTS PASSED\n');
else
    fprintf('SOME TESTS FAILED\n');
end

%% ------------------------------------------------------------------------
function out = run_three(stage, work, name, spread)
% One stage three times (the option absent, 0, and the spread): the saved file of each.
out = struct();
variants = {'off', {}; 'zero', {'tau_d_spread', 0}; 'on', {'tau_d_spread', spread}};
for k = 1:size(variants, 1)
    d = fullfile(work, [name '_' variants{k, 1}]);
    file = stage(d, variants{k, 2});
    out.(variants{k, 1}) = load(file);
end
end

function tf = good_tau(tau, n)
% Realized time constants: n x 1, positive, finite, not all equal.
tf = isequal(size(tau), [n 1]) && all(isfinite(tau)) && all(tau > 0) && numel(unique(tau)) > 1;
end

function tf = same_but_time(a, b)
% Two saved structs equal in every leaf but wall times and folders.
tf = isequaln(strip_time(a), strip_time(b));
end

function s = strip_time(s)
DROP = {'seconds', 'minutes', 'run_seconds', 'spectra_seconds', 'psa_dir', 'n_workers'};
if isstruct(s)
    s = rmfield(s, intersect(fieldnames(s), DROP));
    names = fieldnames(s);
    for e = 1:numel(s)
        for k = 1:numel(names); s(e).(names{k}) = strip_time(s(e).(names{k})); end
    end
elseif iscell(s)
    s = cellfun(@strip_time, s, 'UniformOutput', false);
end
end

function tf = refused(fn)
% Refused on a network with a per-neuron tau_d: a definition that waits, or
% the scope of item 1 (decided).
tf = throws_id(fn, 'tau_d_spread:NeedsDefinition') || throws_id(fn, 'tau_d_spread:OutsideScope');
end

function nv = namevalue(s)
f = fieldnames(s);
nv = cell(1, 2 * numel(f));
for i = 1:numel(f); nv{2*i-1} = f{i}; nv{2*i} = s.(f{i}); end
end

function tf = throws_id(fn, id)
tf = false;
try
    fn();
catch ME
    tf = strcmp(ME.identifier, id);
end
end

function msg = message_of(fn)
msg = '';
try
    fn();
catch ME
    msg = ME.message;
end
end

function ok = check(name, cond)
ok = logical(cond);
if ok
    fprintf('  PASS  %s\n', name);
else
    fprintf('  FAIL  %s\n', name);
end
end
