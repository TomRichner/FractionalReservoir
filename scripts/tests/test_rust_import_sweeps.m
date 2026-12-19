%% test_rust_import_sweeps.m
% T4 of the Rust crate's docs/Rust_Analyses_Plan.md for the stage sweeps
% (the seven 1-D sensitivity sweeps, the tau sweep, the joint sample): the
% crate's files for a plan, imported (import_rust_run, rust_import_sweeps),
% against the folders MATLAB's OWN sweeps left for the same plan, EVERY
% LEAF, under the Rust-against-MATLAB profile (rust_import_compare,
% rust_import_tol_settings).
%
% THE FIXTURE, scripts/tests/fixtures/rust_import/sweeps/tiny/
% (make_rust_import_reference wrote it; reference.json says from what):
%   plan.json   the plan both sides ran (the crate's plans/tiny/sweeps.json:
%               networks of 24 to 56 neurons, 3 levels x 2 repetitions, 12
%               joint points, three conditions)
%   matlab/     run_manifest.mat and the nine dated sweep folders, as
%               MATLAB wrote them, cut to: psa_object.mat of every folder
%               (the object, results inline: what every figure loads); the
%               summary of the first 1-D folder and of the tau folder (the
%               two a figure reads); the tau folder's per-condition result
%               file and tau_levels.mat
%   rust/       the crate's sensitivity.h5, tau.h5 and param_space.h5 for
%               the plan, a stored copy
%
% WHERE THE CRATE'S FILES COME FROM. The stored copy is always imported and
% compared. Where the fracres binary is found (rust_repo_dir), it is ALSO
% run on plan.json and its files imported and compared, so that a stored
% copy the crate has moved on from cannot pass unseen. A binary that does
% not know the plan (built before the stage took one) is said to be too old
% and is not a failure.
%
% Checks, per source:
%   1. import_rust_run imports the stage (which errors unless MATLAB's
%      grid, order of points and seeds are the crate's: rust_import_psa)
%      and writes run_manifest.mat and rust_import.json;
%   2. every leaf the reference holds is in the import with its size and
%      class, within its class's tolerance: the objects through their
%      saveobj structs, a job compared as a contracting or an expanding one
%      by MATLAB's lambda_1 (the results of each condition are laid out
%      under results_contracting and results_other for that, by the
%      reference's regimes on both sides). Exact where the profile names no class (the
%      grid, the levels, the seeds, the conditions, the model defaults);
%      nothing in the import that MATLAB's files lack; the leaves left out
%      are the profile's 'excluded', with their reasons;
%   3. every imported folder beyond what the reference holds
%      (rust_import_psa_checks): its files repeat its object; from_dir
%      loads it; THE NETWORK MATLAB REBUILDS FROM EACH JOB'S SEEDS HAS THE
%      E:I WEIGHT BALANCE OF THE ONE THE CRATE SIMULATED (ei_weight_fraction
%      against the crate's per-job value: 60 networks);
%   4. what the figures call: the preset's default of n is the preset's 500
%      (preset_default_values reads the imported manifest and summary), and
%      collect_level_values pools the repetitions of a level.
%
% Asserts; prints the comparison's summary per source and one PASS line. No
% simulation in MATLAB, no pool. Assumes setup_paths has run.
%
% A SECOND FIXTURE, .../sweeps/taud/: the same plan with tau_d_spread 0.1 (the
% crate's plans/cases/sweeps/taud.json), a dendritic time constant per
% neuron in every job's network. Each sweep's model defaults then hold
% tau_d_spread, in MATLAB's object and in the imported one, which
% rust_import_psa checks against the crate's file before it writes.
%
% See also: import_rust_run, rust_import_sweeps, rust_import_compare,
%           rust_import_psa_checks, make_rust_import_reference,
%           test_rust_import_uncoupled_reference, test_rust_import_figures

STAGE = 'sweeps';
CASES = {'tiny', 'taud'};   % taud: the tiny plan with a dendritic time constant per neuron (tau_d_spread 0.1)
% Each sweep: the pattern of its folder, the crate's file, the group.
SWEEPS = [cellfun(@(p) {['1D_sensitivity_sensitivity_' p '_nLevs_*'], 'sweeps/sensitivity.h5', ['/' p]}, ...
    {'n', 'f_E', 'level_of_chaos', 'mu_EE_relative', 'mu_EI_relative', 'mu_IE_relative', 'mu_II_relative'}, 'UniformOutput', false), ...
    {{'tau_sensitivity_*', 'sweeps/tau.h5', '/tau'}, {'param_space_nLevs_*', 'sweeps/param_space.h5', '/param_space'}}];
t_start = tic;
root = fileparts(which('setup_paths'));
fixtures = fullfile(root, 'scripts', 'tests', 'fixtures', 'rust_import', STAGE);
[~, bin] = rust_repo_dir();
work = tempname;
mkdir(work);
cleanup = onCleanup(@() rmdir(work, 's'));
n_compared = 0; n_networks = 0;
sources_used = {};

for c = 1:numel(CASES)
    F = fullfile(fixtures, CASES{c});
    assert(isfolder(fullfile(F, 'matlab')) && isfolder(fullfile(F, 'rust')), ...
        'The fixture %s is incomplete: make_rust_import_reference makes it.', F);
    plan = rust_plan_read(fullfile(F, 'plan.json'));
    ref = sweep_tree(fullfile(F, 'matlab'), SWEEPS, struct());
    assert(numel(fieldnames(ref)) == numel(SWEEPS) + 1, 'the reference holds every sweep and the manifest');

    % A job is compared as a contracting or an expanding one, by MATLAB's
    % lambda_1: both trees are split by the reference's regimes
    % (by_regime), so that the contracting jobs sit under one short key
    % prefix.
    STABLE = {'sweep_\w+\.(psa\.results|file)_contracting'};
    [~, n_stable, n_jobs] = by_regime(ref, ref);
    assert(n_stable > 0 && n_stable < n_jobs, 'the plan has contracting jobs and others');

    runs = struct('source', 'the stored copy', 'dir', fullfile(work, [CASES{c} '_stored']));
    copyfile(fullfile(F, 'rust'), runs(1).dir);
    if ~isempty(bin)
        fresh = fullfile(work, [CASES{c} '_fracres']);
        mode_args = '';
        if ~isempty(plan.mode); mode_args = sprintf(' --mode %s', plan.mode); end
        cmd = sprintf('"%s" stage %s --plan "%s"%s --out "%s"', bin, STAGE, fullfile(F, 'plan.json'), mode_args, fresh);
        [status, text] = system(cmd);
        if status ~= 0 && (contains(text, 'takes no plan') || (contains(text, '--plan') && contains(text, 'unexpected argument')))
            fprintf('  note: %s takes no plan for %s (built before it did): only the stored copy is tested\n', bin, STAGE);
            bin = '';
        else
            assert(status == 0, 'fracres failed (%d):\n  %s\n%s', status, cmd, text);
            runs(2) = struct('source', ['fracres run now (' bin ')'], 'dir', fresh);
        end
    end

    for r = 1:numel(runs)
        run_dir = runs(r).dir;
        % 1. The import
        report = import_rust_run(run_dir, 'verbose', 'near-none');
        assert(isequal(report.stages.name, {STAGE}) && strcmp(report.stages.status{1}, 'imported'), 'the stage is imported');
        assert(isfile(report.manifest) && isfile(report.record), 'run_manifest.mat and rust_import.json');

        % 2. Leaf by leaf against MATLAB's own folders, down to what the reference keeps
        new = sweep_tree(run_dir, SWEEPS, ref);
        fprintf('%s, plan ''%s'', %s:\n', STAGE, CASES{c}, runs(r).source);
        [ok, leaves] = rust_import_compare(STAGE, by_regime(ref, ref), by_regime(new, ref), 'stable_regexp', STABLE);
        assert(ok, 'test_rust_import_sweeps:Differs', ['Plan ''%s'', %s: the imported stage differs from MATLAB''s ' ...
            '(%d leaves; the list is above).'], CASES{c}, runs(r).source, nnz(ismember(leaves.status, {'FAIL', 'missing'})));
        n_compared = n_compared + nnz(~strcmp(leaves.status, 'excluded'));
        assert(nnz(strcmp(leaves.class, 'MEASURE_STABLE')) > 0 && nnz(strcmp(leaves.class, 'MEASURE_CHAOTIC')) > 0, ...
            'jobs of both kinds are compared');

        % 3. Every imported folder: its files, from_dir, the rebuilt networks
        for k = 1:numel(SWEEPS)
            found = dir(fullfile(run_dir, SWEEPS{k}{1}));
            assert(isscalar(found), 'one folder %s', SWEEPS{k}{1});
            n_networks = n_networks + rust_import_psa_checks(fullfile(found.folder, found.name), ...
                fullfile(run_dir, SWEEPS{k}{2}), SWEEPS{k}{3});
        end

        % 4. What the figures call
        dv = preset_default_values(run_dir, {'n', 'f_E', 'level_of_chaos'});
        assert(dv('n') == 500 && dv('f_E') == 0.5 && dv('level_of_chaos') == 1, 'the preset''s defaults from the imported run');
        found = dir(fullfile(run_dir, SWEEPS{3}{1}));
        psa = ParamSpaceAnalysis2.from_dir(fullfile(found.folder, found.name));
        v = ParamSpaceAnalysis2.collect_level_values(psa, 'level_of_chaos', 2, 'sfa3_stdc2', 'LLE');
        assert(numel(v) == numel(psa.explicit_vectors.reps), 'collect_level_values pools the repetitions of a level');
        sources_used{end + 1} = runs(r).source; %#ok<SAGROW>
    end
end

fprintf(['PASS test_rust_import_sweeps: %d plan(s) (%s), %d leaves compared, %d networks rebuilt and checked against the ' ...
    'crate''s, from %s (%.1f s)\n'], numel(CASES), strjoin(CASES, ', '), n_compared, n_networks, ...
    strjoin(unique(sources_used, 'stable'), ' and '), toc(t_start));

function T = sweep_tree(run_dir, sweeps, like)
% The sweep folders of a run folder and its manifest as one struct, a field
% per folder named by its sweep's group. With LIKE (a tree of a reference),
% only the files that tree holds.
T = struct();
for k = 1:numel(sweeps)
    found = dir(fullfile(run_dir, sweeps{k}{1}));
    assert(isscalar(found), '%s: one folder %s expected, %d found', run_dir, sweeps{k}{1}, numel(found));
    key = ['sweep_' sweeps{k}{3}(2:end)];
    only = {};
    if isfield(like, key); only = fieldnames(like.(key))'; end
    T.(key) = rust_import_psa_tree(fullfile(found.folder, found.name), only);
end
M = load(fullfile(run_dir, 'run_manifest.mat'));
T.run_manifest = M.run_manifest;
end

function [T, n_stable, n_jobs] = by_regime(T, ref)
% T with each sweep's results laid out by the regime MATLAB found: the
% object's psa.results.<condition> as psa.results_contracting.<condition>
% and psa.results_other.<condition>, and a per-condition file
% results_<condition> as file_contracting.<condition> and
% file_other.<condition>; each the same cell with the jobs of the other
% regime emptied. The regime is REF's (lambda_1 < 0), for both trees.
n_stable = 0; n_jobs = 0;
keys = setdiff(fieldnames(ref), {'run_manifest'});
for k = 1:numel(keys)
    R = ref.(keys{k}).psa.results;
    names = fieldnames(R);
    for j = 1:numel(names)
        ran = ~cellfun(@isempty, R.(names{j}));
        contracting = false(size(ran));
        contracting(ran) = cellfun(@(r) r.LLE < 0, R.(names{j})(ran));
        n_jobs = n_jobs + nnz(ran); n_stable = n_stable + nnz(contracting);
        mine = T.(keys{k}).psa.results.(names{j});
        assert(isequal(size(mine), size(ran)), '%s, %s: %d results where MATLAB has %d', keys{k}, names{j}, numel(mine), numel(ran));
        [T.(keys{k}).psa.results_contracting.(names{j}), T.(keys{k}).psa.results_other.(names{j})] = split(mine, contracting);
        file = ['results_' names{j}];
        if isfield(T.(keys{k}), file)
            [T.(keys{k}).file_contracting.(names{j}), T.(keys{k}).file_other.(names{j})] = split(T.(keys{k}).(file), contracting);
            T.(keys{k}) = rmfield(T.(keys{k}), file);
        end
    end
    T.(keys{k}).psa = rmfield(T.(keys{k}).psa, 'results');
end
end

function [a, b] = split(list, first)
a = list; b = list;
a(~first) = {[]};
b(first) = {[]};
end
