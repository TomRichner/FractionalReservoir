%% test_rust_import_memory_capacity.m
% T4 of the Rust crate's docs/Rust_Analyses_Plan.md for the stage
% memory_capacity: the crate's file for a plan, imported (import_rust_run,
% rust_import_memory_capacity), against the results file that MATLAB's
% stage's lines wrote for the same plan, EVERY LEAF, under the
% Rust-against-MATLAB profile (rust_import_compare, rust_import_tol_settings).
%
% THE FIXTURES, scripts/tests/fixtures/rust_import/memory_capacity/<case>/
% (make_rust_import_reference wrote them; reference.json says from what):
%   plan.json   the plan both sides ran
%   matlab/     memory_capacity/MC_sample_hold_<time>_trials5_results.mat as
%               rust_import_ref_memory_capacity (run_memory_capacity's lines
%               at the plan's sizes) wrote it
%   rust/       the crate's memory_capacity.h5 for the plan, a stored copy
% Cases:
%   tiny    five paired trials of the three conditions of 3cond on 40
%           neurons, every sign pattern of the paired tests enumerated
%   drawn   the same trials, the sign patterns drawn from the stream the
%           bootstrap left (the Monte Carlo branch)
%   taud    tiny with tau_d_spread 0.1 (the crate's plans/cases/
%           memory_capacity/taud.json): a dendritic time constant per neuron,
%           item 14 (Tom, 2026-12-18); MATLAB's file then holds
%           settings.tau_d_spread and results_all.tau_d_vector, and so must
%           the import
%
% WHERE THE CRATE'S FILE COMES FROM: the stored copy always, and the fracres
% binary run now on plan.json where it is found (rust_repo_dir), as
% test_rust_import_concept_examples says.
%
% Checks, per case and source:
%   1. import_rust_run imports the stage and writes run_manifest.mat and
%      rust_import.json; the folder holds one results file, named
%      MC_sample_hold_<yyyymmdd_HHMMSS>_trials<N>_results.mat;
%   2. every leaf of MATLAB's results_all is in the import, within its
%      class's tolerance, exact where the profile names no class; nothing
%      is in the import that MATLAB's lacks; the only leaves left out are
%      the profile's 'excluded';
%   3. resolve_data_file, as fig_memory_capacity calls it, finds the
%      imported file.
%
% Asserts; prints the comparison's summary per case and one PASS line. No
% simulation in MATLAB, no pool; under 5 s. Assumes setup_paths has run.
%
% See also: import_rust_run, rust_import_compare, make_rust_import_reference,
%           test_rust_import_mc_example, test_rust_import_mc_gain_sweep

STAGE = 'memory_capacity';
CASES = {'tiny', 'drawn', 'taud'};
PATTERN = 'MC_*_results.mat';
t_start = tic;
root = fileparts(which('setup_paths'));
fixtures = fullfile(root, 'scripts', 'tests', 'fixtures', 'rust_import', STAGE);
[~, bin] = rust_repo_dir();
work = tempname;
mkdir(work);
cleanup = onCleanup(@() rmdir(work, 's'));
n_compared = 0;
sources_used = {};

for c = 1:numel(CASES)
    F = fullfile(fixtures, CASES{c});
    assert(isfolder(fullfile(F, 'matlab')) && isfolder(fullfile(F, 'rust')), ...
        'The fixture %s is incomplete: make_rust_import_reference makes it.', F);
    plan = rust_plan_read(fullfile(F, 'plan.json'));
    found = dir(fullfile(F, 'matlab', STAGE, PATTERN));
    assert(isscalar(found), 'one results file of MATLAB''s in %s', fullfile(F, 'matlab', STAGE));
    ref = load(fullfile(found.folder, found.name));

    runs = struct('source', 'the stored copy', 'dir', fullfile(work, [CASES{c} '_stored']));
    copyfile(fullfile(F, 'rust'), runs(1).dir);
    if ~isempty(bin)
        fresh = fullfile(work, [CASES{c} '_fracres']);
        cmd = sprintf('"%s" stage %s --plan "%s" --mode %s --out "%s"', bin, STAGE, fullfile(F, 'plan.json'), ...
            plan.mode, fresh);
        [status, text] = system(cmd);
        if status ~= 0 && contains(text, '--plan') && contains(text, 'unexpected argument')
            fprintf('  note: %s does not know --plan (built before the option): only the stored copy is tested\n', bin);
            bin = '';
        else
            assert(status == 0, 'fracres failed (%d):\n  %s\n%s', status, cmd, text);
            runs(2) = struct('source', ['fracres run now (' bin ')'], 'dir', fresh);
        end
    end

    for r = 1:numel(runs)
        % 1. The import
        report = import_rust_run(runs(r).dir, 'verbose', 'near-none');
        assert(isequal(report.stages.name, {STAGE}) && strcmp(report.stages.status{1}, 'imported'), 'the stage is imported');
        assert(isfile(report.manifest) && isfile(report.record), 'run_manifest.mat and rust_import.json');
        mine = dir(fullfile(runs(r).dir, STAGE, PATTERN));
        assert(isscalar(mine) && ~isempty(regexp(mine.name, ...
            sprintf('^MC_sample_hold_\\d{8}_\\d{6}_trials%d_results\\.mat$', ref.results_all.settings.n_trials), 'once')), ...
            'one results file, named as MATLAB''s stage names it');

        % 2. Leaf by leaf against MATLAB's own file
        new = load(fullfile(mine.folder, mine.name));
        fprintf('%s, plan ''%s'', %s:\n', STAGE, CASES{c}, runs(r).source);
        [ok, leaves] = rust_import_compare(STAGE, ref, new);
        assert(ok, 'test_rust_import_memory_capacity:Differs', ['Plan ''%s'', %s: the imported stage differs from ' ...
            'MATLAB''s (%d leaves; the list is above).'], CASES{c}, runs(r).source, ...
            nnz(ismember(leaves.status, {'FAIL', 'missing'})));
        assert(isequal(fieldnames(new), fieldnames(ref)), 'the same variables as MATLAB''s file');
        n_compared = n_compared + nnz(~strcmp(leaves.status, 'excluded'));
        exact = [new.results_all.summary.stats.exact];
        assert(all(exact == ~strcmp(CASES{c}, 'drawn')), 'tiny and taud enumerate the patterns, drawn draws them');

        % 3. What the figure calls
        got = resolve_data_file('', runs(r).dir, {fullfile(runs(r).dir, STAGE)}, '*_results.mat', ...
            'Run run_memory_capacity first');
        assert(strcmp(got, fullfile(mine.folder, mine.name)), 'resolve_data_file finds the imported file');
        sources_used{end + 1} = runs(r).source; %#ok<SAGROW>
    end
end

fprintf('PASS test_rust_import_memory_capacity: %d plans (%s), %d leaves compared, from %s (%.1f s)\n', numel(CASES), ...
    strjoin(CASES, ', '), n_compared, strjoin(unique(sources_used, 'stable'), ' and '), toc(t_start));
