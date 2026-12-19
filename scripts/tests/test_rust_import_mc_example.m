%% test_rust_import_mc_example.m
% T4 of the Rust crate's docs/Rust_Analyses_Plan.md for the stage
% mc_example: the crate's file for a plan, imported (import_rust_run,
% rust_import_mc_example), against the file that MATLAB's stage's lines
% wrote for the same plan, EVERY LEAF, under the Rust-against-MATLAB profile
% (rust_import_compare, rust_import_tol_settings).
%
% THE FIXTURES, scripts/tests/fixtures/rust_import/mc_example/<case>/
% (make_rust_import_reference wrote them; reference.json says from what):
%   plan.json   the plan both sides ran
%   matlab/     mc_example/mc_example_data.mat as rust_import_ref_mc_example
%               (run_memory_capacity_example's lines at the plan's sizes)
%               wrote it
%   rust/       the crate's mc_example.h5 for the plan, a stored copy
% Cases:
%   tiny    the three conditions of 3cond on seeds [3 4], 40 neurons, the
%           reconstructions of 15 delays (the delays S9 A draws)
%
% WHERE THE CRATE'S FILE COMES FROM: the stored copy always, and the fracres
% binary run now on plan.json where it is found (rust_repo_dir), as
% test_rust_import_concept_examples says.
%
% Checks, per case and source:
%   1. import_rust_run imports the stage and writes run_manifest.mat and
%      rust_import.json;
%   2. every leaf of MATLAB's file is in the import, within its class's
%      tolerance, exact where the profile names no class (the delayed
%      inputs and the test columns of every prediction among them);
%      nothing is in the import that MATLAB's lacks; the only leaves left
%      out are the profile's 'excluded';
%   3. the four predictions S9 A draws are there.
%
% Asserts; prints the comparison's summary per case and one PASS line. No
% simulation in MATLAB, no pool; under 5 s. Assumes setup_paths has run.
%
% See also: import_rust_run, rust_import_compare, make_rust_import_reference,
%           test_rust_import_memory_capacity, test_rust_import_mc_gain_sweep

STAGE = 'mc_example';
CASES = {'tiny', 'taud'};   % taud: tiny with tau_d_spread 0.1 (item 14): settings.tau_d_spread and the variable tau_d_vector
PATTERN = 'mc_example_data.mat';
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
    assert(isscalar(found), 'MATLAB''s file in %s', fullfile(F, 'matlab', STAGE));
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
        assert(isscalar(mine), 'the imported file');

        % 2. Leaf by leaf against MATLAB's own file
        new = load(fullfile(mine.folder, mine.name));
        fprintf('%s, plan ''%s'', %s:\n', STAGE, CASES{c}, runs(r).source);
        [ok, leaves] = rust_import_compare(STAGE, ref, new);
        assert(ok, 'test_rust_import_mc_example:Differs', ['Plan ''%s'', %s: the imported stage differs from ' ...
            'MATLAB''s (%d leaves; the list is above).'], CASES{c}, runs(r).source, ...
            nnz(ismember(leaves.status, {'FAIL', 'missing'})));
        % As sets: load lists a file's variables in an order of the file's own,
        % which is not the order save was given (MATLAB's taud file lists
        % base_args first and tau_d_vector last; the import, saved with the
        % same list, lists them otherwise).
        assert(isequal(sort(fieldnames(new)), sort(setdiff(fieldnames(ref), {'base_args', 'condition_args'}))), ...
            'MATLAB''s variables but the two the profile excludes');
        n_compared = n_compared + nnz(~strcmp(leaves.status, 'excluded'));

        % 3. What S9 A draws (fig_memory_capacity_example's recon_delays)
        full = strcmp(new.condition_names, 'sfa3_stdc2');
        P = new.results{full}.predictions;
        assert(numel(P) >= 15 && all(arrayfun(@(d) numel(P(d).y_pred) >= 10, [1 5 10 15])), ...
            'the predictions of the delays 1, 5, 10 and 15');
        sources_used{end + 1} = runs(r).source; %#ok<SAGROW>
    end
end

fprintf('PASS test_rust_import_mc_example: %d plans (%s), %d leaves compared, from %s (%.1f s)\n', numel(CASES), ...
    strjoin(CASES, ', '), n_compared, strjoin(unique(sources_used, 'stable'), ' and '), toc(t_start));
