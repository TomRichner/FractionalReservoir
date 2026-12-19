%% test_rust_import_mc_gain_sweep.m
% T4 of the Rust crate's docs/Rust_Analyses_Plan.md for the stage
% mc_gain_sweep: the crate's files for a plan, imported (import_rust_run,
% rust_import_mc_gain_sweep), against the files MATLAB's OWN stage
% (mc_gain_sweep_stage_plan, run_mc_gain_sweep_stage) wrote for the same
% plan, EVERY LEAF, under the Rust-against-MATLAB profile
% (rust_import_compare, rust_import_tol_settings).
%
% THE FIXTURES, scripts/tests/fixtures/rust_import/mc_gain_sweep/<case>/
% (make_rust_import_reference wrote them; reference.json says from what):
%   plan.json   the plan both sides ran
%   matlab/     mc_gain_sweep_<grid>/mc_gain_sweep/mc_gain_sweep_results.mat
%               per grid, as MATLAB's stage wrote them
%   rust/       the crate's mc_gain_sweep/<grid>.h5 for the plan, a stored copy
% Cases:
%   tiny    both grids the paper draws on 40 neurons and two networks: the
%           gain (0.15, 0.3) by the self-coupling (-1, 0, 0.5) through the
%           synaptic readout, and the Wiener noise (0, 0.005, 0.02) at gain
%           0.3 through the filtered readout; every run contracts
%
% HOW T IS COMPARED. T is a MATLAB table, which the leaf comparison would
% take whole and exactly; it is compared as its columns (table2struct,
% 'ToScalar'), each by its class (<grid>.T.<column>), after a check that
% the two tables have the same columns in the same order.
%
% WHERE THE CRATE'S FILES COME FROM: the stored copy always, and the fracres
% binary run now on plan.json where it is found (rust_repo_dir), as
% test_rust_import_concept_examples says.
%
% Checks, per case and source:
%   1. import_rust_run imports the stage and writes run_manifest.mat and
%      rust_import.json;
%   2. per grid, every leaf of MATLAB's T and settings is in the import,
%      within its class's tolerance, exact where the profile names no
%      class; nothing is in the import that MATLAB's lacks; the only leaves
%      left out are the profile's 'excluded';
%   3. read_mc_gain_sweep, which every figure of the grids calls, reads the
%      imported folders through resolve_mc_gain_sweep.
%
% Asserts; prints the comparison's summary per case and one PASS line. No
% simulation in MATLAB, no pool; under 5 s. Assumes setup_paths has run.
%
% See also: import_rust_run, rust_import_compare, make_rust_import_reference,
%           test_rust_import_memory_capacity, test_rust_import_mc_example

STAGE = 'mc_gain_sweep';
CASES = {'tiny', 'taud'};   % taud: tiny with tau_d_spread 0.1 (item 14), in every run's settings.model_args
GRIDS = {'selfcoupling', 'noise1d_wiener'};
t_start = tic;
root = fileparts(which('setup_paths'));
fixtures = fullfile(root, 'scripts', 'tests', 'fixtures', 'rust_import', STAGE);
[~, bin] = rust_repo_dir();
work = tempname;
mkdir(work);
cleanup = onCleanup(@() rmdir(work, 's'));
n_compared = 0;
sources_used = {};
result_file = @(run_dir, grid) fullfile(run_dir, ['mc_gain_sweep_' grid], 'mc_gain_sweep', 'mc_gain_sweep_results.mat');

for c = 1:numel(CASES)
    F = fullfile(fixtures, CASES{c});
    assert(isfolder(fullfile(F, 'matlab')) && isfolder(fullfile(F, 'rust')), ...
        'The fixture %s is incomplete: make_rust_import_reference makes it.', F);
    plan = rust_plan_read(fullfile(F, 'plan.json'));
    ref = struct();
    for g = 1:numel(GRIDS)
        ref.(GRIDS{g}) = load(result_file(fullfile(F, 'matlab'), GRIDS{g}));
    end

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

        % 2. Leaf by leaf against MATLAB's own files, T column by column
        mine = struct(); theirs = struct();
        for g = 1:numel(GRIDS)
            new = load(result_file(runs(r).dir, GRIDS{g}));
            old = ref.(GRIDS{g});
            assert(isequal(fieldnames(new), fieldnames(old)), '%s: the same variables as MATLAB''s file', GRIDS{g});
            assert(istable(new.T) && isequal(new.T.Properties.VariableNames, old.T.Properties.VariableNames), ...
                '%s: T has MATLAB''s columns in MATLAB''s order', GRIDS{g});
            mine.(GRIDS{g}) = struct('T', table2struct(new.T, 'ToScalar', true), 'settings', new.settings);
            theirs.(GRIDS{g}) = struct('T', table2struct(old.T, 'ToScalar', true), 'settings', old.settings);
        end
        fprintf('%s, plan ''%s'', %s:\n', STAGE, CASES{c}, runs(r).source);
        [ok, leaves] = rust_import_compare(STAGE, theirs, mine);
        assert(ok, 'test_rust_import_mc_gain_sweep:Differs', ['Plan ''%s'', %s: the imported stage differs from ' ...
            'MATLAB''s (%d leaves; the list is above).'], CASES{c}, runs(r).source, ...
            nnz(ismember(leaves.status, {'FAIL', 'missing'})));
        n_compared = n_compared + nnz(~strcmp(leaves.status, 'excluded'));

        % 3. What the figures call
        for g = 1:numel(GRIDS)
            D = resolve_mc_gain_sweep('run_dir', runs(r).dir, 'grid', GRIDS{g});
            assert(isstruct(D) && height(D.T) == height(ref.(GRIDS{g}).T), '%s: read_mc_gain_sweep reads the import', ...
                GRIDS{g});
        end
        sources_used{end + 1} = runs(r).source; %#ok<SAGROW>
    end
end

fprintf('PASS test_rust_import_mc_gain_sweep: %d plan(s) (%s), %d grids, %d leaves compared, from %s (%.1f s)\n', ...
    numel(CASES), strjoin(CASES, ', '), numel(GRIDS), n_compared, strjoin(unique(sources_used, 'stable'), ' and '), ...
    toc(t_start));
