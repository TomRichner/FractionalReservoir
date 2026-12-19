%% test_rust_import_uncoupled_reference.m
% T4 of the Rust crate's docs/Rust_Analyses_Plan.md for the stage
% uncoupled_reference: the crate's file for a plan, imported
% (import_rust_run, rust_import_uncoupled_reference), against what
% MATLAB's OWN stage wrote for the same plan, EVERY LEAF, under the
% Rust-against-MATLAB profile (rust_import_compare,
% rust_import_tol_settings).
%
% THE FIXTURE, scripts/tests/fixtures/rust_import/uncoupled_reference/tiny/
% (make_rust_import_reference wrote it; reference.json says from what):
%   plan.json   the plan both sides ran (two gains, two repetitions, three
%               conditions, 40 neurons)
%   matlab/     uncoupled_reference/uncoupled_reference_data.mat (ref,
%               settings) and of the stage's dated sweep folder
%               psa_object.mat and param_space_summary.mat, as
%               run_uncoupled_reference_stage wrote them
%   rust/       the crate's uncoupled_reference.h5 for the plan, a stored
%               copy
%
% The stored copy is always imported and compared; where the fracres binary
% is found it is also run on plan.json (see test_rust_import_sweeps).
%
% Checks, per source:
%   1. import_rust_run imports the stage (which errors unless MATLAB's
%      plan, grid and seeds are the crate's);
%   2. every leaf of MATLAB's files is in the import with its size and
%      class, within its class's tolerance (every run of this stage
%      contracts, so every measure is held to MEASURE_STABLE), exact where
%      the profile names no class; nothing in the import that MATLAB's
%      files lack but the profile's 'excluded';
%   3. the sweep folder's files repeat its object, from_dir loads it, and
%      the network MATLAB rebuilds from each job's seeds has the E:I weight
%      balance of the one the crate simulated (rust_import_psa_checks);
%   4. the reference file is where fig_leading_direction looks for it.
%
% Asserts; prints the comparison's summary per source and one PASS line. No
% simulation in MATLAB, no pool. Assumes setup_paths has run.
%
% A SECOND FIXTURE, .../uncoupled_reference/taud/: the same plan with
% tau_d_spread 0.1 (the crate's plans/cases/uncoupled_reference/taud.json).
% settings.tau_d_spread and the sweep's model default are then in MATLAB's
% files and in the import.
%
% See also: import_rust_run, rust_import_uncoupled_reference,
%           rust_import_compare, rust_import_psa_checks,
%           test_rust_import_sweeps

STAGE = 'uncoupled_reference';
CASES = {'tiny', 'taud'};   % taud: the tiny plan with a dendritic time constant per neuron (tau_d_spread 0.1)
PATTERN = 'uncoupled_reference/uncoupled_reference_nLevs_*';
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
    ref = stage_tree(fullfile(F, 'matlab'), PATTERN, struct());

    % Every run of a condition the plan expects to be stable, as key prefixes.
    stable = {};
    if isfield(plan.expect, 'stable')
        expected = cellstr(plan.expect.stable);
        at = find(ismember({ref.data.ref.name}, expected));
        stable = arrayfun(@(k) sprintf('data.ref(%d)', k), at, 'UniformOutput', false);
        for k = 1:numel(expected)
            R = ref.sweep.psa.results.(expected{k});
            assert(all(cellfun(@(r) r.LLE < 0, R)), 'the reference''s runs of %s contract', expected{k});
            stable = [stable, arrayfun(@(i) sprintf('sweep.psa.results.%s{%d}', expected{k}, i), 1:numel(R), ...
                'UniformOutput', false)]; %#ok<AGROW>
        end
    end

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

        % 2. Leaf by leaf against MATLAB's own files
        new = stage_tree(run_dir, PATTERN, ref);
        fprintf('%s, plan ''%s'', %s:\n', STAGE, CASES{c}, runs(r).source);
        [ok, leaves] = rust_import_compare(STAGE, ref, new, 'stable', stable);
        assert(ok, 'test_rust_import_uncoupled_reference:Differs', ['Plan ''%s'', %s: the imported stage differs from ' ...
            'MATLAB''s (%d leaves; the list is above).'], CASES{c}, runs(r).source, ...
            nnz(ismember(leaves.status, {'FAIL', 'missing'})));
        n_compared = n_compared + nnz(~strcmp(leaves.status, 'excluded'));
        assert(nnz(strcmp(leaves.class, 'MEASURE_STABLE')) > 0 && ~any(strcmp(leaves.class, 'MEASURE_CHAOTIC')), ...
            'every measure is one of a contracting run');

        % 3. The sweep folder: its files, from_dir, the rebuilt networks
        found = dir(fullfile(run_dir, PATTERN));
        assert(isscalar(found), 'one sweep folder');
        n_networks = n_networks + rust_import_psa_checks(fullfile(found.folder, found.name), ...
            fullfile(run_dir, STAGE, [STAGE '.h5']), '/sweep');

        % 4. Where the figure looks
        U = load(fullfile(run_dir, 'uncoupled_reference', 'uncoupled_reference_data.mat'));
        assert(isequal({U.ref.name}, {ref.data.ref.name}) && isfolder(U.settings.psa_dir), 'the reference file as the figure reads it');
        sources_used{end + 1} = runs(r).source; %#ok<SAGROW>
    end
end

fprintf(['PASS test_rust_import_uncoupled_reference: %d plan(s) (%s), %d leaves compared, %d networks rebuilt and checked ' ...
    'against the crate''s, from %s (%.1f s)\n'], numel(CASES), strjoin(CASES, ', '), n_compared, n_networks, ...
    strjoin(unique(sources_used, 'stable'), ' and '), toc(t_start));

function T = stage_tree(run_dir, pattern, like)
% The stage's data file and its sweep folder as one struct; with LIKE, the
% sweep folder down to the files that tree holds.
T = struct();
T.data = load(fullfile(run_dir, 'uncoupled_reference', 'uncoupled_reference_data.mat'));
found = dir(fullfile(run_dir, pattern));
assert(isscalar(found), '%s: one folder %s expected, %d found', run_dir, pattern, numel(found));
only = {};
if isfield(like, 'sweep'); only = fieldnames(like.sweep)'; end
T.sweep = rust_import_psa_tree(fullfile(found.folder, found.name), only);
end
