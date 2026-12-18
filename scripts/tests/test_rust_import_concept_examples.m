%% test_rust_import_concept_examples.m
% T4 of the Rust crate's docs/Rust_Analyses_Plan.md for the stage
% concept_examples: the crate's file for a plan, imported
% (import_rust_run, rust_import_concept_examples), against the .mat that
% MATLAB's OWN stage wrote for the same plan, EVERY LEAF, under the
% Rust-against-MATLAB profile (rust_import_compare,
% rust_import_tol_settings).
%
% THE FIXTURES, scripts/tests/fixtures/rust_import/concept_examples/<case>/
% (make_rust_import_reference wrote them; reference.json says from what):
%   plan.json   the plan both sides ran
%   matlab/     concept_examples.mat as run_concept_examples_stage wrote it
%   rust/       the crate's concept_examples.h5 for the plan, a stored copy
% Cases:
%   tiny   the crate's plans/tiny/concept_examples.json: four examples
%          (the three regimes of Figure 1 and a low-rank one), six gallery
%          structures of every kind, the kicked run with half of each type
%          kicked (the neurons drawn from the stage's private stream)
%   bare   one example, no gallery, no Lyapunov estimate, no kicked run:
%          the empty lists, the NaN exponent and the empty kicked struct
%
% WHERE THE CRATE'S FILE COMES FROM. The stored copy is always imported and
% compared, so the test runs on a machine without Rust. Where the fracres
% binary is found (the environment variable FRACRES_BIN, else
% target/release/fracres of the FractionalReservoirRust checkout beside
% this repository's main checkout; rust_repo_dir), it is ALSO run on
% plan.json and its file imported and compared, so that a stored copy the
% crate has moved on from cannot pass unseen. The test says which it did.
% A binary that does not know --plan (built before the option) is said to
% be too old and is not a failure; any other failure of the binary is.
%
% Checks, per case and source:
%   1. import_rust_run imports the stage and writes run_manifest.mat and
%      rust_import.json;
%   2. every leaf of MATLAB's file is in the import, with its size and
%      class, within its class's tolerance, exact where the profile names
%      no class; nothing is in the import that MATLAB's file lacks; the
%      only leaves left out are the profile's 'excluded';
%   3. cx_load reads the imported folder (what the figures call).
%
% Asserts; prints the comparison's summary per case and one PASS line. No
% simulation in MATLAB, no pool; under 5 s. Assumes setup_paths has run.
%
% See also: import_rust_run, rust_import_compare, make_rust_import_reference,
%           test_rust_import_run, test_rust_import_figures

STAGE = 'concept_examples';
CASES = {'tiny', 'bare'};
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
    ref = load(fullfile(F, 'matlab', STAGE, [STAGE '.mat']));

    % The runs the plan expects to be stable, as key prefixes of the file.
    stable = {};
    if isfield(plan.expect, 'stable')
        keys = cellstr(plan.expect.stable);
        at = find(ismember({ref.examples.key}, keys));
        stable = arrayfun(@(k) sprintf('examples(%d)', k), at, 'UniformOutput', false);
        if ~isempty(ref.kicked) && ismember(ref.kicked.key, keys); stable{end + 1} = 'kicked'; end %#ok<SAGROW>
    end

    % The stored copy, and the binary's file where there is a binary.
    runs = struct('source', 'the stored copy', 'dir', fullfile(work, [CASES{c} '_stored']));
    copyfile(fullfile(F, 'rust'), runs(1).dir);
    if ~isempty(bin)
        fresh = fullfile(work, [CASES{c} '_fracres']);
        mode_args = '';
        if ~isempty(plan.mode); mode_args = sprintf(' --mode %s', plan.mode); end
        cmd = sprintf('"%s" stage %s --plan "%s"%s --out "%s"', bin, STAGE, fullfile(F, 'plan.json'), mode_args, fresh);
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

        % 2. Leaf by leaf against MATLAB's own file
        new = load(fullfile(runs(r).dir, STAGE, [STAGE '.mat']));
        fprintf('%s, plan ''%s'', %s:\n', STAGE, CASES{c}, runs(r).source);
        [ok, leaves] = rust_import_compare(STAGE, ref, new, 'stable', stable);
        assert(ok, 'test_rust_import_concept_examples:Differs', ['Plan ''%s'', %s: the imported stage differs from ' ...
            'MATLAB''s (%d leaves; the list is above).'], CASES{c}, runs(r).source, ...
            nnz(ismember(leaves.status, {'FAIL', 'missing'})));
        assert(isequal(fieldnames(new), fieldnames(orderfields(ref))) || isempty(setxor(fieldnames(new), fieldnames(ref))), ...
            'the same variables as MATLAB''s file');
        n_compared = n_compared + nnz(~strcmp(leaves.status, 'excluded'));
        % The plan's stable runs were compared as stable ones: seven state leaves each.
        assert(nnz(strcmp(leaves.class, 'STATE_STABLE')) == 7 * numel(stable), 'the stable runs take the stable class');

        % 3. What the figures call
        C = cx_load(runs(r).dir);
        assert(isequal({C.examples.key}, {ref.examples.key}), 'cx_load: the examples in order');
        assert(isequal(size(C.gallery), size(ref.gallery)) && isequal(isempty(C.kicked), isempty(ref.kicked)), ...
            'cx_load: the gallery and the kicked run as MATLAB has them');
        sources_used{end + 1} = runs(r).source; %#ok<SAGROW>
    end
end

fprintf('PASS test_rust_import_concept_examples: %d plans (%s), %d leaves compared, from %s (%.1f s)\n', numel(CASES), ...
    strjoin(CASES, ', '), n_compared, strjoin(unique(sources_used, 'stable'), ' and '), toc(t_start));
