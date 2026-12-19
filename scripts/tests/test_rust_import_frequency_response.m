%% test_rust_import_frequency_response.m
% T4 of the Rust crate's docs/Rust_Analyses_Plan.md for the stage
% frequency_response: the crate's file for a plan, imported (import_rust_run,
% rust_import_frequency_response), against the frequency_response_data.mat that MATLAB's
% OWN stage wrote for the same plan, EVERY LEAF, under the Rust-against-
% MATLAB profile (rust_import_compare, rust_import_tol_settings).
%
% THE FIXTURE, scripts/tests/fixtures/rust_import/frequency_response/tiny/
% (make_rust_import_reference wrote it; reference.json says from what):
%   plan.json   the plan both sides ran (the crate's plans/tiny/frequency_response.json)
%   matlab/     frequency_response/frequency_response_data.mat as MATLAB's stage wrote it,
%               reading the outlier_spectra reference of the same plan name
%   rust/       the crate's frequency_response.h5 for the plan, a stored copy
% The stage reads outlier_spectra's file: both sides read the fixture of
% outlier_spectra of the same plan name (MATLAB its matlab half when the
% reference was made, the crate its rust half), so the whole chain compared
% here is the crate's against MATLAB's.
%
% WHERE THE CRATE'S FILE COMES FROM: the stored copy always; and where the
% fracres binary is found (rust_repo_dir) it is ALSO run on plan.json, on
% the stored copy of outlier_spectra's file, and its file imported and
% compared. The test says which it did.
%
% WHAT IS COMPARED, per source:
%   1. import_rust_run imports the stage;
%   2. every leaf of settings, runs and matched, after
%      rust_import_fresp_align: the eigenvalues of the mean part and a
%      plane's spectrum are sets (the two of a conjugate pair fall either
%      way), the residuals that are zero at a root are rounding on both
%      sides, and the two that have a pole where a tested eigenvalue is a
%      slow block's own are not defined there. The run order is MATLAB's;
%   3. what the figures call: fresp_fig_load.
%
% Asserts; prints the comparison's summary and one PASS line. No simulation
% in MATLAB, no pool; a few seconds. Assumes setup_paths has run.
%
% See also: import_rust_run, rust_import_compare, make_rust_import_reference,
%           test_rust_import_outlier_spectra

STAGE = 'frequency_response';
FILE = 'frequency_response_data.mat';
% The tiny plan, and the same plan with a dendritic time constant per neuron
% (the crate's plans/cases/frequency_response/taud.json, tau_d_spread 0.1): fixtures tiny and taud.
CASES = {'tiny', 'taud'};
for c_case = 1:numel(CASES)
CASE = CASES{c_case};
t_start = tic;
root = fileparts(which('setup_paths'));
fixtures = fullfile(root, 'scripts', 'tests', 'fixtures', 'rust_import');
F = fullfile(fixtures, STAGE, CASE);
INPUT = fullfile(fixtures, 'outlier_spectra', CASE, 'rust');     % the crate's outlier_spectra file of the plan
assert(isfolder(fullfile(F, 'matlab')) && isfolder(fullfile(F, 'rust')) && isfolder(INPUT), ...
    'The fixture %s is incomplete: make_rust_import_reference makes it (outlier_spectra first).', F);
[~, bin] = rust_repo_dir();
work = tempname;
mkdir(work);
cleanup = onCleanup(@() rmdir(work, 's'));
plan = rust_plan_read(fullfile(F, 'plan.json'));
ref = load(fullfile(F, 'matlab', STAGE, FILE));

runs = struct('source', 'the stored copy', 'dir', fullfile(work, 'stored'));
copyfile(fullfile(F, 'rust'), runs(1).dir);
if ~isempty(bin)
    fresh = fullfile(work, 'fracres');
    copyfile(INPUT, fresh);
    mode_args = '';
    if ~isempty(plan.mode); mode_args = sprintf(' --mode %s', plan.mode); end
    cmd = sprintf('"%s" stage %s --plan "%s"%s --out "%s"', bin, STAGE, fullfile(F, 'plan.json'), mode_args, fresh);
    [status, text] = system(cmd);
    if status ~= 0 && (contains(text, 'takes no plan yet') || (contains(text, '--plan') && contains(text, 'unexpected argument')))
        fprintf('  note: %s does not take a plan for %s (built before it did): only the stored copy is tested\n', bin, STAGE);
        bin = '';
    else
        assert(status == 0, 'fracres failed (%d):\n  %s\n%s', status, cmd, text);
        delete(fullfile(fresh, 'outlier_spectra', '*'));            % the input is not this test's to import
        rmdir(fullfile(fresh, 'outlier_spectra'));
        runs(2) = struct('source', ['fracres run now (' bin ')'], 'dir', fresh);
    end
end

n_compared = 0;
sources = {};
for r = 1:numel(runs)
    fprintf('%s, plan ''%s'', %s:\n', STAGE, CASE, runs(r).source);
    % 1. The import
    report = import_rust_run(runs(r).dir, 'verbose', 'near-none');
    assert(isequal(report.stages.name, {STAGE}) && strcmp(report.stages.status{1}, 'imported'), 'the stage is imported');
    new = load(fullfile(runs(r).dir, STAGE, FILE));
    assert(isempty(setxor(fieldnames(new), fieldnames(ref))), 'the same variables as MATLAB''s file');

    % 2. Leaf by leaf
    assert(isequal({new.runs.network}, {ref.runs.network}) && isequal({new.runs.condition}, {ref.runs.condition}), ...
        'the runs in MATLAB''s order');
    [new, note] = rust_import_fresp_align(ref, new);
    fprintf(['  aligned first (rust_import_fresp_align): %d spectra put in MATLAB''s order, %d first eigenvalues conjugated; ' ...
        '%d residuals below 1e-8 on both sides and %d at a pole not compared\n'], note.spectra, note.conjugated, ...
        note.residuals, note.undefined);
    [ok, leaves] = rust_import_compare(STAGE, ref, new);
    assert(ok, 'test_rust_import_frequency_response:Differs', '%s: the imported stage differs from MATLAB''s (%d leaves; listed above).', ...
        runs(r).source, nnz(ismember(leaves.status, {'FAIL', 'missing'})));
    n_compared = n_compared + nnz(~strcmp(leaves.status, 'excluded'));
    assert(any([ref.runs.has_slow]) && any(~[ref.runs.has_slow]), 'runs with and without slow variables');
    has_outlier = arrayfun(@(x) x.structural.has_outlier, ref.runs);
    assert(any(has_outlier) && any(~has_outlier), 'a network with a structural outlier and one without');

    % 3. What the figures call
    D = fresp_fig_load('', runs(r).dir);
    assert(numel(D.runs) == numel(ref.runs), 'fresp_fig_load reads the imported file');
    sources{end + 1} = runs(r).source; %#ok<SAGROW>
end

fprintf('PASS test_rust_import_frequency_response: plan ''%s'', %d runs, %d leaves compared, from %s (%.1f s)\n', CASE, ...
    numel(ref.runs), n_compared, strjoin(unique(sources, 'stable'), ' and '), toc(t_start));
end
