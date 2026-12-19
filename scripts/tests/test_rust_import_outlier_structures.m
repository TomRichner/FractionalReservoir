%% test_rust_import_outlier_structures.m
% T4 of the Rust crate's docs/Rust_Analyses_Plan.md for the stage
% outlier_structures: the crate's file for a plan, imported
% (import_rust_run, rust_import_outlier_structures, rust_import_ospec_run),
% against the files that MATLAB's OWN stage wrote for the same plan, EVERY
% LEAF, under the Rust-against-MATLAB profile (rust_import_compare,
% rust_import_tol_settings).
%
% THE FIXTURE, scripts/tests/fixtures/rust_import/outlier_structures/tiny/
% (make_rust_import_reference wrote it; reference.json says from what):
%   plan.json   the plan both sides ran (the crate's
%               plans/tiny/outlier_structures.json): 40 neurons, five
%               networks of every target, three conditions, two seeds; the
%               structural check passes some weight draws and fails others,
%               so 18 of the 30 planned runs are made
%   matlab/     outlier_structures/ostruct_index.mat, ospec_index.mat and
%               one ospec_*.mat per run made
%   rust/       the crate's outlier_structures.h5 for the plan, a stored copy
%
% WHERE THE CRATE'S FILE COMES FROM: the stored copy always, and the
% fracres binary as well where it is found (rust_repo_dir); the test says
% which it did.
%
% WHAT IS COMPARED, per source:
%   1. import_rust_run imports the stage;
%   2. every run file: R, leaf by leaf, as test_rust_import_outlier_spectra
%      compares them (rust_import_ospec_compare, rust_import_ospec_align);
%   3. the two indexes: runs_table, checks and runs are tables with
%      MATLAB's variables in MATLAB's order and are compared column by
%      column, the rows of the runs the check skipped included; settings
%      and networks leaf by leaf;
%   4. what the figures call: ostruct_load with its measures
%      (ospec_measures and ostruct_mode_measures on every run made) and
%      ostruct_figure_data, whose keys must be MATLAB's.
%
% Asserts; prints the comparison's summary and one PASS line. No simulation
% in MATLAB, no pool; a few seconds. Assumes setup_paths has run.
%
% See also: import_rust_run, rust_import_ospec_compare, rust_import_ospec_align,
%           make_rust_import_reference, test_rust_import_outlier_spectra

STAGE = 'outlier_structures';
% The tiny plan, and the same plan with a dendritic time constant per neuron
% (the crate's plans/cases/outlier_structures/taud.json, tau_d_spread 0.1): fixtures tiny and taud.
CASES = {'tiny', 'taud'};
for c_case = 1:numel(CASES)
CASE = CASES{c_case};
t_start = tic;
root = fileparts(which('setup_paths'));
F = fullfile(root, 'scripts', 'tests', 'fixtures', 'rust_import', STAGE, CASE);
assert(isfolder(fullfile(F, 'matlab')) && isfolder(fullfile(F, 'rust')), ...
    'The fixture %s is incomplete: make_rust_import_reference makes it.', F);
[~, bin] = rust_repo_dir();
work = tempname;
mkdir(work);
cleanup = onCleanup(@() rmdir(work, 's'));
plan = rust_plan_read(fullfile(F, 'plan.json'));
ref_dir = fullfile(F, 'matlab', STAGE);
ref = load(fullfile(ref_dir, 'ostruct_index.mat'));
ref_inner = load(fullfile(ref_dir, 'ospec_index.mat'));
assert(all(ref_inner.runs.ok), 'MATLAB''s reference has a failed run.');
assert(any(~ref.runs_table.checked) && any(ref.runs_table.checked), 'the plan has runs the check skips and runs it lets through');
ref_keys = ostruct_figure_data(struct('run_dir', fullfile(F, 'matlab'), 'data_file', '', 'conditions', {{}}, ...
    'verbose', 'near-none'), 'test_rust_import_outlier_structures').keys;

runs = struct('source', 'the stored copy', 'dir', fullfile(work, 'stored'));
copyfile(fullfile(F, 'rust'), runs(1).dir);
if ~isempty(bin)
    fresh = fullfile(work, 'fracres');
    mode_args = '';
    if ~isempty(plan.mode); mode_args = sprintf(' --mode %s', plan.mode); end
    cmd = sprintf('"%s" stage %s --plan "%s"%s --out "%s"', bin, STAGE, fullfile(F, 'plan.json'), mode_args, fresh);
    [status, text] = system(cmd);
    if status ~= 0 && (contains(text, 'takes no plan yet') || (contains(text, '--plan') && contains(text, 'unexpected argument')))
        fprintf('  note: %s does not take a plan for %s (built before it did): only the stored copy is tested\n', bin, STAGE);
        bin = '';
    else
        assert(status == 0, 'fracres failed (%d):\n  %s\n%s', status, cmd, text);
        runs(2) = struct('source', ['fracres run now (' bin ')'], 'dir', fresh);
    end
end

as_columns = @(T) table2struct(T, 'ToScalar', true);
n_compared = 0;
sources = {};
for r = 1:numel(runs)
    fprintf('%s, plan ''%s'', %s:\n', STAGE, CASE, runs(r).source);
    % 1. The import
    report = import_rust_run(runs(r).dir, 'verbose', 'near-none');
    assert(isequal(report.stages.name, {STAGE}) && strcmp(report.stages.status{1}, 'imported'), 'the stage is imported');
    new_dir = fullfile(runs(r).dir, STAGE);

    % 2. Every run file
    out = rust_import_ospec_compare(ref_dir, new_dir, ref_inner.runs.file');
    assert(out.ok, 'test_rust_import_outlier_structures:Differs', '%s: %d leaves of the imported runs differ from MATLAB''s (listed above).', ...
        runs(r).source, size(out.failed, 1));
    n_compared = n_compared + out.n_compared;

    % 3. The indexes
    new = load(fullfile(new_dir, 'ostruct_index.mat'));
    new_inner = load(fullfile(new_dir, 'ospec_index.mat'));
    for t = {'runs_table', 'checks'}
        assert(istable(new.(t{1})) && isequal(new.(t{1}).Properties.VariableNames, ref.(t{1}).Properties.VariableNames), ...
            '%s is a table with MATLAB''s variables in MATLAB''s order', t{1});
    end
    assert(istable(new_inner.runs) && isequal(new_inner.runs.Properties.VariableNames, ref_inner.runs.Properties.VariableNames), ...
        'runs is a table with MATLAB''s variables in MATLAB''s order');
    a = struct('runs_table', as_columns(ref.runs_table), 'checks', as_columns(ref.checks), 'settings', ref.settings, ...
        'networks', ref.networks, 'ospec', struct('runs', as_columns(ref_inner.runs), 'settings', ref_inner.settings));
    b = struct('runs_table', as_columns(new.runs_table), 'checks', as_columns(new.checks), 'settings', new.settings, ...
        'networks', new.networks, 'ospec', struct('runs', as_columns(new_inner.runs), 'settings', new_inner.settings));
    [ok, leaves] = rust_import_compare(STAGE, a, b);
    assert(ok, 'test_rust_import_outlier_structures:Index', '%s: the imported indexes differ from MATLAB''s.', runs(r).source);
    n_compared = n_compared + nnz(~strcmp(leaves.status, 'excluded'));

    % 4. What the figures call
    S = ostruct_load(runs(r).dir);
    S_ref = ostruct_load(fullfile(F, 'matlab'));
    assert(isequal(S.idx, S_ref.idx) && height(S.T) == height(S_ref.T), 'ostruct_load reads the runs MATLAB''s stage made');
    assert(isequal(S.T.target, S_ref.T.target) && isequal(S.T.key, S_ref.T.key), 'ostruct_load: the keys and targets of the rows');
    D = ostruct_figure_data(struct('run_dir', runs(r).dir, 'data_file', '', 'conditions', {{}}, 'verbose', 'near-none'), ...
        'test_rust_import_outlier_structures');
    assert(isequal(D.keys, ref_keys), 'ostruct_figure_data: the networks in MATLAB''s order');
    sources{end + 1} = runs(r).source; %#ok<SAGROW>
end

fprintf('PASS test_rust_import_outlier_structures: plan ''%s'', %d runs made of %d planned, %d leaves compared, from %s (%.1f s)\n', ...
    CASE, height(ref_inner.runs), height(ref.runs_table), n_compared, strjoin(unique(sources, 'stable'), ' and '), toc(t_start));
end
