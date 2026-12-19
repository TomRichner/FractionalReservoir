%% test_rust_import_outlier_spectra.m
% T4 of the Rust crate's docs/Rust_Analyses_Plan.md for the stage
% outlier_spectra: the crate's file for a plan, imported (import_rust_run,
% rust_import_outlier_spectra, rust_import_ospec_run), against the files
% that MATLAB's OWN stage wrote for the same plan, EVERY LEAF, under the
% Rust-against-MATLAB profile (rust_import_compare, rust_import_tol_settings).
%
% THE FIXTURE, scripts/tests/fixtures/rust_import/outlier_spectra/tiny/
% (make_rust_import_reference wrote it; reference.json says from what):
%   plan.json   the plan both sides ran (the crate's
%               plans/tiny/outlier_spectra.json): 40 neurons, 18 runs = the
%               reference (full, over the long window), EEx1p25 (neither
%               pass) and EEx1p5 (full, short window) x 3 conditions x 2 seeds
%   matlab/     outlier_spectra/ospec_index.mat and one ospec_*.mat per run,
%               as run_outlier_spectra_stage and ospec_run wrote them
%   rust/       the crate's outlier_spectra.h5 for the plan, a stored copy
%
% WHERE THE CRATE'S FILE COMES FROM: the stored copy always; and where the
% fracres binary is found (rust_repo_dir) it is ALSO run on plan.json and
% its file imported and compared, so that a stored copy the crate has moved
% on from cannot pass unseen. The test says which it did.
%
% WHAT IS COMPARED, per source:
%   1. import_rust_run imports the stage;
%   2. every run file: R, leaf by leaf (rust_import_ospec_compare). An
%      eigenvalue problem has no order and no phase, so the import's spectra
%      are first put in MATLAB's order and its eigenvectors in MATLAB's
%      phase, and what is not defined (an eigenvector of a degenerate
%      eigenvalue, an eigenvalue on a Jordan block to more than 1e-6) is
%      counted and not compared: rust_import_ospec_align has the rules,
%      which are those of the crate's own test of this stage. A run MATLAB
%      found to contract is held to the stable classes, any other to the
%      chaotic ones;
%   3. the index: runs is a table with MATLAB's variables in MATLAB's order
%      and is compared column by column; settings leaf by leaf;
%   4. what the figures call: ospec_read_index, ospec_load_run and
%      ospec_measures on every imported run, and outlier_fig_data's four
%      reductions (the data of Figure 4 and S7 A, C).
%
% Asserts; prints the comparison's summary and one PASS line. No simulation
% in MATLAB, no pool; a few seconds. Assumes setup_paths has run.
%
% See also: import_rust_run, rust_import_ospec_compare, rust_import_ospec_align,
%           make_rust_import_reference, test_rust_import_outlier_structures

STAGE = 'outlier_spectra';
% The tiny plan, and the same plan with a dendritic time constant per neuron
% (the crate's plans/cases/outlier_spectra/taud.json, tau_d_spread 0.1): fixtures tiny and taud.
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
ref = load(fullfile(ref_dir, 'ospec_index.mat'));
assert(all(ref.runs.ok), 'MATLAB''s reference has a failed run.');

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

n_compared = 0;
sources = {};
for r = 1:numel(runs)
    fprintf('%s, plan ''%s'', %s:\n', STAGE, CASE, runs(r).source);
    % 1. The import
    report = import_rust_run(runs(r).dir, 'verbose', 'near-none');
    assert(isequal(report.stages.name, {STAGE}) && strcmp(report.stages.status{1}, 'imported'), 'the stage is imported');
    new_dir = fullfile(runs(r).dir, STAGE);

    % 2. Every run file
    out = rust_import_ospec_compare(ref_dir, new_dir, ref.runs.file');
    assert(out.ok, 'test_rust_import_outlier_spectra:Differs', '%s: %d leaves of the imported runs differ from MATLAB''s (listed above).', ...
        runs(r).source, size(out.failed, 1));
    assert(out.n_stable > 0 && out.n_other > 0, 'the plan has runs that contract and runs that do not');
    n_compared = n_compared + out.n_compared;

    % 3. The index
    new = load(fullfile(new_dir, 'ospec_index.mat'));
    assert(istable(new.runs) && isequal(new.runs.Properties.VariableNames, ref.runs.Properties.VariableNames), ...
        'runs is a table with MATLAB''s variables in MATLAB''s order');
    a = struct('runs', table2struct(ref.runs, 'ToScalar', true), 'settings', ref.settings);
    b = struct('runs', table2struct(new.runs, 'ToScalar', true), 'settings', new.settings);
    [ok, leaves] = rust_import_compare(STAGE, a, b);
    assert(ok, 'test_rust_import_outlier_spectra:Index', '%s: the imported index differs from MATLAB''s.', runs(r).source);
    n_compared = n_compared + nnz(~strcmp(leaves.status, 'excluded'));

    % 4. What the figures call
    [index, ~, folder] = ospec_read_index(runs(r).dir);
    assert(height(index) == height(ref.runs) && strcmp(folder, new_dir), 'ospec_read_index reads the imported folder');
    for k = 1:height(index)
        R = ospec_load_run(runs(r).dir, k);
        m = ospec_measures(R);
        m_ref = ospec_measures(ospec_load_run(ref_dir, k));
        assert(abs(m.row.structural_ratio - m_ref.row.structural_ratio) <= 1e-9 * abs(m_ref.row.structural_ratio), ...
            'ospec_measures: the structural ratio of run %d', k);
    end
    cfg = struct('run_dir', runs(r).dir, 'data_file', '', 'conditions', {{}}, 'seed', [], 'verbose', 'near-none');
    WANT = {'dose', 'dose'; 'plane', {'reference', 'EEx1p5'}; 'slow', {'reference', 'EEx1p5'}; 'dwell', {'reference'}};
    for w = 1:size(WANT, 1)
        D = outlier_fig_data(cfg, 'test_rust_import_outlier_spectra', WANT{w, 1}, 'networks', WANT{w, 2});
        assert(isstruct(D) && ~isempty(fieldnames(D)), 'outlier_fig_data reduces the imported stage (%s)', WANT{w, 1});
    end
    sources{end + 1} = runs(r).source; %#ok<SAGROW>
end

fprintf('PASS test_rust_import_outlier_spectra: plan ''%s'', %d runs, %d leaves compared, from %s (%.1f s)\n', CASE, ...
    height(ref.runs), n_compared, strjoin(unique(sources, 'stable'), ' and '), toc(t_start));
end
