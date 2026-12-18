%% test_rust_import_eigenvalue_density.m
% T4 of the Rust crate's docs/Rust_Analyses_Plan.md for the stage
% eigenvalue_density: the crate's file for a plan, imported (import_rust_run,
% rust_import_eigenvalue_density), against the eigenvalue_density_data.mat that MATLAB's
% OWN stage wrote for the same plan, EVERY LEAF, under the Rust-against-
% MATLAB profile (rust_import_compare, rust_import_tol_settings).
%
% THE FIXTURE, scripts/tests/fixtures/rust_import/eigenvalue_density/tiny/
% (make_rust_import_reference wrote it; reference.json says from what):
%   plan.json   the plan both sides ran (the crate's plans/tiny/eigenvalue_density.json)
%   matlab/     eigenvalue_density/eigenvalue_density_data.mat as MATLAB's stage wrote it,
%               reading the outlier_spectra reference of the same plan name
%   rust/       the crate's eigenvalue_density.h5 for the plan, a stored copy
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
%   2. every leaf of runs, networks and settings (ev_example as a set).
%      ONE KIND OF NUMBER IS NOT DEFINED and is counted, not compared. A
%      neuron at the floor has a zero column in the frozen-gain matrix,
%      whose eigenvalue 0 sits on Jordan blocks: one routine returns 0 and
%      another 1e-8 (rust_import_ospec_align). The first point of a
%      cumulative curve (u = 0) is the share of eigenvalues at radius
%      EXACTLY zero, and the first bin of a density leaves out "the exact
%      zeros", which eigdens_run_measures takes to be those below 1e-8 of
%      the radius: both count such eigenvalues by which side of a
%      threshold rounding put them. At a state with zero gains (p0 > 0),
%      where cdf_M, cdf_null or cdf_unigain differ at u = 0 or dens_M or
%      dens_null in the first bin, that one number is set to MATLAB's; the
%      rest of every curve is compared;
%   3. what the figures call: eigdens_figure_data for the two networks of
%      S8.
%
% Asserts; prints the comparison's summary and one PASS line. No simulation
% in MATLAB, no pool; a few seconds. Assumes setup_paths has run.
%
% See also: import_rust_run, rust_import_compare, make_rust_import_reference,
%           test_rust_import_outlier_spectra

STAGE = 'eigenvalue_density';
FILE = 'eigenvalue_density_data.mat';
CASE = 'tiny';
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

    % 2. Leaf by leaf; the share at radius exactly zero aside
    n_zero = 0;
    for k = 1:numel(ref.runs)
        zero_gains = ref.runs(k).p0(:) > 0;
        for f = {'cdf_M', 'cdf_null', 'cdf_unigain', 'dens_M', 'dens_null'}
            at = zero_gains & ref.runs(k).(f{1})(:, 1) ~= new.runs(k).(f{1})(:, 1);
            new.runs(k).(f{1})(at, 1) = ref.runs(k).(f{1})(at, 1);
            n_zero = n_zero + nnz(at);
        end
    end
    fprintf('  %d of %d counts of eigenvalues at radius zero differ and are not compared (a zero on a Jordan block)\n', ...
        n_zero, 5 * numel(ref.runs) * numel(ref.runs(1).t));
    assert(n_zero <= 0.05 * 5 * numel(ref.runs) * numel(ref.runs(1).t), 'few states have such a zero');
    [ok, leaves] = rust_import_compare(STAGE, ref, new);
    assert(ok, 'test_rust_import_eigenvalue_density:Differs', '%s: the imported stage differs from MATLAB''s (%d leaves; listed above).', ...
        runs(r).source, nnz(ismember(leaves.status, {'FAIL', 'missing'})));
    n_compared = n_compared + nnz(~strcmp(leaves.status, 'excluded'));

    % 3. What the figures call
    for w = {'reference', 'EEx1p5'}
        D = eigdens_figure_data(struct('run_dir', runs(r).dir, 'data_file', '', 'network', w{1}, 'conditions', {{}}, ...
            'verbose', 'near-none'), 'test_rust_import_eigenvalue_density');
        assert(isstruct(D) && ~isempty(fieldnames(D)), 'eigdens_figure_data reads the imported stage (%s)', w{1});
    end
    sources{end + 1} = runs(r).source; %#ok<SAGROW>
end

fprintf('PASS test_rust_import_eigenvalue_density: plan ''%s'', %d runs, %d leaves compared, from %s (%.1f s)\n', CASE, ...
    numel(ref.runs), n_compared, strjoin(unique(sources, 'stable'), ' and '), toc(t_start));
