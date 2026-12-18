%% test_rust_import_numerics.m
% T4 of the Rust crate's docs/Rust_Analyses_Plan.md for the stage numerics:
% the crate's file for a plan, imported (import_rust_run,
% rust_import_numerics), against the .mat MATLAB's stage wrote for the same
% plan, EVERY LEAF, under the Rust-against-MATLAB profile
% (rust_import_compare, rust_import_tol_settings).
%
% THE FIXTURE, scripts/tests/fixtures/rust_import/numerics/tiny/
% (make_rust_import_reference wrote it; reference.json says from what):
%   plan.json   the crate's plans/tiny/numerics.json: a full network of 40
%               neurons, a reduced one of 20, the three conditions, two
%               trials of each sub-experiment, four Jacobian states
%   matlab/     numerics_verification_data.mat as MATLAB's stage wrote it (a
%               copy of the stage with the plan's sizes, which keeps the
%               state of each Jacobian check: make_rust_import_reference
%               says which lines; that field is excluded)
%   rust/       the crate's numerics.h5 for the plan, a stored copy
%
% As test_rust_import_concept_examples: the stored copy is always imported;
% where the fracres binary is found (rust_repo_dir) it is also run.
%
% WHAT IS STABLE is what MATLAB found, per trial, as the crate's own test
% (tests/regression/numerics.rs) decides it: the reshoot and L trials of a
% network by lambda_1 of its adaptive run of L (summary.lle_ode45 < 0); the
% C trials by Benettin's lambda_1 of the reduced network (qr_benettin < 0);
% a condition's summary and verdict when every trial of it contracts. The
% Jacobian's errors, rounding noise of a central difference at states that
% are MATLAB's only to the adaptive integrator's accuracy, are excluded from
% the comparison by value and compared here as a FACTOR: neither side's
% more than FD_NOISE_FACTOR = 10 times the other's (the crate's constant).
%
% No simulation in MATLAB, no pool; a few seconds. Assumes setup_paths has run.
%
% See also: import_rust_run, rust_import_compare, make_rust_import_reference,
%           test_rust_import_figures

STAGE = 'numerics';
CASE = 'tiny';
FILE = 'numerics_verification/numerics_verification_data.mat';
FD_NOISE_FACTOR = 10;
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
ref = load(fullfile(F, 'matlab', FILE));

% The stable prefixes, by what MATLAB found.
stable = {};
for i = 1:numel(ref.results)
    S = ref.results(i).summary;
    full = S.lle_ode45 < 0;
    reduced = S.qr_benettin < 0;
    for k = 1:numel(ref.results(i).reshoot)
        if full(k); stable{end + 1} = sprintf('results(%d).reshoot(%d)', i, k); end %#ok<SAGROW>
    end
    for k = 1:numel(full)
        if full(k); stable{end + 1} = sprintf('results(%d).lle(%d)', i, k); end %#ok<SAGROW>
        if reduced(k); stable{end + 1} = sprintf('results(%d).qr(%d)', i, k); end %#ok<SAGROW>
    end
    if all(full) && all(reduced)
        stable = [stable, {sprintf('results(%d).summary', i), sprintf('verdict.per_condition(%d)', i)}]; %#ok<AGROW>
    end
end

runs = struct('source', 'the stored copy', 'dir', fullfile(work, 'stored'));
copyfile(fullfile(F, 'rust'), runs(1).dir);
if ~isempty(bin)
    fresh = fullfile(work, 'fracres');
    mode_args = '';
    if ~isempty(plan.mode); mode_args = sprintf(' --mode %s', plan.mode); end
    cmd = sprintf('"%s" stage %s --plan "%s"%s --out "%s"', bin, STAGE, fullfile(F, 'plan.json'), mode_args, fresh);
    [status, text] = system(cmd);
    assert(status == 0, 'fracres failed (%d):\n  %s\n%s', status, cmd, text);
    runs(2) = struct('source', ['fracres run now (' bin ')'], 'dir', fresh);
end

n_compared = 0;
for r = 1:numel(runs)
    % 1. The import
    report = import_rust_run(runs(r).dir, 'verbose', 'near-none');
    assert(isequal(report.stages.name, {STAGE}) && strcmp(report.stages.status{1}, 'imported'), 'the stage is imported');
    assert(isfile(report.manifest) && isfile(report.record), 'run_manifest.mat and rust_import.json');

    % 2. Leaf by leaf against MATLAB's own file
    new = load(fullfile(runs(r).dir, FILE));
    fprintf('%s, plan ''%s'', %s:\n', STAGE, CASE, runs(r).source);
    [ok, leaves] = rust_import_compare(STAGE, ref, new, 'stable', stable);
    assert(ok, 'test_rust_import_numerics:Differs', '%s: the imported stage differs from MATLAB''s (%d leaves).', ...
        runs(r).source, nnz(ismember(leaves.status, {'FAIL', 'missing'})));
    assert(isempty(setxor(fieldnames(new), fieldnames(ref))), 'the same variables as MATLAB''s file');
    n_compared = n_compared + nnz(~strcmp(leaves.status, 'excluded'));

    % 3. The Jacobian's errors as a factor
    worst = 1;
    for i = 1:numel(ref.results)
        a = ref.results(i).jacobian; b = new.results(i).jacobian;
        pairs = [[a.max_abs_err; b.max_abs_err], [a.rel_fro_err; b.rel_fro_err], [a.eig_err; b.eig_err], ...
            [ref.results(i).summary.jac_rel_fro_max; new.results(i).summary.jac_rel_fro_max], ...
            [ref.results(i).summary.jac_eig_err_max; new.results(i).summary.jac_eig_err_max], ...
            [ref.verdict.per_condition(i).J.value; new.verdict.per_condition(i).J.value]];
        worst = max([worst, exp(abs(log(pairs(2, :) ./ pairs(1, :))))]);
    end
    fprintf('  the Jacobian''s errors within a factor of %.2f of MATLAB''s (allowed %g)\n', worst, FD_NOISE_FACTOR);
    assert(worst <= FD_NOISE_FACTOR, 'the Jacobian''s errors differ from MATLAB''s by a factor of %.3g', worst);

    % 4. As the figure loads it
    assert(isequal({new.results.name}, {ref.results.name}) && isfield(new.settings, 'preset_name') && ...
        isfield(new.settings, 'n') && isfield(new.results, 'title'), 'what S3 reads');
end
fprintf('PASS test_rust_import_numerics: %d leaves compared, from %s (%.1f s)\n', n_compared, ...
    strjoin({runs.source}, ' and '), toc(t_start));
