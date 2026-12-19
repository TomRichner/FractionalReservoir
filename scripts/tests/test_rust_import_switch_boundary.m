%% test_rust_import_switch_boundary.m
% T4 of the Rust crate's docs/Rust_Analyses_Plan.md for the stage
% switch_boundary: the crate's file for a plan, imported (import_rust_run,
% rust_import_switch_boundary), against the switch_boundary_data.mat that
% MATLAB's OWN stage wrote for the same plan, EVERY LEAF, under the
% Rust-against-MATLAB profile (rust_import_compare, rust_import_tol_settings).
%
% THE FIXTURE, scripts/tests/fixtures/rust_import/switch_boundary/tiny/
% (make_rust_import_reference wrote it; reference.json says from what):
%   plan.json   the plan both sides ran (the crate's plans/tiny/switch_boundary.json):
%               the run of plans/tiny/local_lyapunov.json made again, the
%               grid -12:0.25:6 by 0:0.25:8
%   matlab/     switch_boundary/switch_boundary_data.mat
%   rust/       the crate's switch_boundary.h5 for the plan, a stored copy
% The stage reads transient_gain's file (the worst-case step) and checks
% its run against local_lyapunov's spectra file: both sides read the
% fixtures of those stages of the same plan name, so the whole chain is
% compared here, and each side's check is made (match.checked).
%
% WHERE THE CRATE'S FILE COMES FROM: the stored copy always; and where the
% fracres binary is found (rust_repo_dir) it is ALSO run on plan.json, on
% the stored copies of the two files it reads, and its file imported and
% compared. The test says which it did.
%
% WHAT IS COMPARED, per source:
%   1. import_rust_run imports the stage;
%   2. every leaf (R_states and R_median in single precision);
%   3. what Figure 5 reads: switch_boundary_load and switch_boundary_height
%      on the imported folder, and the check against the IMPORTED
%      local_lyapunov_spectra.mat as MATLAB's stage makes it
%      (check_same_run's rule: the frozen gains at the states agree to
%      match_rtol), so the file MATLAB's own stage and figure code would
%      see in an imported run is the run the boundary belongs to.
%
% Asserts; prints the comparison's summary and one PASS line. No simulation
% in MATLAB, no pool; a few seconds. Assumes setup_paths has run.
%
% See also: import_rust_run, rust_import_compare, make_rust_import_reference

STAGE = 'switch_boundary';
FILE = 'switch_boundary_data.mat';
% The tiny plan, and the same plan with a dendritic time constant per neuron
% (the crate's plans/cases/switch_boundary/taud.json, tau_d_spread 0.1): fixtures tiny and taud.
CASES = {'tiny', 'taud'};
for c_case = 1:numel(CASES)
CASE = CASES{c_case};
t_start = tic;
root = fileparts(which('setup_paths'));
fixtures = fullfile(root, 'scripts', 'tests', 'fixtures', 'rust_import');
F = fullfile(fixtures, STAGE, CASE);
NEEDED = {'transient_gain', 'local_lyapunov'};
for k = 1:numel(NEEDED)
    assert(isfolder(fullfile(fixtures, NEEDED{k}, CASE, 'rust')), 'The fixture of %s is missing.', NEEDED{k});
end
assert(isfolder(fullfile(F, 'matlab')) && isfolder(fullfile(F, 'rust')), ...
    'The fixture %s is incomplete: make_rust_import_reference makes it.', F);
[~, bin] = rust_repo_dir();
work = tempname;
mkdir(work);
cleanup = onCleanup(@() rmdir(work, 's'));
plan = rust_plan_read(fullfile(F, 'plan.json'));
ref = load(fullfile(F, 'matlab', STAGE, FILE));

runs = struct('source', 'the stored copy', 'dir', fullfile(work, 'stored'));
copyfile(fullfile(F, 'rust'), runs(1).dir);
copyfile(fullfile(fixtures, 'local_lyapunov', CASE, 'rust'), runs(1).dir);    % the spectra the check reads
if ~isempty(bin)
    fresh = fullfile(work, 'fracres');
    for k = 1:numel(NEEDED); copyfile(fullfile(fixtures, NEEDED{k}, CASE, 'rust'), fresh); end
    mode_args = '';
    if ~isempty(plan.mode); mode_args = sprintf(' --mode %s', plan.mode); end
    cmd = sprintf('"%s" stage %s --plan "%s"%s --out "%s"', bin, STAGE, fullfile(F, 'plan.json'), mode_args, fresh);
    [status, text] = system(cmd);
    if status ~= 0 && (contains(text, 'takes no plan yet') || (contains(text, '--plan') && contains(text, 'unexpected argument')))
        fprintf('  note: %s does not take a plan for %s (built before it did): only the stored copy is tested\n', bin, STAGE);
        bin = '';
    else
        assert(status == 0, 'fracres failed (%d):\n  %s\n%s', status, cmd, text);
        rmdir(fullfile(fresh, 'transient_gain'), 's');                 % not this test's to import
        runs(2) = struct('source', ['fracres run now (' bin ')'], 'dir', fresh);
    end
end

n_compared = 0;
sources = {};
for r = 1:numel(runs)
    fprintf('%s, plan ''%s'', %s:\n', STAGE, CASE, runs(r).source);
    % 1. The import (local_lyapunov's file too: the check below reads its import)
    report = import_rust_run(runs(r).dir, 'verbose', 'near-none');
    assert(isempty(setxor(report.stages.name, {'local_lyapunov', STAGE})) && all(strcmp(report.stages.status, 'imported')), ...
        'the stages are imported');
    new = load(fullfile(runs(r).dir, STAGE, FILE));
    assert(isempty(setxor(fieldnames(new), fieldnames(ref))), 'the same variables as MATLAB''s file');

    % 2. Leaf by leaf
    [ok, leaves] = rust_import_compare(STAGE, ref, new);
    assert(ok, 'test_rust_import_switch_boundary:Differs', '%s: the imported stage differs from MATLAB''s (%d leaves; listed above).', ...
        runs(r).source, nnz(ismember(leaves.status, {'FAIL', 'missing'})));
    n_compared = n_compared + nnz(~strcmp(leaves.status, 'excluded'));
    m = [new.results.match];
    assert(all([m.checked]), 'the crate checked its run against local_lyapunov''s spectra');

    % 3. What Figure 5 reads, and the check against the imported spectra file (check_same_run's rule)
    Bd = switch_boundary_load(runs(r).dir, new.cond_names);
    for i = 1:numel(Bd.results)
        h = switch_boundary_height(Bd.results(i), Bd.settings);
        assert(all(isfinite(h(:))), 'switch_boundary_height of %s', Bd.results(i).name);
    end
    L = load(fullfile(runs(r).dir, 'local_lyapunov', 'local_lyapunov_spectra.mat'), 'cond_names', 'disk_by_cond', 'state_times');
    assert(max(abs(L.state_times(:)' - new.settings.state_times)) <= 0.5 / new.settings.fs + 1e-9, 'the same states');
    for i = 1:numel(new.results)
        k = strcmp(L.cond_names, new.results(i).name);
        ref_gain = L.disk_by_cond{k}.rms_gain(:)';
        rel = max(abs(new.results(i).rms_gain - ref_gain) ./ max(abs(ref_gain), realmin));
        assert(rel <= new.settings.match_rtol, 'the imported spectra file is the run of %s (%.3g)', new.results(i).name, rel);
    end
    sources{end + 1} = runs(r).source; %#ok<SAGROW>
end

fprintf('PASS test_rust_import_switch_boundary: plan ''%s'', %d leaves compared, from %s (%.1f s)\n', CASE, n_compared, ...
    strjoin(unique(sources, 'stable'), ' and '), toc(t_start));
end
