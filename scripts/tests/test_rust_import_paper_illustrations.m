%% test_rust_import_paper_illustrations.m
% T4 of the Rust crate's docs/Rust_Analyses_Plan.md for the stage
% paper_illustrations: the crate's two files for a plan, imported
% (import_rust_run, rust_import_paper_illustrations), against the two .mat
% files MATLAB's stage wrote for the same plan, EVERY LEAF, under the
% Rust-against-MATLAB profile (rust_import_compare, rust_import_tol_settings).
%
% THE FIXTURE, scripts/tests/fixtures/rust_import/paper_illustrations/tiny/
% (make_rust_import_reference wrote it; reference.json says from what):
%   plan.json   the crate's plans/tiny/paper_illustrations.json: the network
%               at 40 neurons under the three conditions of the bundle, the
%               isolated neuron under its four, -1 to 1.5 s at 200 Hz
%   matlab/     representative_dynamics_data.mat and single_neuron_data.mat
%               as MATLAB's stage wrote them (a copy of the stage with the
%               plan's size and start: make_rust_import_reference says which
%               lines)
%   rust/       the crate's two HDF5 files for the plan, a stored copy
%
% As test_rust_import_concept_examples: the stored copy is always imported;
% where the fracres binary is found (rust_repo_dir) it is also run on the
% plan and its files imported and compared. The two files are compared as
% one struct, rep and single. A condition the plan expects to contract, and
% every condition of the isolated neuron, take the stable classes.
%
% Checks, per source:
%   1. import_rust_run imports the stage and writes run_manifest.mat and
%      rust_import.json;
%   2. every leaf of MATLAB's files is in the import, within its class's
%      tolerance, exact where the profile names no class; nothing extra;
%   3. the import loads as the figures load it: results(c).name in MATLAB's
%      order, settings.display_window and sigma_u present.
%
% No simulation in MATLAB, no pool; about a second. Assumes setup_paths has run.
%
% A SECOND FIXTURE, .../paper_illustrations/taud/: the same plan with
% tau_d_spread 0.1 (the crate's plans/cases/paper_illustrations/taud.json), a
% dendritic time constant per neuron of the NETWORK. Its file then holds the
% realized values (results.tau_d_vector) and settings.tau_d_spread, and so
% must the import; the single neuron's file has neither.
%
% See also: import_rust_run, rust_import_compare, make_rust_import_reference,
%           test_rust_import_figures

STAGE = 'paper_illustrations';
CASES = {'tiny', 'taud'};   % the stage's tiny plan, and the same plan with a dendritic time constant per neuron (tau_d_spread 0.1)
FILES = {'representative_dynamics/representative_dynamics_data.mat', 'single_neuron/single_neuron_data.mat'};
for c = 1:numel(CASES)
    CASE = CASES{c};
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
    ref = struct('rep', load(fullfile(F, 'matlab', FILES{1})), 'single', load(fullfile(F, 'matlab', FILES{2})));

    % The plan's contracting conditions, and the isolated neuron.
    stable = {'single'};
    if isfield(plan.expect, 'stable')
        at = find(ismember({ref.rep.results.name}, cellstr(plan.expect.stable)));
        stable = [stable, arrayfun(@(k) sprintf('rep.results(%d)', k), at, 'UniformOutput', false)];
        assert(all([ref.rep.results(at).LLE] < 0), 'the plan''s stable conditions contract in MATLAB''s run');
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

        % 2. Leaf by leaf against MATLAB's own files
        new = struct('rep', load(fullfile(runs(r).dir, FILES{1})), 'single', load(fullfile(runs(r).dir, FILES{2})));
        fprintf('%s, plan ''%s'', %s:\n', STAGE, CASE, runs(r).source);
        [ok, leaves] = rust_import_compare(STAGE, ref, new, 'stable', stable);
        assert(ok, 'test_rust_import_paper_illustrations:Differs', '%s: the imported stage differs from MATLAB''s (%d leaves).', ...
            runs(r).source, nnz(ismember(leaves.status, {'FAIL', 'missing'})));
        n_compared = n_compared + nnz(~strcmp(leaves.status, 'excluded'));
        assert(nnz(strcmp(leaves.class, 'STATE_STABLE')) == 9 * (numel(stable) - 1 + numel(ref.single.results)), ...
            'the stable runs take the stable class');

        % 3. As the figures load it
        assert(isequal({new.rep.results.name}, {ref.rep.results.name}) && isequal({new.single.results.name}, ...
            {ref.single.results.name}), 'the conditions in MATLAB''s order');
        assert(isfield(new.rep.settings, 'display_window') && isfield(new.single.settings, 'display_window') && ...
            isfield(new.rep.settings, 'sigma_u'), 'what Figure 2 and S2 read');
    end
    fprintf('PASS test_rust_import_paper_illustrations: %d leaves compared, from %s (%.1f s)\n', n_compared, ...
        strjoin({runs.source}, ' and '), toc(t_start));
end
