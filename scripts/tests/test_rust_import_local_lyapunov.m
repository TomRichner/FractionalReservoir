%% test_rust_import_local_lyapunov.m
% T4 of the Rust crate's docs/Rust_Analyses_Plan.md for the stage
% local_lyapunov: the crate's file for a plan, imported (import_rust_run,
% rust_import_local_lyapunov), against the two files MATLAB's OWN stage
% wrote for the same plan, EVERY LEAF, under the Rust-against-MATLAB profile
% (rust_import_compare, rust_import_tol_settings).
%
% THE FIXTURE, scripts/tests/fixtures/rust_import/local_lyapunov/tiny/
% (make_rust_import_reference wrote it; reference.json says from what):
%   plan.json   the plan both sides ran (the crate's plans/tiny/local_lyapunov.json):
%               40 neurons, K = 12, 8 s in eight steps of 1 s with the
%               bundle's input directions, five states, three conditions
%   matlab/     local_lyapunov/local_lyapunov_data.mat and local_lyapunov_spectra.mat
%   rust/       the crate's local_lyapunov.h5 for the plan, a stored copy
% The worst-case step reads transient_gain's file of the same run: both
% sides read the fixture of transient_gain of the same plan name (MATLAB its
% matlab half, the crate its rust half), so the chain is compared here.
%
% WHERE THE CRATE'S FILE COMES FROM: the stored copy always; and where the
% fracres binary is found (rust_repo_dir) it is ALSO run on plan.json, on
% the stored copy of transient_gain's file, and its file imported and
% compared. The test says which it did.
%
% WHAT IS COMPARED, per source:
%   1. import_rust_run imports the stage;
%   2. every leaf of both files. The full Jacobian's spectra are put in
%      MATLAB's order state by state and the Ritz values column by column;
%      an eigenvalue on the Jordan block at -1/tau_d is held to
%      EIGENVALUE_DEFECTIVE from -1/tau_d instead of to its counterpart
%      (rust_import_transient_align). An orthogonality defect below 1e-12 on
%      both sides is rounding and is set to MATLAB's;
%   3. what Figure 5 reads: settings.input_directions (the labeled layout),
%      the input of every step on the grid, and switch_boundary's check
%      against the spectra file (state_times, disk_by_cond{}.rms_gain).
%
% Asserts; prints the comparison's summary and one PASS line. No simulation
% in MATLAB, no pool; a few seconds. Assumes setup_paths has run.
%
% A SECOND FIXTURE, .../local_lyapunov/taud/: the same plan with tau_d_spread
% 0.1 (the crate's plans/cases/local_lyapunov/taud.json), a dendritic time
% constant per neuron; its worst case is read from transient_gain's fixture
% of the same name. MATLAB's files then hold each condition's realized
% values (results.tau_d_vector) and settings.tau_d_spread, and the disk of
% the spectra file is at the nominal tau_d with the text that says so
% (tau_d_nominal; item 12, decided 2026-12-18; until then NaN with
% tau_d_undefined): so must the import, exactly.
%
% See also: import_rust_run, rust_import_compare, rust_import_transient_align,
%           make_rust_import_reference

STAGE = 'local_lyapunov';
CASES = {'tiny', 'taud'};   % the stage's tiny plan, and the same plan with a dendritic time constant per neuron (tau_d_spread 0.1)
EIGENVALUE_DEFECTIVE = 1e-6;
RESIDUAL = 1e-12;
for c = 1:numel(CASES)
    CASE = CASES{c};
    t_start = tic;
    root = fileparts(which('setup_paths'));
    fixtures = fullfile(root, 'scripts', 'tests', 'fixtures', 'rust_import');
    F = fullfile(fixtures, STAGE, CASE);
    INPUT = fullfile(fixtures, 'transient_gain', CASE, 'rust');     % the crate's transient_gain file of the plan
    assert(isfolder(fullfile(F, 'matlab')) && isfolder(fullfile(F, 'rust')) && isfolder(INPUT), ...
        'The fixture %s is incomplete: make_rust_import_reference makes it (transient_gain first).', F);
    [~, bin] = rust_repo_dir();
    work = tempname;
    mkdir(work);
    cleanup = onCleanup(@() rmdir(work, 's'));
    plan = rust_plan_read(fullfile(F, 'plan.json'));
    ref = load(fullfile(F, 'matlab', STAGE, 'local_lyapunov_data.mat'));
    ref_spectra = load(fullfile(F, 'matlab', STAGE, 'local_lyapunov_spectra.mat'));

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
            rmdir(fullfile(fresh, 'transient_gain'), 's');                 % the input is not this test's to import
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
        new = load(fullfile(runs(r).dir, STAGE, 'local_lyapunov_data.mat'));
        new_spectra = load(fullfile(runs(r).dir, STAGE, 'local_lyapunov_spectra.mat'));
        assert(isempty(setxor(fieldnames(new), fieldnames(ref))) && isempty(setxor(fieldnames(new_spectra), fieldnames(ref_spectra))), ...
            'the same variables as MATLAB''s files');

        % 2. Leaf by leaf, the spectra as sets
        [new_spectra, note] = rust_import_transient_align('local_lyapunov_spectra', ref_spectra, new_spectra);
        fprintf(['  %d states'' spectra and %d of Ritz values put in MATLAB''s order; %d eigenvalues on the Jordan ' ...
            'block at -1/tau_d, at most %.1e of the extent from it\n'], note.states, note.ritz, note.defective, note.defective_max);
        assert(note.defective_max <= EIGENVALUE_DEFECTIVE, 'an eigenvalue on the Jordan block is further from -1/tau_d than EIGENVALUE_DEFECTIVE');
        n_residual = 0;
        for i = 1:numel(ref.results)
            a = ref.results(i).topk.orth_defect_max; b = new.results(i).topk.orth_defect_max;
            if abs(a) < RESIDUAL && abs(b) < RESIDUAL; new.results(i).topk.orth_defect_max = a; n_residual = n_residual + 1; end
        end
        fprintf('  %d orthogonality defects below %.0e on both sides (rounding) not compared\n', n_residual, RESIDUAL);
        both = struct('results', ref.results, 'settings', ref.settings, 'cond_names', {ref.cond_names}, ...
            'condition_titles', {ref.condition_titles});
        mine = struct('results', new.results, 'settings', new.settings, 'cond_names', {new.cond_names}, ...
            'condition_titles', {new.condition_titles});
        [ok, leaves] = rust_import_compare(STAGE, both, mine);
        assert(ok, 'test_rust_import_local_lyapunov:Differs', '%s: local_lyapunov_data.mat differs from MATLAB''s (%d leaves; listed above).', ...
            runs(r).source, nnz(ismember(leaves.status, {'FAIL', 'missing'})));
        n_compared = n_compared + nnz(~strcmp(leaves.status, 'excluded'));
        [ok, leaves] = rust_import_compare(STAGE, ref_spectra, new_spectra);
        assert(ok, 'test_rust_import_local_lyapunov:Differs', '%s: local_lyapunov_spectra.mat differs from MATLAB''s (%d leaves; listed above).', ...
            runs(r).source, nnz(ismember(leaves.status, {'FAIL', 'missing'})));
        n_compared = n_compared + nnz(~strcmp(leaves.status, 'excluded'));

        % 3. What Figure 5 and switch_boundary read
        assert(isequal(new.settings.input_directions, {'random', 'random', 'push_pull', 'random', 'shared', 'random', ...
            'worst_case', 'random'}), 'the labeled layout: the bundle''s input directions');
        assert(isequal(size(new.results(1).u_ex), [40, numel(new.results(1).t_ex)]), 'u_ex is n x nt');
        assert(isequal(new_spectra.state_times, ref_spectra.state_times), 'switch_boundary reads the same state times');
        sources{end + 1} = runs(r).source; %#ok<SAGROW>
    end

    fprintf('PASS test_rust_import_local_lyapunov: plan ''%s'', %d leaves compared, from %s (%.1f s)\n', CASE, n_compared, ...
        strjoin(unique(sources, 'stable'), ' and '), toc(t_start));
end
