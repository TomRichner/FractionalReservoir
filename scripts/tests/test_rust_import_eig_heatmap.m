%% test_rust_import_eig_heatmap.m
% T4 of the Rust crate's docs/Rust_Analyses_Plan.md for the stage
% eig_heatmap: the crate's file for a plan, imported (import_rust_run,
% rust_import_eig_heatmap), against the eig_heatmap_data.mat that MATLAB's
% OWN stage wrote for the same plan, EVERY LEAF, under the Rust-against-
% MATLAB profile (rust_import_compare, rust_import_tol_settings).
%
% THE FIXTURE, scripts/tests/fixtures/rust_import/eig_heatmap/tiny/
% (make_rust_import_reference wrote it; reference.json says from what):
%   plan.json   the plan both sides ran (the crate's plans/tiny/eig_heatmap.json):
%               the reference network at 40 neurons, fastmedium's 60 s, the
%               bundle's three conditions, five states
%   matlab/     eig_heatmap/eig_heatmap_data.mat as MATLAB's stage wrote it
%   rust/       the crate's eig_heatmap.h5 for the plan, a stored copy
%
% WHERE THE CRATE'S FILE COMES FROM: the stored copy always; and where the
% fracres binary is found (rust_repo_dir) it is ALSO run on plan.json and
% its file imported and compared. The test says which it did.
%
% WHAT IS COMPARED, per source:
%   1. import_rust_run imports the stage;
%   2. every leaf. The spectra are put in MATLAB's order state by state,
%      and an eigenvalue of the full Jacobian on the Jordan block at
%      -1/tau_d is counted and held to EIGENVALUE_DEFECTIVE (1e-6 of the
%      extent) from -1/tau_d on either side instead of to its counterpart
%      (rust_import_transient_align, the rule of the crate's own test). A
%      residual below 1e-12 on both sides (lya.orth_defect_max) is rounding
%      and is set to MATLAB's;
%   3. what Figure 5 reads: the panel E numbers of draw_margin_and_gain's
%      table are read from the imported file the way it reads them.
%
% Asserts; prints the comparison's summary and one PASS line. No simulation
% in MATLAB, no pool; a few seconds. Assumes setup_paths has run.
%
% A SECOND FIXTURE, .../eig_heatmap/taud/: the same plan with tau_d_spread 0.1
% (the crate's plans/cases/eig_heatmap/taud.json), a dendritic time constant
% per neuron. MATLAB's file then holds the realized values (tau_d_by_cond,
% examples.tau_d_by_cond) and settings.tau_d_spread, and so must the import.
%
% See also: import_rust_run, rust_import_compare, rust_import_transient_align,
%           make_rust_import_reference

STAGE = 'eig_heatmap';
FILE = 'eig_heatmap_data.mat';
CASES = {'tiny', 'taud'};   % the stage's tiny plan, and the same plan with a dendritic time constant per neuron (tau_d_spread 0.1)
EIGENVALUE_DEFECTIVE = 1e-6;
RESIDUAL = 1e-12;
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
    ref = load(fullfile(F, 'matlab', STAGE, FILE));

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
        new = load(fullfile(runs(r).dir, STAGE, FILE));
        assert(isempty(setxor(fieldnames(new), fieldnames(ref))), 'the same variables as MATLAB''s file');

        % 2. Leaf by leaf, the spectra as sets
        [new, note] = rust_import_transient_align(STAGE, ref, new);
        fprintf('  %d states'' spectra put in MATLAB''s order; %d eigenvalues on the Jordan block at -1/tau_d, at most %.1e of the extent from it\n', ...
            note.states, note.defective, note.defective_max);
        assert(note.defective_max <= EIGENVALUE_DEFECTIVE, 'an eigenvalue on the Jordan block is further from -1/tau_d than EIGENVALUE_DEFECTIVE');
        n_residual = 0;
        for e = 1:numel(ref.examples)
            for i = 1:numel(ref.cond_names)
                a = ref.examples(e).lya_by_cond{i}.orth_defect_max; b = new.examples(e).lya_by_cond{i}.orth_defect_max;
                if abs(a) < RESIDUAL && abs(b) < RESIDUAL
                    new.examples(e).lya_by_cond{i}.orth_defect_max = a;
                    if strcmp(ref.examples(e).label, 'reference'); new.lya_by_cond{i}.orth_defect_max = a; end
                    n_residual = n_residual + 1;
                end
            end
        end
        fprintf('  %d orthogonality defects below %.0e on both sides (rounding) not compared\n', n_residual, RESIDUAL);
        [ok, leaves] = rust_import_compare(STAGE, ref, new);
        assert(ok, 'test_rust_import_eig_heatmap:Differs', '%s: the imported stage differs from MATLAB''s (%d leaves; listed above).', ...
            runs(r).source, nnz(ismember(leaves.status, {'FAIL', 'missing'})));
        n_compared = n_compared + nnz(~strcmp(leaves.status, 'excluded'));

        % 3. What Figure 5 E reads (draw_margin_and_gain: cond_names, num_abscissa_by_cond, spec_abscissa_by_cond)
        E = load(fullfile(runs(r).dir, STAGE, FILE), 'cond_names', 'num_abscissa_by_cond', 'spec_abscissa_by_cond');
        for i = 1:numel(E.cond_names)
            m = E.num_abscissa_by_cond{i} - E.spec_abscissa_by_cond{i};
            assert(all(isfinite(prctile(m, [5 25 50 75 95]))), 'the margin of %s', E.cond_names{i});
        end
        sources{end + 1} = runs(r).source; %#ok<SAGROW>
    end

    fprintf('PASS test_rust_import_eig_heatmap: plan ''%s'', %d leaves compared, from %s (%.1f s)\n', CASE, n_compared, ...
        strjoin(unique(sources, 'stable'), ' and '), toc(t_start));
end
