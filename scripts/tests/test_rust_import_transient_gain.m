%% test_rust_import_transient_gain.m
% T4 of the Rust crate's docs/Rust_Analyses_Plan.md for the stage
% transient_gain: the crate's file for a plan, imported (import_rust_run,
% rust_import_transient_gain), against the two files MATLAB's OWN stage
% wrote for the same plan, EVERY LEAF, under the Rust-against-MATLAB profile
% (rust_import_compare, rust_import_tol_settings).
%
% THE FIXTURE, scripts/tests/fixtures/rust_import/transient_gain/tiny/
% (make_rust_import_reference wrote it; reference.json says from what):
%   plan.json   the plan both sides ran (the crate's plans/tiny/transient_gain.json):
%               40 neurons, 12 s, a horizon of 0.5 s, two seed pairs, the
%               bundle's three conditions
%   matlab/     transient_gain/transient_gain_data.mat and transient_gain_trials.mat
%   rust/       the crate's transient_gain.h5 for the plan, a stored copy
%
% WHERE THE CRATE'S FILE COMES FROM: the stored copy always; and where the
% fracres binary is found (rust_repo_dir) it is ALSO run on plan.json and
% its file imported and compared. The test says which it did.
%
% WHAT IS COMPARED, per source:
%   1. import_rust_run imports the stage;
%   2. every leaf of both files. A condition's numbers are held to the
%      class of a run that contracts where MATLAB found every trial of it
%      to contract, else to that of one that does not (MATLAB: sfa3_stdc2 on
%      the seeds [2 3], lambda_1 +0.04 per second). ONE NUMBER IS NOT THE
%      SAME QUANTITY on the two sides: alpha_full, which the crate takes as
%      the rightmost eigenvalue's real part and MATLAB from
%      eigs(..., 6, 'largestreal'), whose iteration may not converge (NaN),
%      return an eigenvalue left of the rightmost, or fall right of every
%      eigenvalue where the rightmost is the leak's -1/tau_d on its Jordan
%      blocks (ISSUES FR-031 of the crate). It is compared where the two
%      agree to ABSCISSA_ITERATIVE; elsewhere it must be one of those three
%      and is counted (the crate's own test of the stage explains each from
%      the spectrum at the sample);
%   3. what reads the files: local_lyapunov_run_setup's choice of the
%      worst-case direction (the regular sample of seeds [1 2] with the
%      largest active G_max) picks the same sample of the import as of
%      MATLAB's file; Figure 5 F's medians (draw_margin_and_gain) are finite.
%
% Asserts; prints the comparison's summary and one PASS line. No simulation
% in MATLAB, no pool; a few seconds. Assumes setup_paths has run.
%
% A SECOND FIXTURE, .../transient_gain/taud/: the same plan with tau_d_spread
% 0.1 (the crate's plans/cases/transient_gain/taud.json), a dendritic time
% constant per neuron. MATLAB's files then hold each trial's realized values
% (tau_d_vector), settings.tau_d_spread and P.tau_d_spread, and so must the
% import. Every network of that case contracts.
%
% See also: import_rust_run, rust_import_compare, make_rust_import_reference

STAGE = 'transient_gain';
CASES = {'tiny', 'taud'};   % the stage's tiny plan, and the same plan with a dendritic time constant per neuron (tau_d_spread 0.1)
ABSCISSA_ITERATIVE = 1e-6;
EXPECT_CONTRACTING = struct('tiny', [2 5], 'taud', [3 6]);   % conditions whose every trial contracts, and trials that do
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
    ref = load(fullfile(F, 'matlab', STAGE, 'transient_gain_data.mat'));
    ref_trials = load(fullfile(F, 'matlab', STAGE, 'transient_gain_trials.mat'));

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

    % Which conditions, and which trials, MATLAB found to contract.
    stable = {};
    for i = 1:numel(ref.results)
        if all([ref.results(i).trials.LLE] < 0); stable{end + 1} = sprintf('results(%d)', i); end %#ok<SAGROW>
    end
    stable_trials = {};
    for k = 1:numel(ref_trials.R)
        if ref_trials.R{k}.LLE < 0; stable_trials{end + 1} = sprintf('R{%d}', k); end %#ok<SAGROW>
    end
    % tiny: one network does not contract (two conditions and five trials do); taud: every one contracts.
    expected = EXPECT_CONTRACTING.(CASE);
    assert(numel(stable) == expected(1) && numel(stable_trials) == expected(2), ...
        'MATLAB''s reference of the plan ''%s'' has %d conditions and %d trials that contract', CASE, numel(stable), numel(stable_trials));

    n_compared = 0;
    sources = {};
    for r = 1:numel(runs)
        fprintf('%s, plan ''%s'', %s:\n', STAGE, CASE, runs(r).source);
        % 1. The import
        report = import_rust_run(runs(r).dir, 'verbose', 'near-none');
        assert(isequal(report.stages.name, {STAGE}) && strcmp(report.stages.status{1}, 'imported'), 'the stage is imported');
        new = load(fullfile(runs(r).dir, STAGE, 'transient_gain_data.mat'));
        new_trials = load(fullfile(runs(r).dir, STAGE, 'transient_gain_trials.mat'));
        assert(isempty(setxor(fieldnames(new), fieldnames(ref))) && isempty(setxor(fieldnames(new_trials), fieldnames(ref_trials))), ...
            'the same variables as MATLAB''s files');

        % 2. Leaf by leaf; alpha_full where it is the same quantity
        count = struct('agree', 0, 'nan', 0, 'left', 0, 'leak', 0);
        [new, count] = alpha_full(ref, new, count, ABSCISSA_ITERATIVE);
        for k = 1:numel(ref_trials.R)
            one = struct('results', struct('samples', ref_trials.R{k}.samples));
            two = struct('results', struct('samples', new_trials.R{k}.samples));
            [two, ~] = alpha_full(one, two, struct('agree', 0, 'nan', 0, 'left', 0, 'leak', 0), ABSCISSA_ITERATIVE);
            new_trials.R{k}.samples = two.results.samples;
        end
        fprintf(['  alpha_full: the same at %d samples; MATLAB''s iteration returned NaN at %d, an eigenvalue left of the ' ...
            'rightmost at %d, a value right of the leak''s Jordan block at %d\n'], count.agree, count.nan, count.left, count.leak);
        [ok, leaves] = rust_import_compare(STAGE, ref, new, 'stable', stable);
        assert(ok, 'test_rust_import_transient_gain:Differs', '%s: transient_gain_data.mat differs from MATLAB''s (%d leaves; listed above).', ...
            runs(r).source, nnz(ismember(leaves.status, {'FAIL', 'missing'})));
        n_compared = n_compared + nnz(~strcmp(leaves.status, 'excluded'));
        [ok, leaves] = rust_import_compare('transient_gain_trials', ref_trials, new_trials, 'stable', stable_trials);
        assert(ok, 'test_rust_import_transient_gain:Differs', '%s: transient_gain_trials.mat differs from MATLAB''s (%d leaves; listed above).', ...
            runs(r).source, nnz(ismember(leaves.status, {'FAIL', 'missing'})));
        n_compared = n_compared + nnz(~strcmp(leaves.status, 'excluded'));

        % 3. What reads the files: the worst case's sample (local_lyapunov_run_setup) and Figure 5 F's medians
        ia = find(strcmp(new.settings.variants, 'active'));
        for i = 1:numel(ref.results)
            pick = @(R) find_best(R.results(i).samples, ia);
            assert(pick(ref) == pick(new), 'the worst case of %s is the same sample', ref.results(i).name);
            smp = new.results(i).samples(strcmp({new.results(i).samples.kind}, 'regular'));
            for f = {'G_ei_diff', 'G_ei_sum', 'G_worst'}
                Y = cell2mat(arrayfun(@(s) s.(f{1})(ia, :), smp(:), 'UniformOutput', false));
                assert(all(isfinite(median(Y, 1))) && all(median(Y, 1) > 0), 'Figure 5 F''s median of %s', f{1});
            end
        end
        sources{end + 1} = runs(r).source; %#ok<SAGROW>
    end

    fprintf('PASS test_rust_import_transient_gain: plan ''%s'', %d leaves compared, from %s (%.1f s)\n', CASE, n_compared, ...
        strjoin(unique(sources, 'stable'), ' and '), toc(t_start));
end

%% ------------------------------------------------------------------------
function [new, count] = alpha_full(ref, new, count, tol)
% Where MATLAB's iteration did not return the rightmost eigenvalue: set to MATLAB's and counted, if it is one of the
% three things it is known to return; any other difference is left for the comparison to report.
leak = -1 / 0.1;                                    % the preset's tau_d
for i = 1:numel(ref.results)
    for j = 1:numel(ref.results(i).samples)
        a = ref.results(i).samples(j).alpha_full; b = new.results(i).samples(j).alpha_full;
        if abs(a - b) <= tol * max(abs(a), 1)
            count.agree = count.agree + 1;
            continue
        end
        if isnan(a); count.nan = count.nan + 1;
        elseif a < b; count.left = count.left + 1;
        elseif b == leak; count.leak = count.leak + 1;
        else; continue
        end
        new.results(i).samples(j).alpha_full = a;
    end
end
end

function best = find_best(samples, ia)
% local_lyapunov_run_setup's worst_case_direction: the regular samples of seeds [1 2], the largest active G_max.
keep = find(strcmp({samples.kind}, 'regular') & arrayfun(@(s) isequal(s.seeds, [1 2]), samples'));
[~, k] = max(arrayfun(@(s) s.G_max(ia), samples(keep)));
best = keep(k);
end
