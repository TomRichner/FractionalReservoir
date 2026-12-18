%% test_rust_import_burst_mode.m
% T4 of the Rust crate's docs/Rust_Analyses_Plan.md for the stage
% burst_mode (the stimulation bundle): the crate's file for a plan,
% imported (import_rust_run, rust_import_burst_mode), against the files
% MATLAB's OWN run_burst_mode_stage wrote for the same plan, EVERY LEAF,
% under the Rust-against-MATLAB profile (rust_import_compare,
% rust_import_tol_settings).
%
% THE FIXTURE, scripts/tests/fixtures/rust_import/burst_mode/tiny/
% (make_rust_import_reference wrote it; reference.json says from what):
%   plan.json   the plan both sides ran (the crate's plans/tiny/burst_mode.json)
%   matlab/     burst_mode/burst_mode_index.mat and one file per network
%   rust/       the crate's burst_mode/burst_mode.h5 for the plan
%
% WHERE THE CRATE'S FILE COMES FROM: the stored copy, always; and where the
% fracres binary is found (rust_repo_dir) also a run of it now on plan.json.
%
% Checks, per source:
%   1. import_rust_run imports the stage;
%   2. the same files as MATLAB's; every leaf of them (the tables as
%      structs of columns, after their variables are checked) in the import,
%      with its size and class, within its class's tolerance, exact where
%      the profile names none; nothing more in the import; the excluded
%      leaves are the profile's;
%   3. bm_load_runs reads the imported folder (what the figures call).
%
% Asserts; prints the comparison and one PASS line. No simulation in
% MATLAB, no pool; a few seconds. Assumes setup_paths has run.
%
% See also: import_rust_run, rust_import_burst_mode, rust_import_compare,
%           make_rust_import_reference, test_rust_import_ied_stim_blocks

STAGE = 'burst_mode';
t_start = tic;
root = fileparts(which('setup_paths'));
F = fullfile(root, 'scripts', 'tests', 'fixtures', 'rust_import', STAGE, 'tiny');
assert(isfolder(fullfile(F, 'matlab')) && isfolder(fullfile(F, 'rust')), ...
    'The fixture %s is incomplete: make_rust_import_reference makes it.', F);
plan = rust_plan_read(fullfile(F, 'plan.json'));
ref = bm_tree(fullfile(F, 'matlab', 'burst_mode'));
[~, bin] = rust_repo_dir();
work = tempname;
mkdir(work);
cleanup = onCleanup(@() rmdir(work, 's'));

runs = struct('source', 'the stored copy', 'dir', fullfile(work, 'stored'));
copyfile(fullfile(F, 'rust'), runs(1).dir);
if ~isempty(bin)
    fresh = fullfile(work, 'fracres');
    cmd = sprintf('"%s" stage %s --plan "%s" --mode %s --out "%s"', bin, STAGE, fullfile(F, 'plan.json'), plan.mode, fresh);
    [status, text] = system(cmd);
    assert(status == 0, 'fracres failed (%d):\n  %s\n%s', status, cmd, text);
    runs(2) = struct('source', ['fracres run now (' bin ')'], 'dir', fresh);
end

n_compared = 0;
for r = 1:numel(runs)
    % 1. The import
    report = import_rust_run(runs(r).dir, 'verbose', 'near-none');
    assert(isequal(report.stages.name, {STAGE}) && strcmp(report.stages.status{1}, 'imported'), 'the stage is imported');

    % 2. Leaf by leaf against MATLAB's files
    new = bm_tree(fullfile(runs(r).dir, 'burst_mode'));
    assert(isempty(setxor(fieldnames(new), fieldnames(ref))), 'the same files as MATLAB''s');
    new = align_ev(ref, new);
    fprintf('%s, plan ''%s'', %s:\n', STAGE, plan.name, runs(r).source);
    [ok, leaves] = rust_import_compare(STAGE, ref, new);
    assert(ok, 'test_rust_import_burst_mode:Differs', '%s: the imported stage differs from MATLAB''s (%d leaves; above).', ...
        runs(r).source, nnz(ismember(leaves.status, {'FAIL', 'missing'})));
    n_compared = n_compared + nnz(~strcmp(leaves.status, 'excluded'));

    % 3. What the figures call
    B = bm_load_runs(runs(r).dir, '', 'all');
    assert(height(B.runs) == numel(B.R) && isequal(B.R{1}.seed, B.runs{1, {'seed1', 'seed2'}}), ...
        'bm_load_runs: the index and the networks in order');
end
fprintf('PASS test_rust_import_burst_mode: %d leaves compared, from %s (%.1f s)\n', n_compared, ...
    strjoin({runs.source}, ' and '), toc(t_start));

function new = align_ev(ref, new)
% Every eigenvalue of M at a sample (R.<arm>.ev, one row per sample) is a
% spectrum, which two correct routines order differently: each row of the
% import is put in the order of MATLAB's row, nearest eigenvalue first
% (tests/regression/burst_mode.rs compares them as sets the same way).
nets = fieldnames(ref);
nets = nets(startsWith(nets, 'burst_mode_s'));
for k = 1:numel(nets)
    for arm = {'intact', 'frozen', 'nostim'}
        a = ref.(nets{k}).(arm{1}).ev;
        b = new.(nets{k}).(arm{1}).ev;
        if isempty(a) || ~isequal(size(a), size(b)); continue; end
        for q = 1:size(a, 1)
            left = b(q, :);
            row = left;
            for j = 1:numel(row)
                [~, i] = min(abs(double(left) - double(a(q, j))));
                row(j) = left(i);
                left(i) = [];
            end
            b(q, :) = row;
        end
        new.(nets{k}).(arm{1}).ev = b;
    end
end
end

function T = bm_tree(folder)
% A burst_mode folder as one struct: index (the index file, runs as a
% struct of columns) and one field per network file (R, its summary row
% as a struct of columns).
T = struct();
I = load(fullfile(folder, 'burst_mode_index.mat'));
names = I.runs.Properties.VariableNames;
assert(isequal(names(end - 4:end), {'seconds', 'file', 'keep_ev', 'ok', 'message'}), 'the index''s last columns');
I.runs = table2struct(I.runs, 'ToScalar', true);
T.index = I;
d = dir(fullfile(folder, 'burst_mode_s*.mat'));
for k = 1:numel(d)
    L = load(fullfile(folder, d(k).name), 'R');
    R = L.R;
    assert(isequal(R.summary.Properties.VariableNames, names(1:end - 4)), 'a network''s summary has the index''s columns');
    R.summary = table2struct(R.summary, 'ToScalar', true);
    [~, base] = fileparts(d(k).name);
    T.(matlab.lang.makeValidName(base)) = R;
end
end
