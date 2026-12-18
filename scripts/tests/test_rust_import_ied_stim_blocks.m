%% test_rust_import_ied_stim_blocks.m
% T4 of the Rust crate's docs/Rust_Analyses_Plan.md for the stage
% ied_stim_blocks (the stimulation bundle): the crate's file for a plan,
% imported (import_rust_run, rust_import_ied_stim_blocks), against the
% files MATLAB's OWN ied_stim_blocks wrote for the same plan, EVERY LEAF,
% under the Rust-against-MATLAB profile (rust_import_compare,
% rust_import_tol_settings).
%
% THE FIXTURE, scripts/tests/fixtures/rust_import/ied_stim_blocks/tiny/
% (make_rust_import_reference wrote it; reference.json says from what):
%   plan.json   the plan both sides ran (the crate's plans/tiny/ied_stim_blocks.json)
%   matlab/     summary.mat, summary.csv, run_settings.mat and the block
%               files of the example network (the first seed), as written
%   rust/       the crate's ied_stim_blocks.h5 for the plan, a stored copy
%
% WHERE THE CRATE'S FILE COMES FROM: the stored copy, always; and where the
% fracres binary is found (rust_repo_dir) also a run of it now on plan.json
% (test_rust_import_concept_examples says why).
%
% Checks, per source:
%   1. import_rust_run imports the stage;
%   2. one block file per row of the table, named as MATLAB names them;
%   3. every leaf of MATLAB's files (the tables as structs of columns, the
%      csv as read back) in the import, with its size and class, within its
%      class's tolerance, exact where the profile names none; nothing more
%      in the import; the excluded leaves are the profile's;
%   4. ied_stim_figures' check of summary.mat's opts against the stimulation
%      bundle's cfg.sim with the plan laid over it (rust_ied_stim_cfg)
%      passes, as it does before any figure is drawn.
%
% Asserts; prints the comparison and one PASS line. No simulation in
% MATLAB, no pool; a few seconds. Assumes setup_paths has run.
%
% See also: import_rust_run, rust_import_ied_stim_blocks, rust_import_compare,
%           make_rust_import_reference, test_rust_import_burst_mode

STAGE = 'ied_stim_blocks';
t_start = tic;
root = fileparts(which('setup_paths'));
F = fullfile(root, 'scripts', 'tests', 'fixtures', 'rust_import', STAGE, 'tiny');
assert(isfolder(fullfile(F, 'matlab')) && isfolder(fullfile(F, 'rust')), ...
    'The fixture %s is incomplete: make_rust_import_reference makes it.', F);
plan = rust_plan_read(fullfile(F, 'plan.json'));
ref_files = dir(fullfile(F, 'matlab', '*.*'));
ref_files = {ref_files(~[ref_files.isdir]).name};
ref = ied_tree(fullfile(F, 'matlab'), ref_files);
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

    % 2. A block file per row of the table, by MATLAB's names
    L = load(fullfile(runs(r).dir, 'summary.mat'), 'rows');
    want = arrayfun(@(s, b) sprintf('seed%03d_block%d.mat', s, b), L.rows.seed, L.rows.block, 'UniformOutput', false);
    have = dir(fullfile(runs(r).dir, 'seed*_block*.mat'));
    assert(isempty(setxor(want, {have.name})), 'one block file per row of the table');

    % 3. Leaf by leaf against MATLAB's files (those the fixture keeps)
    new = ied_tree(runs(r).dir, ref_files);
    fprintf('%s, plan ''%s'', %s:\n', STAGE, plan.name, runs(r).source);
    [ok, leaves] = rust_import_compare(STAGE, ref, new);
    assert(ok, 'test_rust_import_ied_stim_blocks:Differs', '%s: the imported stage differs from MATLAB''s (%d leaves; above).', ...
        runs(r).source, nnz(ismember(leaves.status, {'FAIL', 'missing'})));
    n_compared = n_compared + nnz(~strcmp(leaves.status, 'excluded'));

    % 4. The driver's check of the run against its config
    cfg = rust_ied_stim_cfg(runs(r).dir, fullfile(work, 'figs'));
    o = load(fullfile(runs(r).dir, 'summary.mat'), 'opts');
    for key = {'seeds', 'amplitude', 'n_no', 'n_stim', 'block_len', 'settle', 'fs'}
        assert(isequal(o.opts.(key{1}), cfg.sim.(key{1})), 'ied_stim_figures would refuse the run: %s', key{1});
    end
end
fprintf('PASS test_rust_import_ied_stim_blocks: %d leaves compared, from %s (%.1f s)\n', n_compared, ...
    strjoin({runs.source}, ' and '), toc(t_start));

function T = ied_tree(folder, names)
% The files of a run folder as one struct: summary (summary.mat, the table
% as a struct of columns after its variables are checked), csv
% (summary.csv read back), run_settings, and one field per block file.
T = struct();
for k = 1:numel(names)
    f = fullfile(folder, names{k});
    [~, base, ext] = fileparts(names{k});
    switch ext
        case '.csv'
            T.csv = table2struct(readtable(f), 'ToScalar', true);
        case '.mat'
            S = load(f);
            if isfield(S, 'rows'); S.rows = columns(S.rows); end
            if isfield(S, 'summary'); S.summary = columns(S.summary); end
            T.(base) = S;
    end
end
end

function s = columns(t)
assert(isequal(t.Properties.VariableNames, {'seed', 'block', 'stim', 'amplitude', 'noise_seed', 'block_len', ...
    'event_count', 'events_per_min', 'mean_rate', 'sfa_feedback', 'depression', 'seconds', 'psd', 'psd_f'}), ...
    'the table''s variables in MATLAB''s order');
s = table2struct(t, 'ToScalar', true);
end
