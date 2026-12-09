function rows = tau_d_mutation_check(mutations, opts)
% TAU_D_MUTATION_CHECK Apply deliberate errors to the source, one at a time, and record which tests of the per-neuron tau_d catch each.
%
%   rows = tau_d_mutation_check(regression_tol_mutations_tau_d())
%   rows = tau_d_mutation_check(M(3:5), 'tests', {'test_tau_d_two_halves'})
%   rows = tau_d_mutation_check(M, 'tier', false, 'save_file', file)
%
% The counterpart of regression_tol_mutate for errors that the tolerance
% tier's stored references cannot see (regression_tol_mutations_tau_d says
% why). For each mutation: the file is edited, the named test scripts are
% run (and, with 'tier', the tolerance tier against the anchor), the file
% is restored, and one row records what failed. A MUTATION THAT NO TEST
% CATCHES MEANS A MISSING TEST.
%
% THE MUTATED CODE IS NEVER COMMITTED AND NEVER LEFT ON DISK, by the same
% means as regression_tol_mutate: it refuses to start unless
% `git status --porcelain -- src/` is empty, each text must occur exactly
% once, the file is restored with `git checkout -- <file>` under an
% onCleanup, and the restored blob is compared with HEAD's. Like that
% function it runs `clear classes` in the BASE workspace after writing and
% after restoring a file, which wipes the base workspace.
%
% A test "catches" a mutation when it throws or prints a failure marker
% (": FAIL", "FAILED"), which is how run_all_tests reads a test.
%
% Options:
%   tests      test scripts to run, in order (default: the quick test of
%              the feature only; the two slow ones take 106 s and 64 s per
%              mutation, so name them for the mutations that need them)
%   tier       also run regression_tol_check('anchor') (default true): it
%              shows which errors the feature-off reference sees
%   save_file  a .mat file to write the rows to (default none)
%   verbose    one line per mutation (default true)
%
% Each row: name, file, what, caught (by any test), caught_by (the names),
% first_failure (per test, its first failing line or its error), tier
% ('caught', 'passed' or 'not run'), blob_restored, seconds.
%
% See also: regression_tol_mutations_tau_d, regression_tol_mutate
arguments
    mutations struct
    opts.tests cell = {'test_SRNNCellTypePairs_tau_d'}
    opts.tier (1,1) logical = true
    opts.save_file (1,:) char = ''
    opts.verbose (1,1) logical = true
end
root = fileparts(which('setup_paths'));
dirty = git(root, 'status --porcelain -- src/');
if ~isempty(dirty)
    error('tau_d_mutation_check:DirtyTree', ...
        'src/ has uncommitted changes; a mutation is restored with git checkout and would destroy them:\n%s', dirty);
end
names = {mutations.name};
if numel(unique(names)) ~= numel(names)
    error('tau_d_mutation_check:BadMutation', 'Mutation names must be unique.');
end
for k = 1:numel(mutations)
    prepare(mutations(k), root);         % errors on a bad entry, edits nothing
end

rows = cell(1, numel(mutations));
for k = 1:numel(mutations)
    rows{k} = run_one(mutations(k), root, opts);
    if opts.verbose
        r = rows{k};
        if r.caught; by = strjoin(r.caught_by, ', '); else; by = 'NOT CAUGHT'; end
        fprintf('%-28s %-60s tier %-8s restored %d  %.0f s\n', r.name, by, r.tier, r.blob_restored, r.seconds);
    end
end
rows = [rows{:}];
if ~isempty(opts.save_file)
    save(opts.save_file, 'rows');
end
end

%% ------------------------------------------------------------------------
function row = run_one(mut, root, opts)
[file, rel, blob_head, mutated] = prepare(mut, root);
row = struct('name', mut.name, 'file', mut.file, 'what', mut.what);
t_start = tic;

% From here on the file is restored however this function ends.
restore = onCleanup(@() restore_file(root, rel));
fid = fopen(file, 'w');
fwrite(fid, mutated);
fclose(fid);
drop_cached_code();

caught_by = {};
first_failure = struct();
for t = 1:numel(opts.tests)
    [failed, line] = run_test(opts.tests{t});
    first_failure.(opts.tests{t}) = line;
    if failed
        caught_by{end + 1} = opts.tests{t}; %#ok<AGROW>
    end
end
row.tier = 'not run';
if opts.tier
    try
        [~, ok] = evalc('regression_tol_check(''anchor'', ''verbose'', false)');
    catch
        ok = false;
    end
    if ok; row.tier = 'passed'; else; row.tier = 'caught'; end
end

delete(restore);                         % git checkout and a second clear, now
blob_now = strtrim(git(root, sprintf('hash-object -- "%s"', rel)));
row.blob_restored = strcmp(blob_now, blob_head) && ...
    isempty(git(root, sprintf('status --porcelain -- "%s"', rel)));
if ~row.blob_restored
    error('tau_d_mutation_check:NotRestored', ...
        '%s: %s was NOT restored (blob %s, HEAD has %s). Restore it by hand: git checkout -- %s', ...
        mut.name, mut.file, blob_now, blob_head, rel);
end
row.caught = ~isempty(caught_by);
row.caught_by = caught_by;
row.first_failure = first_failure;
row.seconds = toc(t_start);
end

function [failed, line] = run_test(test_name)
% Run one test script in this function's workspace; FAILED when it throws
% or prints a failure marker. LINE is the error or the first failing line.
line = '';
rng_state = rng;
warn_state = warning;
figures_before = findall(groot, 'Type', 'figure');
try
    output = evalc(test_name);
    hit = regexp(output, '[^\n]*(: FAIL|FAILED|FAILURES)[^\n]*', 'match', 'once');
    failed = ~isempty(hit);
    if failed; line = strtrim(hit); end
catch err
    failed = true;
    line = sprintf('threw: %s', err.message);
end
rng(rng_state);
warning(warn_state);
close(setdiff(findall(groot, 'Type', 'figure'), figures_before));
end

function [file, rel, blob_head, mutated] = prepare(mut, root)
% Check one mutation and return the mutated file as bytes. Edits nothing.
file = fullfile(root, mut.file);
if ~isfile(file)
    error('tau_d_mutation_check:BadMutation', '%s: no file %s.', mut.name, mut.file);
end
rel = strrep(mut.file, '\', '/');
tree = git(root, sprintf('ls-tree HEAD -- "%s"', rel));
tok = regexp(tree, 'blob ([0-9a-f]{40})', 'tokens', 'once');
if isempty(tok)
    error('tau_d_mutation_check:BadMutation', '%s: %s is not tracked by git.', mut.name, mut.file);
end
blob_head = tok{1};
if ~isempty(git(root, sprintf('status --porcelain -- "%s"', rel)))
    error('tau_d_mutation_check:DirtyTree', '%s: %s is modified; refusing to mutate it.', mut.name, mut.file);
end
fid = fopen(file, 'r');
text = fread(fid, [1 Inf], 'uint8=>char');   % one char per byte, no decoding
fclose(fid);
needle = char(mut.find);
patch = char(mut.replace);
hits = strfind(text, needle);
if numel(hits) ~= 1
    error('tau_d_mutation_check:BadMutation', ...
        '%s: the text to find occurs %d times in %s; it must occur exactly once.', ...
        mut.name, numel(hits), mut.file);
end
if strcmp(needle, patch)
    error('tau_d_mutation_check:BadMutation', '%s: the replacement equals the text it replaces.', mut.name);
end
mutated = uint8([text(1:hits - 1), patch, text(hits + numel(needle):end)]);
end

function restore_file(root, rel)
git(root, sprintf('checkout -- "%s"', rel));
drop_cached_code();
end

function drop_cached_code()
% As regression_tol_mutate: clear the loaded classdef in the base
% workspace (inside a function it would clear this function's variables).
state = warning('off', 'all');
evalc('evalin(''base'', ''clear classes'')');
warning(state);
rehash;
end

function out = git(root, args)
[status, out] = system(sprintf('git -C "%s" %s', root, args));
if status ~= 0
    error('tau_d_mutation_check:Git', 'git %s failed:\n%s', args, out);
end
out = strtrim(out);
end
