function [ok, diffs, info] = regression_local_baseline(action, baseline_dir, opts)
% REGRESSION_LOCAL_BASELINE The three ultrarapid runs compared bit for bit with outputs kept from an earlier commit, without Java.
%
%   regression_local_baseline('capture', baseline_dir)        % once, on the untouched code
%   ok = regression_local_baseline('check', baseline_dir)     % after every edit
%   [ok, diffs, info] = regression_local_baseline('check', baseline_dir, 'keep', true)
%
% WHY IT EXISTS. The byte-exact tiers (regression_rapid_check and its chain
% and release siblings) reduce a run to a digest with regression_digest,
% which needs a Java virtual machine for its MD5 and its canonical paths. A
% MATLAB without one (the MacBook, 2026-12-09: usejava('jvm') is 0) runs the
% simulations of those tiers and then errors before anything is compared.
% This function stands in for them ON SUCH A MACHINE ONLY: it runs the same
% three run functions (regression_rapid_run, regression_rapid_chain_run,
% regression_rapid_release_run) and compares every saved variable with the
% copy under BASELINE_DIR, which 'capture' wrote from the code as it stood
% before the change under test.
%
% WHAT IT SHOWS AND WHAT IT DOES NOT. A pass says that nothing the three
% runs save has moved, to the last bit, RELATIVE TO THE COMMIT THE BASELINE
% WAS CAPTURED FROM, on this machine. It does not compare with the
% committed reference digests under scripts/tests/fixtures/, so it is not a
% replacement for the real tiers: those are still to be run on a machine
% with Java before a merge.
%
% THE COMPARISON. Every .mat file of each run, every variable, walked
% through structs and cells. Numeric, logical and char arrays must agree in
% class, size and bytes (NaN counts as equal to NaN; +0 and -0 differ, as
% they do under the MD5 of regression_digest; a sparse array is compared
% through its pattern and its values). Function handles are compared by
% their text. Objects, datetimes and durations are compared by class only,
% as regression_digest does. The list of files must agree too.
%
% BASELINE_DIR holds one subfolder per run (rapid, rapid_chain,
% rapid_release) and baseline_info.mat (the commit, the date, the MATLAB
% version). 'capture' refuses a folder that already holds a baseline and a
% working tree with uncommitted changes under src/ or scripts/ (pass
% 'allow_dirty', true to lift the second).
%
% See also: regression_rapid_check, regression_digest, regression_tol_check
arguments
    action (1,:) char {mustBeMember(action, {'capture', 'check'})}
    baseline_dir (1,:) char
    opts.keep (1,1) logical = false
    opts.allow_dirty (1,1) logical = false
    opts.max_listed (1,1) double = 40
end
runs = {'rapid', @regression_rapid_run; ...
        'rapid_chain', @regression_rapid_chain_run; ...
        'rapid_release', @regression_rapid_release_run};
project_root = fileparts(which('setup_paths'));
info_file = fullfile(baseline_dir, 'baseline_info.mat');
ok = true; diffs = {}; info = struct();

if strcmp(action, 'capture')
    if isfile(info_file)
        error('regression_local_baseline:Exists', ...
            'A baseline already exists at %s. It is never overwritten; name a new folder.', baseline_dir);
    end
    [commit, dirty] = git_state(project_root);
    if dirty && ~opts.allow_dirty
        error('regression_local_baseline:DirtyTree', ...
            'src/ or scripts/ has uncommitted changes; a baseline is captured from a commit.');
    end
    if ~isfolder(baseline_dir); mkdir(baseline_dir); end
    for k = 1:size(runs, 1)
        runs{k, 2}(fullfile(baseline_dir, runs{k, 1}));
    end
    made_on = datestr(now, 'yyyy-mm-dd HH:MM:SS'); %#ok<TNOW1,DATST>
    matlab_version = version;
    threads = maxNumCompThreads;
    save(info_file, 'commit', 'dirty', 'made_on', 'matlab_version', 'threads');
    fprintf('regression_local_baseline: captured from %s into %s\n', commit, baseline_dir);
    info = struct('commit', commit, 'dirty', dirty);
    return;
end

if ~isfile(info_file)
    error('regression_local_baseline:NoBaseline', 'No baseline at %s. Capture one first.', baseline_dir);
end
B = load(info_file);
fprintf('Baseline: %s\n  captured %s from commit %s\n', baseline_dir, B.made_on, B.commit);
% (datestr, not datetime: on 2026-12-09 the settings service of this
% machine's MATLAB session failed part way through a day's work, after
% which datetime, addpath and settings aborted any call; datestr does not
% go through it.)
scratch = fullfile(tempdir, ['regression_local_' datestr(now, 'yyyymmdd_HHMMSS')]); %#ok<TNOW1,DATST>
mkdir(scratch);
n_leaves = 0;
for k = 1:size(runs, 1)
    new_dir = fullfile(scratch, runs{k, 1});
    runs{k, 2}(new_dir);
    [d, n] = compare_dirs(fullfile(baseline_dir, runs{k, 1}), new_dir, runs{k, 1});
    diffs = [diffs; d]; %#ok<AGROW>
    n_leaves = n_leaves + n;
end
ok = isempty(diffs);
info = struct('scratch', scratch, 'n_leaves', n_leaves, 'baseline_commit', B.commit);
if ok
    fprintf('regression_local_baseline: PASS, %d leaves identical to the baseline\n', n_leaves);
    if ~opts.keep; rmdir(scratch, 's'); end
else
    fprintf('regression_local_baseline: %d DIFFERENCE(S) in %d leaves; kept %s\n', ...
        numel(diffs), n_leaves, scratch);
    for i = 1:min(numel(diffs), opts.max_listed)
        fprintf('  %s\n', diffs{i});
    end
    if numel(diffs) > opts.max_listed
        fprintf('  ... and %d more\n', numel(diffs) - opts.max_listed);
    end
end
end

%% ------------------------------------------------------------------------
function [diffs, n_leaves] = compare_dirs(ref_dir, new_dir, tag)
diffs = {}; n_leaves = 0;
ref_files = list_files(ref_dir);
new_files = list_files(new_dir);
only_ref = setdiff(ref_files, new_files);
only_new = setdiff(new_files, ref_files);
for i = 1:numel(only_ref); diffs{end + 1, 1} = sprintf('%s/%s: file only in the baseline', tag, only_ref{i}); end %#ok<AGROW>
for i = 1:numel(only_new); diffs{end + 1, 1} = sprintf('%s/%s: file only in the new run', tag, only_new{i}); end %#ok<AGROW>
both = intersect(ref_files, new_files);
warn_state = warning('off', 'all');            % loading objects is noisy
restore_warn = onCleanup(@() warning(warn_state));
for i = 1:numel(both)
    if ~endsWith(both{i}, '.mat'); continue; end
    A = load(fullfile(ref_dir, both{i}));
    N = load(fullfile(new_dir, both{i}));
    [d, n] = walk([tag '/' both{i} '::'], A, N);
    diffs = [diffs; d]; %#ok<AGROW>
    n_leaves = n_leaves + n;
end
end

function files = list_files(folder)
L = dir(fullfile(folder, '**', '*'));
L = L(~[L.isdir]);
files = cell(numel(L), 1);
for k = 1:numel(L)
    full_path = fullfile(L(k).folder, L(k).name);
    files{k} = strrep(full_path(numel(folder) + 2:end), '\', '/');
end
end

function [diffs, n] = walk(key, a, b)
% Compare two values of any basic class; N is the number of leaves visited.
diffs = {}; n = 0;
if ~strcmp(class(a), class(b))
    diffs = {sprintf('%s class %s -> %s', key, class(a), class(b))}; n = 1; return;
end
if ~isequal(size(a), size(b))
    diffs = {sprintf('%s size [%s] -> [%s]', key, num2str(size(a)), num2str(size(b)))}; n = 1; return;
end
if isstruct(a)
    fa = fieldnames(a); fb = fieldnames(b);
    gone = setdiff(fa, fb); added = setdiff(fb, fa);
    for i = 1:numel(gone);  diffs{end + 1, 1} = sprintf('%s.%s: field only in the baseline', key, gone{i}); end %#ok<AGROW>
    for i = 1:numel(added); diffs{end + 1, 1} = sprintf('%s.%s: field only in the new run', key, added{i}); end %#ok<AGROW>
    common = intersect(fa, fb, 'stable');
    for e = 1:numel(a)
        if isscalar(a); ek = key; else; ek = sprintf('%s(%d)', key, e); end
        for i = 1:numel(common)
            [d, m] = walk([ek '.' common{i}], a(e).(common{i}), b(e).(common{i}));
            diffs = [diffs; d]; n = n + m; %#ok<AGROW>
        end
    end
elseif iscell(a)
    for e = 1:numel(a)
        [d, m] = walk(sprintf('%s{%d}', key, e), a{e}, b{e});
        diffs = [diffs; d]; n = n + m; %#ok<AGROW>
    end
elseif isa(a, 'function_handle')
    n = 1;
    if ~strcmp(func2str(a), func2str(b))
        diffs = {sprintf('%s function handle text differs', key)};
    end
elseif isnumeric(a) || islogical(a) || ischar(a)
    n = 1;
    if ~same_bits(a, b)
        diffs = {sprintf('%s %s', key, describe(a, b))};
    end
elseif isstring(a)
    n = 1;
    if ~isequaln(a, b); diffs = {sprintf('%s string differs', key)}; end
elseif istable(a)
    [diffs, n] = walk([key '<table>'], table2struct(a, 'ToScalar', true), table2struct(b, 'ToScalar', true));
else
    n = 1;                                      % an object: class only, as regression_digest does
end
end

function tf = same_bits(a, b)
if issparse(a) ~= issparse(b); tf = false; return; end
if issparse(a)
    [ia, ja, va] = find(a); [ib, jb, vb] = find(b);
    tf = isequal(ia, ib) && isequal(ja, jb) && same_bits(va, vb);
    return;
end
if isempty(a); tf = true; return; end
if ischar(a) || islogical(a); tf = isequal(a, b); return; end
if ~isreal(a) || ~isreal(b)
    tf = isreal(a) == isreal(b) && same_bits(real(a), real(b)) && same_bits(imag(a), imag(b));
    return;
end
if isfloat(a)
    a(isnan(a)) = NaN; b(isnan(b)) = NaN;       % one NaN bit pattern
end
tf = isequal(typecast(a(:), 'uint8'), typecast(b(:), 'uint8'));
end

function s = describe(a, b)
if isfloat(a)
    da = double(full(a(:))); db = double(full(b(:)));
    moved = ~((da == db) | (isnan(da) & isnan(db)));
    d = abs(da - db); d(~isfinite(d)) = Inf;
    scale = max(abs(da(isfinite(da))));
    if isempty(scale) || scale == 0; scale = 1; end
    s = sprintf('%d of %d elements moved, largest |diff| %.3g (%.3g of the largest magnitude)', ...
        nnz(moved), numel(da), max([d(moved); 0]), max([d(moved); 0]) / scale);
    if ~any(moved); s = [s ' (bytes differ only: a signed zero)']; end
else
    s = sprintf('%d of %d elements differ', nnz(a(:) ~= b(:)), numel(a));
end
end

function [commit, dirty] = git_state(root)
[st, out] = system(sprintf('git -C "%s" rev-parse HEAD', root));
if st ~= 0; commit = 'unknown'; else; commit = strtrim(out); end
[st, out] = system(sprintf('git -C "%s" status --porcelain -- src scripts', root));
dirty = st ~= 0 || ~isempty(strtrim(out));
end
