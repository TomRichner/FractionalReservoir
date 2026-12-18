function [ok, leaves] = rust_import_compare(stage, ref, new, opts)
%RUST_IMPORT_COMPARE An imported Rust stage against MATLAB's own, leaf by leaf, under the Rust-against-MATLAB profile.
%
%   [ok, leaves] = rust_import_compare(stage, ref, new)
%   ... = rust_import_compare(stage, ref, new, 'stable', {'examples(1)', 'kicked'})
%
%   stage   the stage's name (its rows of rust_import_tol_settings)
%   ref     MATLAB's file(s) as a struct: load(...) of what the stage wrote
%   new     the same of what import_rust_run wrote
%   ok      true when every leaf of either side passes or is excluded
%   leaves  regression_tol_compare's table, with the status 'excluded' and
%           a column class added
%
% regression_tol_compare does the comparing, element by element, with the
% tolerances of rust_import_tol_settings: a leaf's class by its key, and
% EXACT where no row names it. Around it:
%   - leaves that are spectra are matched to MATLAB's order first (nearest
%     eigenvalue first), so they are compared as sets;
%   - a leaf in the import that MATLAB's file does not have FAILS here
%     (regression_tol_compare reports a 'new' leaf and passes it, which is
%     right for a model that gains fields and wrong for an importer: a
%     misnamed field would pass as one missing leaf and one new one);
%   - the excluded leaves are neither compared nor counted as missing.
%
% Name-value options
%   stable    key prefixes of the runs the plan expects to be stable
%             ('examples(1)', 'kicked'): the class STATE is STATE_STABLE
%             under them and STATE_CHAOTIC elsewhere. Default: none.
%   verbose   print the summary (default true)
%
% Prints one line per class (leaves, the worst relative difference, the
% tolerance), the excluded leaves with their reasons, and every failure.
%
% See also: rust_import_tol_settings, regression_tol_compare, import_rust_run

arguments
    stage (1,:) char
    ref (1,1) struct
    new (1,1) struct
    opts.stable cell = {}
    opts.verbose (1,1) logical = true
end
P = rust_import_tol_settings(stage);
rows = P.stage;

% Spectra: the import's eigenvalues in MATLAB's order.
new = match_leaves(ref, new, '', rows.spectra);

% The profile as regression_tol_compare's settings: exact by default, one
% override per class row (two for STATE: stable prefixes first).
T = regression_tol_settings();
T.rtol = struct('pointwise', 0, 'stable', 0, 'band', 0);
T.discrete = {};
T.anchor_superseded = cell(0, 2);
override = cell(0, 2); class_of = cell(0, 2);
for k = 1:size(rows.classes, 1)
    [pattern, name] = rows.classes{k, :};
    if strcmp(name, 'STATE')
        for j = 1:numel(opts.stable)
            % The prefix, anything below it, then the class's own pattern,
            % which begins at a field ('\.name'). (Alternatives, not a
            % bracket set: MATLAB's regexp misreads '[.({]' inside a group.)
            scoped = ['^' regexptranslate('escape', opts.stable{j}) '(\..*|\(.*|\{.*)?' strip_anchor(pattern)];
            override(end + 1, :) = {scoped, P.class.STATE_STABLE}; %#ok<AGROW>
            class_of(end + 1, :) = {scoped, 'STATE_STABLE'}; %#ok<AGROW>
        end
        name = 'STATE_CHAOTIC';
    end
    override(end + 1, :) = {pattern, P.class.(name)}; %#ok<AGROW>
    class_of(end + 1, :) = {pattern, name}; %#ok<AGROW>
end
T.override = override;

[~, leaves] = regression_tol_compare(ref, new, 'settings', T, 'verbose', false);
leaves.class = repmat({'exact'}, height(leaves), 1);
for k = 1:height(leaves)
    key = leaves.key{k};
    for j = 1:size(class_of, 1)
        if ~isempty(regexp(key, class_of{j, 1}, 'once')); leaves.class{k} = class_of{j, 2}; break; end
    end
    if strcmp(leaves.status{k}, 'new')
        leaves.status{k} = 'FAIL';
        leaves.detail{k} = 'in the import, not in MATLAB''s file';
    end
    for j = 1:size(rows.excluded, 1)
        if ~isempty(regexp(key, rows.excluded{j, 1}, 'once'))
            leaves.status{k} = 'excluded';
            leaves.detail{k} = rows.excluded{j, 2};
            leaves.class{k} = 'excluded';
            break
        end
    end
end
bad = ismember(leaves.status, {'FAIL', 'missing'});
ok = ~any(bad);

if opts.verbose
    compared = leaves(~strcmp(leaves.status, 'excluded'), :);
    fprintf('rust_import_compare: %s, %d leaves compared, %d excluded\n', stage, height(compared), ...
        nnz(strcmp(leaves.status, 'excluded')));
    names = unique(compared.class, 'stable');
    for k = 1:numel(names)
        L = compared(strcmp(compared.class, names{k}), :);
        worst = max([0; L.max_rel(isfinite(L.max_rel))]);
        tol = 0;
        if isfield(P.class, names{k}); tol = P.class.(names{k}); end
        fprintf('  %-14s %4d leaves  worst relative difference %.1e  (allowed %.0e)  %d FAIL\n', names{k}, height(L), ...
            worst, tol, nnz(ismember(L.status, {'FAIL', 'missing'})));
    end
    X = leaves(strcmp(leaves.status, 'excluded'), :);
    for k = 1:height(X)
        fprintf('  excluded       %s: %s\n', X.key{k}, X.detail{k});
    end
    F = leaves(bad, :);
    for k = 1:min(height(F), 40)
        fprintf('  %-7s %s (%s)\n          %s\n', F.status{k}, F.key{k}, F.class{k}, F.detail{k});
    end
    if height(F) > 40; fprintf('  ... and %d more (see the returned table)\n', height(F) - 40); end
end
end

%% ------------------------------------------------------------------------
function p = strip_anchor(pattern)
% A class pattern without a leading '^' (it is appended to a prefix).
p = pattern;
if ~isempty(p) && p(1) == '^'; p = p(2:end); end
end

function new = match_leaves(ref, new, prefix, patterns)
% Walk both structs as regression_tol_compare flattens them, and reorder
% every numeric leaf of NEW whose key matches a pattern to REF's order.
if isempty(patterns); return; end
if isstruct(ref) && isstruct(new) && isequal(size(ref), size(new))
    names = intersect(fieldnames(ref), fieldnames(new));
    for e = 1:numel(ref)
        at = prefix;
        if ~isscalar(ref); at = sprintf('%s(%d)', prefix, e); end
        for k = 1:numel(names)
            key = names{k};
            if ~isempty(at); key = [at '.' key]; end %#ok<AGROW>
            new(e).(names{k}) = match_leaves(ref(e).(names{k}), new(e).(names{k}), key, patterns);
        end
    end
elseif isnumeric(ref) && isnumeric(new) && isequal(size(ref), size(new)) && ...
        any(~cellfun(@isempty, regexp(prefix, patterns, 'once')))
    new = reshape(nearest_order(ref(:), new(:)), size(new));
end
end

function out = nearest_order(ref, new)
% NEW's values in the order that pairs each with the nearest value of REF:
% the closest pair first, each value used once. Two spectra that agree to
% rounding are paired exactly; two that do not still differ after it.
n = numel(ref);
out = new;
if n < 2 || any(~isfinite(ref)) || any(~isfinite(new)); return; end
D = abs(ref - new.');                       % D(i, j): ref i against new j
[~, order] = sort(D(:));
[ri, nj] = ind2sub([n n], order);
used_r = false(n, 1); used_n = false(n, 1);
left = n;
for k = 1:numel(order)
    if used_r(ri(k)) || used_n(nj(k)); continue; end
    out(ri(k)) = new(nj(k));
    used_r(ri(k)) = true; used_n(nj(k)) = true;
    left = left - 1;
    if left == 0; break; end
end
end
