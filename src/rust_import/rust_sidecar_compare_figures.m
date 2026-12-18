function [S, R] = rust_sidecar_compare_figures(root_a, roots_b, opts)
%RUST_SIDECAR_COMPARE_FIGURES The paper's 17 figures: every number of their sidecars in one figure root against another's.
%
%   [S, R] = rust_sidecar_compare_figures(root_a, roots_b)
%   [S, R] = rust_sidecar_compare_figures(root_a, roots_b, 'csv', file)
%
% root_a   a folder (or a cell of folders searched in order) holding one folder per figure with its sidecars
%          (*_table.md, *_provenance.md, *_stats.md), named by registry
%          entry: a figure root of make_all_paper_figures, or the
%          manuscript's figures_latest_neuron (the final run's sidecars).
% roots_b  one folder or a cell of folders searched in order for each
%          entry (a Rust run's main and stimulation figure roots).
%
% For each row of rust_paper_figures, the sidecars of its entry folder
% are read (sorted by name, joined) on both sides and compared by
% rust_sidecar_compare. Figure 7 (Fig_Main8_Stim) is drawn only where the
% clinical panels are; when a side has no folder of that name, the
% entries it is composed from (its 'with' column: fig_ied_stim_blocks,
% fig_burst_mode) stand in for it (files_a, files_b say which), and the
% provenance sidecars, which describe the composition, are left out on
% both sides.
%
% S  one row per figure: label, name, folders used, and the counts of
%    numbers equal, within the last digit, differing, and unpaired on
%    each side; max_rel, the largest relative difference of a pair.
% R  every number, rust_sidecar_compare's table with label and name.
% 'csv' writes R to a file.
%
% See also: rust_sidecar_compare, rust_paper_figures

arguments
    root_a
    roots_b
    opts.csv (1,:) char = ''
end
if ischar(root_a) || isstring(root_a); root_a = cellstr(root_a); end
if ischar(roots_b) || isstring(roots_b); roots_b = cellstr(roots_b); end
F = rust_paper_figures();
S = table();
R = table();
for k = 1:numel(F)
    whole = has_entry(root_a, F(k)) == has_entry(roots_b, F(k));
    [ta, fa] = sidecar_text(root_a, F(k), whole);
    [tb, fb] = sidecar_text(roots_b, F(k), whole);
    row = table(string(F(k).label), string(F(k).name), string(fa), string(fb), ...
        'VariableNames', {'label', 'name', 'files_a', 'files_b'});
    if isempty(ta) || isempty(tb)
        r = table();
        counts = nan(1, 5); mx = NaN;
    else
        % Stand-ins are joined in the order that pairs the most numbers.
        r = [];
        for oa = perms(1:numel(ta))'
            for ob = perms(1:numel(tb))'
                q = rust_sidecar_compare(strjoin(ta(oa), newline), strjoin(tb(ob), newline));
                if isempty(r) || sum(~startsWith(q.class, 'only')) > sum(~startsWith(r.class, 'only'))
                    r = q;
                end
            end
        end
        c = r.class;
        counts = [sum(strcmp(c, 'equal')), sum(strcmp(c, 'last_digit')), sum(strcmp(c, 'differs')), ...
            sum(strcmp(c, 'only_a')), sum(strcmp(c, 'only_b'))];
        mx = max([0; r.rel(strcmp(c, 'differs'))]);
        r.label = repmat(string(F(k).label), height(r), 1);
        r.name = repmat(string(F(k).name), height(r), 1);
        r = movevars(r, {'label', 'name'}, 'Before', 1);
        R = [R; r]; %#ok<AGROW>
    end
    row.paired = sum(counts(1:3));
    row.equal = counts(1); row.last_digit = counts(2); row.differs = counts(3);
    row.only_a = counts(4); row.only_b = counts(5); row.max_rel = mx;
    S = [S; row]; %#ok<AGROW>
end
if ~isempty(opts.csv)
    writetable(R, opts.csv);
end
end

function tf = has_entry(roots, f)
tf = any(cellfun(@(r) isfolder(fullfile(r, f.name)), roots));
end

function [t, files] = sidecar_text(roots, f, whole)
% whole: both sides have the entry itself; otherwise its stand-ins are
% compared with it and the provenance (which describes the composition)
% is left out on both sides.
names = {f.name};
if ~has_entry(roots, f) && ~isempty(f.with); names = f.with; end
kinds = {'_table.md', '_provenance.md', '_stats.md'};
if ~whole; kinds = {'_table.md', '_stats.md'}; end
t = {}; files = {};   % t: one text per entry
for n = 1:numel(names)
    for r = 1:numel(roots)
        d = fullfile(roots{r}, names{n});
        if ~isfolder(d); continue; end
        L = dir(fullfile(d, '*.md'));
        L = L(endsWith({L.name}, kinds));
        [~, o] = sort({L.name});
        parts = {};
        for q = o
            parts{end + 1} = fileread(fullfile(d, L(q).name)); %#ok<AGROW>
            files{end + 1} = fullfile(names{n}, L(q).name); %#ok<AGROW>
        end
        if ~isempty(parts); t{end + 1} = strjoin(parts, newline); end %#ok<AGROW>
        break
    end
end
files = strjoin(files, ', ');
end
