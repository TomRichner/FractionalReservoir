function R = rust_sidecar_compare(text_a, text_b)
%RUST_SIDECAR_COMPARE Every number of two figure sidecars, paired, and how far apart each pair is.
%
%   R = rust_sidecar_compare(text_a, text_b)
%
% text_a, text_b: the text of two sidecars of one figure (the *_table.md
% and *_provenance.md the figure code writes), as char or string; a cell
% of texts is joined with newlines. Typically a is the committed sidecar
% of the final MATLAB run and b the one written from a Rust run
% (T7 of FractionalReservoirRust's docs/Rust_Analyses_Plan.md).
%
% HOW NUMBERS ARE PAIRED. Each line is reduced to its skeleton: every
% number replaced by '#', every `backtick span` (paths, preset names,
% file names) by '`P`', white space collapsed. The skeletons of the two
% texts are aligned by their longest common subsequence; in an aligned
% pair of lines the numbers are paired in order. In a stretch between two
% aligned lines that is unaligned on both sides, lines are paired in
% order when they carry the same count of numbers (those pairs are
% marked 'loose': the words differ, the numbers line up). Every other
% number is unpaired.
%
% A NUMBER is a decimal literal with optional sign and exponent that is
% not part of a word: not preceded by a letter, digit, '_', '.' or a sign
% after a digit (so sfa1_std1, EEx1p5, s9-10, 5d7127eb, trials15 carry
% none) and not followed by a letter or '_'. Numbers in backtick spans
% are not compared. The Unicode minus is read as '-'.
%
% R: a table, one row per number (paired or not), with
%   line_a, line_b     line numbers (NaN where unpaired)
%   pos_a, pos_b       the number's place in its line (1, 2, ...)
%   text_a, text_b     the printed numbers ('' where unpaired)
%   value_a, value_b   their values
%   class              'equal'      the same value (to every printed digit)
%                      'last_digit' differ by at most one unit in the last
%                                   place of the coarser of the two
%                      'differs'    farther apart
%                      'only_a', 'only_b'   unpaired
%   rel                |a - b| / max(|a|, |b|) (0 for equal, NaN unpaired)
%   loose              paired through a 'loose' line pair
%   context_a, context_b   the lines, trimmed
%
% The comparison computes nothing about the run: it reads two texts.
% rust_sidecar_compare_figures runs it over the paper's figures.
%
% See also: rust_sidecar_compare_figures, rust_paper_figures

if iscell(text_a); text_a = strjoin(text_a, newline); end
if iscell(text_b); text_b = strjoin(text_b, newline); end
La = split_lines(char(text_a));
Lb = split_lines(char(text_b));
[Ka, Na] = cellfun(@line_numbers, La, 'UniformOutput', false);
[Kb, Nb] = cellfun(@line_numbers, Lb, 'UniformOutput', false);

pairs = lcs_pairs(Ka, Kb);                    % [ia ib] of aligned lines
loose = false(size(pairs, 1), 1);
% Stretches between anchors: pair lines in order with equal counts.
anchors = [0 0; pairs; numel(La) + 1, numel(Lb) + 1];
extra = zeros(0, 2);
for k = 1:size(anchors, 1) - 1
    ga = anchors(k, 1) + 1:anchors(k + 1, 1) - 1;
    gb = anchors(k, 2) + 1:anchors(k + 1, 2) - 1;
    ga = ga(cellfun(@numel, Na(ga)) > 0);
    gb = gb(cellfun(@numel, Nb(gb)) > 0);
    j = 1;
    for i = 1:numel(ga)
        while j <= numel(gb) && numel(Nb{gb(j)}) ~= numel(Na{ga(i)})
            j = j + 1;
        end
        if j > numel(gb); break; end
        extra(end + 1, :) = [ga(i) gb(j)]; %#ok<AGROW>
        j = j + 1;
    end
end
pairs = [pairs; extra];
loose = [loose; true(size(extra, 1), 1)];

rows = {};
used_a = false(numel(La), 1);
used_b = false(numel(Lb), 1);
for p = 1:size(pairs, 1)
    ia = pairs(p, 1); ib = pairs(p, 2);
    na = Na{ia}; nb = Nb{ib};
    m = min(numel(na), numel(nb));
    for q = 1:m
        rows(end + 1, :) = pair_row(ia, ib, q, q, na{q}, nb{q}, loose(p), La{ia}, Lb{ib}); %#ok<AGROW>
    end
    for q = m + 1:numel(na)
        rows(end + 1, :) = only_row(ia, NaN, q, NaN, na{q}, '', La{ia}, ''); %#ok<AGROW>
    end
    for q = m + 1:numel(nb)
        rows(end + 1, :) = only_row(NaN, ib, NaN, q, '', nb{q}, '', Lb{ib}); %#ok<AGROW>
    end
    used_a(ia) = true; used_b(ib) = true;
end
for ia = find(~used_a)'
    for q = 1:numel(Na{ia})
        rows(end + 1, :) = only_row(ia, NaN, q, NaN, Na{ia}{q}, '', La{ia}, ''); %#ok<AGROW>
    end
end
for ib = find(~used_b)'
    for q = 1:numel(Nb{ib})
        rows(end + 1, :) = only_row(NaN, ib, NaN, q, '', Nb{ib}{q}, '', Lb{ib}); %#ok<AGROW>
    end
end
names = {'line_a', 'line_b', 'pos_a', 'pos_b', 'text_a', 'text_b', 'value_a', 'value_b', 'class', 'rel', 'loose', ...
    'context_a', 'context_b'};
if isempty(rows)
    R = cell2table(cell(0, numel(names)), 'VariableNames', names);
else
    R = cell2table(rows, 'VariableNames', names);
    R = sortrows(R, {'line_a', 'pos_a', 'line_b', 'pos_b'});
end
end

function L = split_lines(t)
t = strrep(t, sprintf('\r\n'), newline);
L = strsplit(t, newline, 'CollapseDelimiters', false)';
end

function [key, nums] = line_numbers(s)
s = strrep(s, char(8722), '-');
masked = regexprep(s, '`[^`]*`', '`P`');
pat = '(?<![A-Za-z0-9_.])(?<![0-9][-+])[-+]?(?:\d+\.?\d*|\.\d+)(?:[eE][-+]?\d+)?(?![A-Za-z_0-9])';
nums = regexp(masked, pat, 'match');
skel = regexprep(masked, pat, '#');
key = strtrim(regexprep(skel, '\s+', ' '));
end

function P = lcs_pairs(A, B)
% Longest common subsequence of two cell arrays of char by equality.
n = numel(A); m = numel(B);
[~, ~, id] = unique([A(:); B(:)]);
a = id(1:n); b = id(n + 1:end);
C = zeros(n + 1, m + 1, 'uint32');
for i = n:-1:1
    for j = m:-1:1
        if a(i) == b(j)
            C(i, j) = C(i + 1, j + 1) + 1;
        else
            C(i, j) = max(C(i + 1, j), C(i, j + 1));
        end
    end
end
P = zeros(0, 2);
i = 1; j = 1;
while i <= n && j <= m
    if a(i) == b(j)
        P(end + 1, :) = [i j]; %#ok<AGROW>
        i = i + 1; j = j + 1;
    elseif C(i + 1, j) >= C(i, j + 1)
        i = i + 1;
    else
        j = j + 1;
    end
end
end

function r = pair_row(ia, ib, qa, qb, sa, sb, loose, ca, cb)
va = str2double(sa); vb = str2double(sb);
if strcmp(norm_text(sa), norm_text(sb)) || va == vb
    cls = 'equal'; rel = 0;
else
    unit = max(last_unit(sa), last_unit(sb));
    d = abs(va - vb);
    rel = d / max(abs(va), abs(vb));
    if d <= unit * (1 + 1e-9)
        cls = 'last_digit';
    else
        cls = 'differs';
    end
end
r = {ia, ib, qa, qb, sa, sb, va, vb, cls, rel, loose, strtrim(ca), strtrim(cb)};
end

function r = only_row(ia, ib, qa, qb, sa, sb, ca, cb)
if isempty(sa); cls = 'only_b'; else; cls = 'only_a'; end
r = {ia, ib, qa, qb, sa, sb, str2double(sa), str2double(sb), cls, NaN, false, strtrim(ca), strtrim(cb)};
end

function s = norm_text(s)
s = regexprep(s, '^\+', '');
end

function u = last_unit(s)
% One unit in the last printed place of a decimal literal.
parts = regexp(s, '[eE]', 'split');
e = 0;
if numel(parts) > 1; e = str2double(parts{2}); end
dot = strfind(parts{1}, '.');
decimals = 0;
if ~isempty(dot); decimals = numel(parts{1}) - dot; end
u = 10 ^ (e - decimals);
end
