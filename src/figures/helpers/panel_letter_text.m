function s = panel_letter_text(x)
% PANEL_LETTER_TEXT The string of a panel letter: a bare capital, 'A', 'B', ... 'Z', 'AA', ...
%
%   PANEL_LETTER_TEXT(1)       'A'
%   PANEL_LETTER_TEXT(28)      'AB'  (spreadsheet-column style past Z)
%   PANEL_LETTER_TEXT('c')     'C'
%   PANEL_LETTER_TEXT('(B)')   'B'   (parentheses and spaces dropped)
%
% The one definition of what a panel letter says. The manuscript targets
% Neuron, whose figures label panels with bold capitals and no parentheses
% (Tom, 2026-12-03: "Neuron uses bold capital letters, A, B, C, D, and so
% on without parentheses () in the figures"). Until then every figure
% wrote '(A)' itself. The letter's size and weight are manuscript_style's
% letter_fs and letter_weight; panel_letter_props gives the text
% properties together. Text that cites a panel (a caption, a sidecar
% table: "(A) shows ...") is not a drawn letter and keeps its parentheses.
%
% See also: panel_letter_props, panel_letters, manuscript_style

arguments
    x
end
if isnumeric(x)
    k = x;
    if ~(isscalar(k) && k >= 1 && k == round(k))
        error('panel_letter_text:BadIndex', 'A panel index is a positive integer, got %s.', mat2str(k));
    end
    s = '';
    while k > 0
        r = mod(k - 1, 26);
        s = [char('A' + r), s]; %#ok<AGROW>
        k = floor((k - 1) / 26);
    end
    return
end
s = upper(regexprep(char(x), '[\s()]', ''));
if isempty(s) || isempty(regexp(s, '^[A-Z]+$', 'once'))
    error('panel_letter_text:BadLetter', 'A panel letter is one or more letters, got ''%s''.', char(x));
end
end
