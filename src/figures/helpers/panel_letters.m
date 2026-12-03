function labels = panel_letters(n)
% PANEL_LETTERS Panel labels A, B, ... Z, AA, AB, ... for n panels (panel_letter_text).
%
%   labels = PANEL_LETTERS(28)   % {'A', ..., 'Z', 'AA', 'AB'}
%
% Bare capitals since 2026-12-03 (the Neuron style, Tom: "bold capital
% letters, A, B, C, D, and so on without parentheses"); the callers draw
% them in manuscript_style's letter_weight. Until then '(a)', '(b)', ...
%
% Every figure that letters its panels used to write
%
%   arrayfun(@(ch) sprintf('(%c)', ch), char('a' + (0:n-1)), ...)
%
% which walks straight off the end of the alphabet: 'a' + 26 is '{', so panel 27
% is labelled "({)" and panel 28 "(|)". That was invisible while sheets had at
% most 26 panels, and appeared the moment the sweeps went from 4 adaptation
% regimes to 7 -- the mu sheet is 4 parameters x 7 conditions = 28 panels.
%
% It did not error. It wrote "({)" into the figure, and MATLAB only complained
% later, when savefig tried to serialise a text object whose string is not valid
% tex ("Error in state of SceneNode"), and again when openfig read it back. The
% figure still saved; the label was simply wrong.
%
% See also: panel_letter_text, panel_letter_props, AddLetters2Plots

arguments
    n (1,1) double {mustBeInteger, mustBeNonnegative}
end

labels = cell(1, n);
for k = 1:n
    labels{k} = panel_letter_text(k);
end
end
