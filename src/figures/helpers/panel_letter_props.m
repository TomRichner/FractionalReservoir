function p = panel_letter_props(x)
% PANEL_LETTER_PROPS Name-value pairs of a drawn panel letter: its string, size, weight and tag.
%
%   lp = PANEL_LETTER_PROPS('A');   % or PANEL_LETTER_PROPS(1)
%   text(ax, x, y, '', lp{:}, 'Units', 'normalized', ...)   % '' : text's positional string, which 'String' then sets
%   annotation(fig, 'textbox', pos, lp{:}, 'LineStyle', 'none', ...)
%
% p = {'String', 'A', 'FontSize', letter_fs, 'FontWeight', letter_weight,
%      'Tag', 'panel_letter_A'} (manuscript_style; panel_letter_text). The
% Neuron style (Tom, 2026-12-03): a bold capital without parentheses, in
% the figure's sans-serif font. The tag is how canvas_audit and
% canvas_type recognize the letter (a bare capital could be any text, as
% the P, S and W of the input steps are), so put a figure's own
% name-value pairs before lp{:} only if they do not set the Tag. Placement
% is the caller's: above-left of the panel, outside the axes, at the left
% edge of its tick-label / axis-name column, the letters of one row on one
% baseline.
%
% See also: panel_letter_text, manuscript_style, canvas_audit

st = manuscript_style();
s = panel_letter_text(x);
p = {'String', s, 'FontSize', st.letter_fs, 'FontWeight', st.letter_weight, 'Tag', ['panel_letter_' s]};
end
