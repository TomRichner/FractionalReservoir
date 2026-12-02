function [fig, txt, sources, key] = draw_margin_and_gain(cfg, run_dir, fig_w, opts)
% DRAW_MARGIN_AND_GAIN The non-normal margin per condition and the active dendritic gain over time, on a figure of their own.
%
%   [fig, txt, sources] = DRAW_MARGIN_AND_GAIN(cfg, run_dir, fig_w)
%   [...] = DRAW_MARGIN_AND_GAIN(..., 'directions', {'G_ei_diff', 'G_ei_sum'}, 'fig_h', 3.3, ...)
%
% Panels (A) and (B) of fig_main6_amplification, and (E) and (F) of
% fig_main_transients (Plan 4: the two figures share this drawing; it was a
% local function of the first until 2026-12-01). Laid out in inches: one
% margin panel (the margin omega(J_xx) - alpha(J_xx) of the dendritic block
% per sampled state: line 5 to 95 %, box the interquartile range, bar the
% median; stage eig_heatmap) and one gain panel per condition (the gain of
% the active dendritic propagator after a perturbation, medians over the
% regular states; stage transient_gain), the directions' key under the gain
% panels. Returns the numbers as markdown, the two files read, and key, the
% directions as drawn (key.keys, key.labels, key.colors one row each,
% key.styles, key.markers), for a caller that marks the same directions
% elsewhere on its page (fig_main_transients: the switch letters of its
% input row).
%
% THE GAINS ARE PER UNIT INPUT. SRNNCellTypePairs.transient_gain divides
% every direction it is given by its L2 norm, so each direction's curve
% starts at exactly 1 and the worst case (the largest singular value of
% the propagator) is at or above every direction at every time.
%
%   cfg      the calling figure's options: .conditions (select_conditions)
%            and .gain_window_s (the stretch of the horizon shown, s)
%   run_dir  the run holding eig_heatmap and transient_gain
%   fig_w    inches
%
% Options (the defaults are fig_main6_amplification's panels, unchanged)
%   directions   which gains are drawn, a subset of {'G_worst', 'G_noise',
%                'G_ei_diff', 'G_ei_sum', 'G_lyap'} in the order given
%                (default: all five). Colors, line styles and markers
%                belong to the direction, so a subset keeps them.
%   labels       the key's text, one per entry of directions (default {}:
%                'Worst case', 'Noise rms', 'Excite E / inhibit I',
%                'Excite E / excite I', 'Lyapunov direction')
%   fig_h, bottom, panel_h   inches: the figure's height, the panels' foot
%                (room for the rotated condition names and the key) and
%                the panels' height (3.6, 1.3, 1.7)
%
% See also: fig_main6_amplification, fig_main_transients, run_transient_gain

arguments
    cfg (1,1) struct
    run_dir (1,:) char
    fig_w (1,1) double {mustBePositive}
    opts.directions (1,:) cell = {'G_worst', 'G_noise', 'G_ei_diff', 'G_ei_sum', 'G_lyap'}
    opts.labels (1,:) cell = {}
    opts.fig_h (1,1) double {mustBePositive} = 3.6
    opts.bottom (1,1) double {mustBePositive} = 1.3
    opts.panel_h (1,1) double {mustBePositive} = 1.7
end
st = manuscript_style();
f_eig = resolve_data_file('', run_dir, {fullfile(run_dir, 'eig_heatmap')}, 'eig_heatmap_data.mat', ...
    'Run the stage eig_heatmap (run_eig_heatmap) first');
f_gain = resolve_data_file('', run_dir, {fullfile(run_dir, 'transient_gain')}, 'transient_gain_data.mat', ...
    'Run the stage transient_gain first');
sources = {f_eig, f_gain};
E = load(f_eig, 'cond_names', 'num_abscissa_by_cond', 'spec_abscissa_by_cond');
if ~isfield(E, 'num_abscissa_by_cond')
    error('fig_main6_amplification:OldData', '%s predates the numerical-abscissa fields; rerun run_eig_heatmap.', f_eig);
end
[m_names, m_idx] = select_conditions(E.cond_names, cfg.conditions);
G = load(f_gain, 'results', 'settings');
[g_names, g_idx] = select_conditions({G.results.name}, cfg.conditions);
results = G.results(g_idx);
n_m = numel(m_names); n_g = numel(g_names);

% Geometry (inches), made for the 9 in canvas (Plan 3, 2026-11-22): the
% margin panel narrow (0.4 in per condition), the gain panels as wide as
% the rest allows, one axis name under the middle gain panel (three of them
% ran into each other at this width), the key under (B).
fig_h = opts.fig_h; bottom = opts.bottom; ph = opts.panel_h;
m_left = 0.95; m_w = 0.4 * n_m;
g_left = m_left + m_w + 0.95; g_gap = 0.25;
g_w = (fig_w - 0.1 - g_left - (n_g - 1) * g_gap) / n_g;
fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 fig_w fig_h], 'Visible', 'off');
ax_style = {'FontSize', st.tick_fs, 'LineWidth', st.axis_lw, 'Box', 'off', 'TickDir', 'out', ...
    'TitleFontSizeMultiplier', 1, 'LabelFontSizeMultiplier', 1};

% (A) the margin.
ax = axes(fig, 'Units', 'inches', 'Position', [m_left bottom m_w ph], 'Tag', 'main6_margin'); hold(ax, 'on');
ticks = grouped_condition_label(m_names, 'tick');
lines = {'| condition | states | 5 % | 25 % | median | 75 % | 95 % |', '|---|---|---|---|---|---|---|'};
top = 0;
for i = 1:n_m
    col = st.condition_color(m_names{i});
    m = E.num_abscissa_by_cond{m_idx(i)} - E.spec_abscissa_by_cond{m_idx(i)};
    q = prctile(m, [5 25 50 75 95]);
    plot(ax, [i i], q([1 5]), '-', 'Color', col, 'LineWidth', 1.2);
    patch(ax, i + 0.25 * [-1 1 1 -1], q([2 2 4 4]), col, 'FaceAlpha', 0.35, 'EdgeColor', col);
    plot(ax, i + 0.25 * [-1 1], q([3 3]), '-', 'Color', col, 'LineWidth', 2.5);
    ticks{i} = sprintf('\\color[rgb]{%.4f,%.4f,%.4f}%s', col, ticks{i});
    lines{end + 1} = sprintf('| %s | %d | %.3g | %.3g | %.3g | %.3g | %.3g |', m_names{i}, numel(m), q); %#ok<AGROW>
    top = max(top, q(5));
end
y_hi = max(100, 25 * ceil(1.05 * top / 25));        % [0, 100] with ticks at 0 to 75, as the former Figure 5A; wider if the data need it
set(ax, ax_style{:}, 'XLim', [0.4, n_m + 0.6], 'XTick', 1:n_m, 'XTickLabel', ticks, 'TickLabelInterpreter', 'tex', ...
    'XTickLabelRotation', 45, 'YLim', [0 y_hi], 'YTick', 0:25:(y_hi - 25));
ylabel(ax, {'Non-normal amplification', 'margin (s^{-1})'}, 'FontSize', st.tick_fs);

% (B) the directional gains. Every direction has its own color, line style
% and marker, whichever of them are drawn.
ALL = {'G_worst', 'G_noise', 'G_ei_diff', 'G_ei_sum', 'G_lyap'};
all_labels = {'Worst case', 'Noise rms', 'Excite E / inhibit I', 'Excite E / excite I', 'Lyapunov direction'};
all_colors = [0 0 0; 0 0.45 0.7; 0.85 0.33 0.1; 0 0.6 0.5; 0.55 0.2 0.65];
all_styles = {'-', '--', '-.', ':', '--'}; all_marks = {'none', 'none', 'o', 's', '^'};
[known, pick] = ismember(opts.directions, ALL);
if ~all(known) || isempty(pick) || numel(unique(pick)) ~= numel(pick)
    error('draw_margin_and_gain:Directions', 'directions must be distinct names out of %s.', strjoin(ALL, ', '));
end
keys = ALL(pick); labels = all_labels(pick); colors = all_colors(pick, :);
styles = all_styles(pick); marks = all_marks(pick);
n_dir = numel(keys);
if ~isempty(opts.labels)
    assert(numel(opts.labels) == n_dir && all(cellfun(@ischar, opts.labels)), 'draw_margin_and_gain:Labels', ...
        'labels must be one text per direction (%d).', n_dir);
    labels = opts.labels;
end
key = struct('keys', {keys}, 'labels', {labels}, 'colors', colors, 'styles', {styles}, 'markers', {marks});
ia =find(strcmp(G.settings.variants, 'active'));
if ~isscalar(ia)
    error('fig_main6_amplification:NoActive', '%s has no ''active'' propagator variant.', f_gain);
end
gain_ax = gobjects(1, n_g); hh = gobjects(1, n_dir);
g_range = [Inf -Inf];                               % the medians drawn, over all panels
glines = {sprintf('| condition | direction | regular states | largest median gain in the first %g s | median gain at %g s |', ...
    cfg.gain_window_s, cfg.gain_window_s), '|---|---|---|---|---|'};
for i = 1:n_g
    ax = axes(fig, 'Units', 'inches', 'Position', [g_left + (i - 1) * (g_w + g_gap), bottom, g_w, ph], ...
        'Tag', sprintf('main6_gain_%s', g_names{i}));
    gain_ax(i) = ax; hold(ax, 'on');
    smp = results(i).samples(strcmp({results(i).samples.kind}, 'regular'));
    t = smp(1).t;
    shown = t <= cfg.gain_window_s + 1e-9;
    for k = 1:n_dir
        Y = cell2mat(arrayfun(@(s) s.(keys{k})(ia, :), smp(:), 'UniformOutput', false));
        md = median(Y, 1);
        g_range = [min(g_range(1), min(md(shown))), max(g_range(2), max(md(shown)))];
        hh(k) = plot(ax, t, md, 'Color', colors(k, :), 'LineStyle', styles{k}, 'LineWidth', 1.8, 'Marker', marks{k}, ...
            'MarkerIndices', unique(round(linspace(2, numel(t), 8))), 'MarkerSize', 4);
        glines{end + 1} = sprintf('| %s | %s | %d | %.3g | %.3g |', g_names{i}, labels{k}, numel(smp), ...
            max(md(shown)), md(find(shown, 1, 'last'))); %#ok<AGROW>
    end
    unity = yline(ax, 1, '--', 'Color', [0.5 0.5 0.5], 'LineWidth', 1.2);
    set(ax, ax_style{:}, 'YScale', 'log', 'XLim', [0 cfg.gain_window_s], 'XTick', 0:1:cfg.gain_window_s, 'YMinorTick', 'off');
    title(ax, two_lines(g_names{i}), 'FontWeight', 'normal', 'FontSize', st.tick_fs, 'Color', st.condition_color(g_names{i}));
    if i == ceil(n_g / 2)
        xlabel(ax, 'Time after perturbation (s)', 'FontSize', st.tick_fs);
    end
    if i == 1
        ylabel(ax, 'Active dendritic gain', 'FontSize', st.tick_fs);
    end
end
% One shared axis that holds every median drawn, with a little room at both
% ends: MATLAB's tight limit cut the dotted curve of the third panel at the
% floor (Tom, 2026-11-23, R8: "extend it ever so slightly so that it
% doesn't clip"). The room is 4 percent of the span in decades.
pad = 0.04 * max(log10(g_range(2) / g_range(1)), 1);
set(gain_ax, 'YLim', g_range .* 10 .^ [-pad pad]);
linkaxes(gain_ax, 'y');
% The decades, every other one when there are many: at 1.7 in MATLAB's own
% choice kept only 10^0 (9 in canvas, 2026-11-22).
yl = gain_ax(1).YLim;
dec = ceil(log10(yl(1))):floor(log10(yl(2)));
if numel(dec) > 3; dec = dec(mod(dec, 2) == 0); end
set(gain_ax, 'YTick', 10 .^ dec);
set(gain_ax(2:end), 'YTickLabel', []);
% The key in rows of two entries' height: three columns for the five
% directions and unity, two for fewer.
lg = legend(gain_ax(min(2, n_g)), [hh unity], [labels {'Unity gain'}], 'NumColumns', ceil((n_dir + 1) / 2), 'Box', 'off', ...
    'FontSize', st.tick_fs, 'Units', 'inches');
drawnow;
p = lg.Position;
x_mid = g_left + (n_g * g_w + (n_g - 1) * g_gap) / 2;
lg.Position = [min(max(x_mid - p(3) / 2, 0.1), fig_w - p(3) - 0.05), 0.02, p(3), p(4)];

txt = sprintf(['# Numbers of panels A and B\n\nPanel A: the non-normal margin omega(J_xx) - alpha(J_xx) in 1/s over the ' ...
    'states the stage eig_heatmap sampled (`%s`).\n\n%s\n\nPanel B: the gain of the active dendritic propagator, ' ...
    'medians over the regular states of the stage transient_gain (`%s`; saved horizon %g s).\n\n%s\n'], ...
    f_eig, strjoin(lines, newline), f_gain, G.settings.horizon_s, strjoin(glines, newline));
end

function t = two_lines(name)
% The condition's sentence-case title, broken before "adaptation" when it
% has a word in front of it (the panels are narrower than the long names).
t = grouped_condition_label({name}, 'sentence');
t = t{1};
k = strfind(t, ' adaptation');
if ~isempty(k) && ~startsWith(t, 'No ')
    t = {t(1:k(1) - 1), t(k(1) + 1:end)};
end
end
