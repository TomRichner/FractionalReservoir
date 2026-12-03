function out = fig_main_roadmap(cfg)
% FIG_MAIN_ROADMAP Figure 1, the conceptual roadmap: fixed structure is fragile (A), adaptation adds a dynamic layer M = W D (B), the two cellular gain changes (C), three predictions (D).
%
%   out = FIG_MAIN_ROADMAP('run_dir', d)
%   out = FIG_MAIN_ROADMAP('data_file', f, 'out_dir', o, 'visible', false)
%
% The new Figure 1 of Plan 4 (registry name fig_main_roadmap_grouped, tag
% Fig_Main_Roadmap; issue FD-059). Brian Lundstrom's review (2026-11-29)
% asked for a conceptual map of the whole paper in place of a figure that
% opens with random-matrix spectra: "Structural connectivity is only one
% layer of recurrent network organization. Biological adaptation creates a
% second, dynamic layer of effective connectivity". The figure it replaces,
% fig_main1_concept_networks, is kept (its panels A to C go to the
% connectivity gallery). NO EIGENVALUE PLOT anywhere in this one.
%
% Reads what the opt-in stage concept_examples saved (cx_load); errors when
% the run directory does not hold it; simulates nothing.
%
% Two rows of two panels on the common canvas (manuscript_style: canvas_w
% wide, type sizes by role):
%   A  Fixed connectivity alone is fragile. Three rows, one per regime of
%      the stage (cfg.regimes, default the examples decay, irregular and
%      runaway: the reference network at level of chaos 0.15, the reference
%      network, and the E-to-E mean raised by half). Left, a small diagram
%      of a recurrent E/I network (draw_network_schematic) whose line widths
%      say weak, strong, or E stronger than I (cfg.regime_widths). Right,
%      the SIMULATED dendritic potential x_i of n_E E and n_I I neurons of
%      the unadapted network over t_window, E in reds and I in blues, the
%      weak and the strong row on ONE y range and the runaway on its own
%      (the rule of fig_main1_concept_networks), a bar for x_i at the right
%      of every row and one time bar. The
%      traces are the stage's; nothing here is drawn by hand.
%      THE WEAK ROW IS THE STAGE'S KICKED RUN (Tom, 2026-12-01: "yes, fig 1
%      should have a kick and then a fade"): the weak network with one
%      brief input pulse to every neuron (C.kicked; by default 12 for 0.1 s
%      at t = 1 s), so the row shows rest, the kick, and the activity
%      fading back to rest; a small triangle marks where the pulse starts.
%      A stage file without the kicked run is an ERROR naming the stage to
%      rerun; the quiet unkicked run is never drawn in its place.
%   B  Adaptation adds a dynamic layer. One strongly driven E neuron with
%      its two local negative-feedback loops, SFA at the soma and STD at
%      the terminals, and its outgoing connections drawn as a wide gray
%      band (the structural weight W, fixed) around a thin core (the
%      effective weight, M = W D) (draw_neuron_adaptation_schematic). A
%      diagram.
%   C  Adaptation lowers cellular gain. The two response-curve families of
%      draw_adaptation_concepts WITHOUT its eigenvalue discs: increasing
%      SFA (black to orange) shifts the curve right, increasing STD (black
%      to teal) scales the output down.
%   D  Three predictions tested in the paper, an icon and two short lines
%      each: robustness to structure, responsiveness and memory,
%      paradoxical stimulation. The icons are drawings, not data.
%
% Writes Fig_Main_Roadmap.{png,svg,fig} and Fig_Main_Roadmap_table.md (what
% each panel shows and where each trace comes from).
%
% out.figs, out.files, out.source, out.axes (canvas, traces, concepts),
% out.regimes (the examples drawn, the kicked row with the kicked run's
% fields), out.kicked, out.kick_row, out.y_lim (3 x 2, panel A's range per row).
%
% See also: concept_examples_stage_plan, run_concept_examples_stage, cx_load,
%           draw_network_schematic, draw_neuron_adaptation_schematic,
%           schematic_arrow, draw_adaptation_concepts, fig_main1_concept_networks

arguments
    cfg.verbose     (1,:) char    = 'minimal'
    cfg.data_file   (1,:) char    = ''    % the stage's concept_examples.mat, instead of run_dir
    cfg.out_dir     (1,:) char    = ''
    cfg.save        (1,1) logical = true
    cfg.visible     (1,1) logical = true
    cfg.run_dir     (1,:) char    = ''
    cfg.preset_name (1,:) char    = ''    % panel C's depression endpoint; '' = the stage's preset
    cfg.regimes (1,3) cell        = {'decay', 'irregular', 'runaway'}   % keys of the stage's examples, top to bottom
    cfg.regime_labels (1,3) cell  = {'Too weak: activity fades', 'Too strong: chaotic', 'Imbalanced: runaway'}
    cfg.kick_label (1,:) char     = 'Input pulse'   % beside the mark where the weak row's kick starts
    cfg.regime_widths (3,2) double = [0.5 0.5; 1.6 1.6; 3.0 1.6]       % points: the diagrams' [E I] line widths
    cfg.t_window (1,2) double     = [0 6]
    cfg.n_E (1,1) double          = 4
    cfg.n_I (1,1) double          = 4
    cfg.scale_bar_s (1,1) double  = 1     % seconds, panel A's time bar
    cfg.scale_bar_x (1,1) double  = 10    % panel A's bar for x_i
    cfg.effective (1,1) double    = 0.3   % panel B: the core's width over the band's
    cfg.predictions (3,2) cell    = { ...
        '1. Robustness to structure',   'Stable over a wide range of W'; ...
        '2. Responsiveness and memory', 'Inputs amplified and remembered'; ...
        '3. Paradoxical stimulation',   'Added excitation stabilizes'}
end

setup_paths();
out_dir = default_out_dir(cfg.out_dir, mfilename('fullpath'));
C = cx_load(cfg.run_dir, cfg.data_file, 'fig_main_roadmap');
keys = {C.examples.key};
[found, idx] = ismember(cfg.regimes, keys);
if ~all(found)
    error('fig_main_roadmap:NoRegime', ['The stage file %s holds no example with key %s (it has %s). Panel A draws ' ...
        'simulated traces only: run the concept_examples stage with those examples.'], C.file, ...
        strjoin(cfg.regimes(~found), ', '), strjoin(keys, ', '));
end
X = C.examples(idx);
% The row of the kicked example draws the KICKED run (Tom, 2026-12-01:
% "yes, fig 1 should have a kick and then a fade"). No fallback to the
% unkicked run: a quiet trace under the words "activity fades" would be a
% different figure.
K = C.kicked;
if isempty(K)
    error('fig_main_roadmap:NoKick', ['The stage file %s holds no kicked run (it was written before the stage made one, ' ...
        'or with kick_example ''none''). Panel A''s weak row shows a kick and a fade: rerun the stage ' ...
        'concept_examples (run_concept_examples_stage with concept_examples_stage_plan) into the run directory.'], C.file);
end
kick_row = find(strcmp(cfg.regimes, K.key), 1);
if isempty(kick_row)
    error('fig_main_roadmap:NoKick', ['The stage''s kicked run is of the example ''%s'', which is not one of panel A''s ' ...
        'regimes (%s): rerun the stage concept_examples with kick_example set to one of them.'], K.key, ...
        strjoin(cfg.regimes, ', '));
end
for f = intersect(fieldnames(K), fieldnames(X))'   % the run's fields (traces, summaries, lambda_1) from the kicked run
    X(kick_row).(f{1}) = K.(f{1});
end
preset_name = cfg.preset_name;
if isempty(preset_name); preset_name = C.settings.preset_name; end
st = manuscript_style();
fs = st.tick_fs;
sub_color = [0.35 0.35 0.35];               % second lines, scale-bar words
sfa_color = [0.95 0.40 0.04];               % draw_adaptation_concepts' orange and teal
std_color = [0 0.60 0.55];

%% Layout (inches), from the bottom up; the height is what the rows need
W_in = st.canvas_w;
mx = 0.15; col_gap = 0.3;
pw = (W_in - 2 * mx - col_gap) / 2;         % a panel's width
xP = [mx, mx + pw + col_gap];               % left edges of the two columns
title_h = 0.42;                             % the strip for a panel's letter and title
h_row2 = 2.7; h_row1 = 3.75; row_gap = 0.3;
y2 = 0.12;                                  % bottom of row 2's content
y1 = y2 + h_row2 + title_h + row_gap;       % bottom of row 1's content
H_in = y1 + h_row1 + title_h + 0.08;
vis = 'on'; if ~cfg.visible; vis = 'off'; end
fig = figure('Color', 'w', 'Units', 'inches', 'Position', [0.5 0.5 W_in H_in], 'Visible', vis, ...
    'PaperPositionMode', 'auto');
% One invisible axes over the whole canvas, in inches: the diagrams, the
% words and the letters are drawn in it.
cv = axes(fig, 'Units', 'inches', 'Position', [0 0 W_in H_in], 'XLim', [0 W_in], 'YLim', [0 H_in], ...
    'Visible', 'off', 'Tag', 'roadmap_canvas');
hold(cv, 'on');
words = @(x, y, s, varargin) text(cv, x, y, s, 'FontSize', fs, 'VerticalAlignment', 'middle', varargin{:});

%% Panel letters and titles
titles = {'Fixed connectivity alone is fragile', 'Adaptation adds a dynamic layer', ...
    'Adaptation lowers cellular gain', 'Three predictions tested here'};
corner = [xP(1), y1 + h_row1; xP(2), y1 + h_row1; xP(1), y2 + h_row2; xP(2), y2 + h_row2];
for k = 1:4
    % The letter bold and bare (Neuron style, Tom 2026-12-03), the title
    % after it in regular weight; 0.3 in apart now that the letter has no
    % parentheses (0.45 in with '(A)').
    L = panel_letter_text(k); lp = panel_letter_props(L);
    text(cv, corner(k, 1), corner(k, 2) + title_h / 2, '', lp{:}, 'VerticalAlignment', 'middle');
    text(cv, corner(k, 1) + 0.3, corner(k, 2) + title_h / 2, titles{k}, 'FontSize', st.title_fs, ...
        'VerticalAlignment', 'middle', 'Tag', ['panel_title_' L]);
end

%% Panel A: three structures, three simulated activities
head_h = 0.3; bar_h = 0.4;                  % the column headings; the strip for the scale bars
row_h = (h_row1 - head_h - bar_h) / 3;
net_r = 0.4; net_x = xP(1) + 0.64;
tr_x = xP(1) + 1.45; tr_w = pw - 1.45 - 0.18; tr_h = row_h - 0.36;
words(net_x, y1 + h_row1 - head_h / 2, 'Structure W', 'HorizontalAlignment', 'center', 'Color', sub_color, 'Tag', 'A_heading');
words(tr_x + tr_w / 2, y1 + h_row1 - head_h / 2, 'Activity without adaptation', 'HorizontalAlignment', 'center', ...
    'Color', sub_color, 'Tag', 'A_heading');
nE = min(cfg.n_E, nnz(X(1).trace_type == 1)); nI = min(cfg.n_I, nnz(X(1).trace_type == 2));
colE = excitatory_colormap(max(nE, 1)); colI = inhibitory_colormap(max(nI, 1));
sel = cell(1, 3); span = zeros(3, 2);
for k = 1:3
    tt = X(k).t;
    in_w = tt >= cfg.t_window(1) & tt <= cfg.t_window(2);
    if ~any(in_w)
        error('fig_main_roadmap:Window', 't_window [%g %g] s lies outside the saved run (0 to %g s).', cfg.t_window, tt(end));
    end
    iE = find(X(k).trace_type == 1, nE); iI = find(X(k).trace_type == 2, nI);
    v = X(k).x_trace([iE; iI], in_w);
    sel{k} = struct('in_w', in_w, 'iE', iE, 'iI', iI);
    span(k, :) = [min(v(:)), max(v(:))];
end
% One y range for the rows whose traces fit within 1.5 times the median
% span, a range of its own for a row that does not (the runaway, whose x
% runs to 30 and would flatten the chaotic row): the rule of
% fig_main1_concept_networks. Every row carries its own bar for x_i.
width = diff(span, 1, 2);
own = width > 1.5 * median(width);
shared = [min(span(~own, 1)), max(span(~own, 2))];
y_lim = repmat(shared, 3, 1);
y_lim(own, :) = span(own, :);
y_lim = y_lim + [-1 1] .* (0.04 * diff(y_lim, 1, 2));
per_s = tr_w / diff(cfg.t_window);
ax_tr = gobjects(1, 3); nets = cell(1, 3);
for k = 1:3
    yb = y1 + bar_h + (3 - k) * row_h;        % bottom of this row
    nets{k} = draw_network_schematic(cv, [net_x, yb + row_h / 2 - 0.04], net_r, 'e_width', cfg.regime_widths(k, 1), ...
        'i_width', cfg.regime_widths(k, 2), 'heads', false, 'offsets', [1 3], 'bend', 0.2, 'tag', sprintf('A_net%d', k));
    % this row's bar for x_i, at the right end of its trace, at mid-height
    bar_len = cfg.scale_bar_x * tr_h / diff(y_lim(k, :));
    plot(cv, (tr_x + tr_w + 0.06) * [1 1], yb + 0.04 + tr_h / 2 + [-0.5 0.5] * bar_len, 'k-', 'LineWidth', 2.5, 'Tag', 'A_x_bar');
    words(tr_x, yb + row_h - 0.16, cfg.regime_labels{k}, 'Tag', 'A_regime_label');
    ax = axes(fig, 'Units', 'inches', 'Position', [tr_x, yb + 0.04, tr_w, tr_h], 'Color', 'none', ...
        'Tag', sprintf('A_trace_%s', X(k).key));
    ax_tr(k) = ax;
    hold(ax, 'on');
    s = sel{k};
    tt = X(k).t(s.in_w);
    for j = numel(s.iI):-1:1                  % I under E (type 1 on top, as the model's plots)
        plot(ax, tt, X(k).x_trace(s.iI(j), s.in_w), '-', 'Color', colI(j, :), 'LineWidth', 1, 'Tag', 'trace_I');
    end
    for j = numel(s.iE):-1:1
        plot(ax, tt, X(k).x_trace(s.iE(j), s.in_w), '-', 'Color', colE(j, :), 'LineWidth', 1, 'Tag', 'trace_E');
    end
    if k == kick_row && K.kick.t_on >= cfg.t_window(1) && K.kick.t_on <= cfg.t_window(2)
        % The kick: a small triangle under the traces where the input pulse starts, and its word.
        y_mark = y_lim(k, 1) + 0.2 * diff(y_lim(k, :));
        plot(ax, K.kick.t_on, y_mark, '^', 'MarkerSize', 5, 'MarkerFaceColor', sub_color, 'MarkerEdgeColor', 'none', ...
            'Tag', 'A_kick_mark');
        text(ax, K.kick.t_on + 0.03 * diff(cfg.t_window), y_mark, cfg.kick_label, 'FontSize', fs, 'Color', sub_color, ...
            'VerticalAlignment', 'middle', 'Tag', 'A_kick_label');
    end
    set(ax, 'XLim', cfg.t_window, 'YLim', y_lim(k, :), 'Visible', 'off');
end
% The strip under the last trace: the time bar at its left end, and what
% the vertical bars at the right of every row measure.
yb = y1 + 0.2;
plot(cv, tr_x + [0, cfg.scale_bar_s * per_s], [yb yb], 'k-', 'LineWidth', 2.5, 'Tag', 'A_time_bar');
words(tr_x + cfg.scale_bar_s * per_s + 0.08, yb, sprintf('%g s', cfg.scale_bar_s), 'Color', sub_color, 'Tag', 'A_bar_label');
words(tr_x + tr_w + 0.08, yb, sprintf('Bars: x_i = %g', cfg.scale_bar_x), 'Color', sub_color, ...
    'HorizontalAlignment', 'right', 'Interpreter', 'tex', 'Tag', 'A_bar_label');

%% Panel B: the neuron and its two loops
nb_scale = min(1, (pw - 0.1) / 4.0);
nb = draw_neuron_adaptation_schematic(cv, [xP(2) + 0.12, y1 + 0.02], nb_scale, 'effective', cfg.effective, ...
    'font_size', fs, 'sfa_color', sfa_color, 'std_color', std_color);

%% Panel C: the response curves, without the eigenvalue discs
% The gap holds the right curve's own y name (the two y axes are different
% quantities, see below); the pair is as wide as before (1.42 + 0.45 + 1.42).
sig_w = 1.30; sig_h = 1.4; yC = y2 + 0.72;
xC = xP(1) + [0.78, 0.78 + sig_w + 0.69];
in2n = @(x, y, w, h) [x / W_in, y / H_in, w / W_in, h / H_in];
posC = zeros(4, 4);
posC(1, :) = in2n(xC(1), yC, sig_w, sig_h);
posC(3, :) = in2n(xC(2), yC, sig_w, sig_h);
A = draw_adaptation_concepts(fig, preset_name, posC, 'arrows', true, 'font_size', fs, 'discs', false);
set(findall(A.axes, '-property', 'FontSize'), 'FontSize', fs);
for k = 1:numel(A.axes); set([A.axes(k).XLabel, A.axes(k).YLabel], 'FontSize', st.label_fs); end   % axis names at label_fs
set(A.axes, 'TickDir', 'out', 'LineWidth', st.axis_lw);
% The two y axes are different quantities, so each keeps its own name:
% the SFA curves are phi(x - shift), the rate r (an F-I curve: SFA acts
% before the synapse), while the STD curves are B phi(x), the synaptic
% output theta = r B (draw_adaptation_concepts names both 'Synaptic
% output', which is right for the second only; its default is left as it
% is for fig_main1_concept_networks). One x name under both curves: at this
% width the two x names would run into each other.
ylabel(A.axes(1), 'Firing rate');
ylabel(A.axes(2), 'Synaptic output');
xlabel(A.axes(2), '');
hx = A.axes(1).XLabel;
mid_in = (xC(1) + xC(2) + sig_w) / 2;         % the middle of the two axes, inches
hx.Units = 'data';
hx.Position(1) = A.axes(1).XLim(1) + (mid_in - xC(1)) / sig_w * diff(A.axes(1).XLim);
% 'Increasing STD' is centered over its arrow near the axes' right end and
% would run into panel D: it ends at the axes' right end instead.
ht = findobj(A.arrows, 'Tag', 'text_std');
set(ht, 'HorizontalAlignment', 'right', 'Position', [A.axes(2).XLim(2), ht.Position(2:3)]);

%% Panel D: three predictions
rowD = h_row2 / 3;
icon_w = 0.95; icon_h = 0.62;
accent = [0 0.447 0.698];
for k = 1:3
    yc = y2 + h_row2 - (k - 0.5) * rowD;
    draw_icon(cv, k, [xP(2) + 0.08, yc - icon_h / 2, icon_w, icon_h], accent, st);
    words(xP(2) + icon_w + 0.3, yc + 0.15, cfg.predictions{k, 1}, 'Tag', 'D_heading');
    words(xP(2) + icon_w + 0.3, yc - 0.15, cfg.predictions{k, 2}, 'Color', sub_color, 'Tag', 'D_line');
end

%% Save, and what each panel is
fig_tag = 'Fig_Main_Roadmap';
out_axes = struct('canvas', cv, 'traces', ax_tr, 'concepts', A.axes);
caption = ['The conceptual roadmap of the paper, two rows of two panels, no eigenvalue plot. (A) Fixed structural ' ...
    'connectivity alone is fragile: three diagrams of a recurrent E/I network (E red, I blue; line width says how ' ...
    'strong the connections of each type are) beside the simulated activity of the unadapted network in that regime; ' ...
    'the weak network is kicked by a brief input pulse to every neuron (triangle) and its activity fades back to rest. ' ...
    '(B) Local adaptation adds a dynamic layer of effective connectivity, M = W D: a strongly driven E neuron with ' ...
    'its two local negative-feedback loops, postsynaptic SFA and presynaptic STD; the structural weight W of its ' ...
    'outgoing connections (gray band) is fixed, the effective weight (red core) is smaller. (C) The two cellular ' ...
    'gain changes: increasing SFA shifts the firing-rate curve to the right, increasing STD scales the synaptic output ' ...
    'down. (D) The three predictions the paper tests.'];
parts = { ...
    'Panel A', panel_A_text(C, X, cfg, y_lim, nE, nI, K, kick_row, sel{kick_row}); ...
    'Panel B', sprintf(['A diagram (draw_neuron_adaptation_schematic), not data. Gray band: the structural weight W of ' ...
        'each outgoing connection, unchanged by adaptation. Red core: the effective weight, drawn at %.2g of the band''s ' ...
        'width (a drawing choice, not a number from the model). Orange loop ending in a bar: spike-frequency ' ...
        'adaptation, which subtracts from the neuron''s own input. Teal loop ending in a bar: short-term synaptic ' ...
        'depression at the terminal, which multiplies the neuron''s output on its outgoing connections. M = W D with D ' ...
        'the diagonal matrix of the presynaptic neurons'' gains.'], cfg.effective); ...
    'Panel C', sprintf(['The response curves of draw_adaptation_concepts (option discs false: the eigenvalue discs of ' ...
        'the earlier Figure 1 are not drawn), with the arrows Increasing SFA and Increasing STD. Five levels each: SFA ' ...
        'black to orange, the firing rate r = phi(x - shift) against the dendritic potential, the curve shifted right; ' ...
        'STD black to teal, the synaptic output B phi(x), the curve scaled down. Illustrative frozen ' ...
        'levels, %s %s'], A.frozen_note, A.std_note); ...
    'Panel D', sprintf(['Icons drawn by hand as symbols, not data: a ball resting in a wide bowl (%s; %s), an input ' ...
        'pulse and a response with a slow tail (%s; %s), bursts that stop under a stimulation bar (%s; %s).'], ...
        cfg.predictions{1, :}, cfg.predictions{2, :}, cfg.predictions{3, :})};
out = composite_save(fig, cfg, out_dir, fig_tag, fig_tag, caption, parts, {C.file});
out.axes = out_axes;
out.regimes = X;
out.kicked = K;
out.kick_row = kick_row;
out.y_lim = y_lim;
out.networks = nets;
out.neuron = nb;
out.concepts = A;
end

%% ------------------------------------------------------------------------
function draw_icon(cv, k, box, accent, st)
% The icon of prediction k in box [x y w h] (inches, on the canvas axes).
% Symbols, not data.
x0 = box(1); y0 = box(2); w = box(3); h = box(4);
dark = [0.25 0.25 0.25];
switch k
    case 1
        % robustness: a ball at rest in a wide bowl
        u = linspace(-1, 1, 81);
        plot(cv, x0 + w / 2 + (w / 2) * u, y0 + 0.02 + (h - 0.04) * abs(u) .^ 2.6, '-', 'Color', dark, ...
            'LineWidth', st.line_lw, 'Tag', 'D_icon');
        th = linspace(0, 2 * pi, 49); r = 0.1;
        patch(cv, 'XData', x0 + w / 2 + r * cos(th), 'YData', y0 + 0.02 + r + 0.035 + r * sin(th), ...
            'FaceColor', accent, 'EdgeColor', 'none', 'Tag', 'D_icon');
    case 2
        % responsiveness and memory: a brief input, a response with a slow tail
        t = linspace(0, 1, 200);
        on = t >= 0.12 & t < 0.3;
        plot(cv, x0 + w * t, y0 + 0.74 * h + 0.24 * h * on, '-', 'Color', dark, 'LineWidth', 1.5, 'Tag', 'D_icon');
        rise = 1 - exp(-(t - 0.12) / 0.04);
        peak = 1 - exp(-(0.3 - 0.12) / 0.04);
        resp = zeros(size(t));
        resp(on) = rise(on);
        late = t >= 0.3;
        resp(late) = peak * (0.45 * exp(-(t(late) - 0.3) / 0.06) + 0.55 * exp(-(t(late) - 0.3) / 0.9));
        plot(cv, x0 + w * t, y0 + 0.03 + 0.58 * h * resp, '-', 'Color', accent, 'LineWidth', st.line_lw, 'Tag', 'D_icon');
    case 3
        % paradoxical stimulation: bursts that stop under a stimulation bar
        t = linspace(0, 1, 600);
        burst = max(0, sin(2 * pi * 4.5 * t)) .^ 6 .* (t < 0.5);
        calm = 0.06 * sin(2 * pi * 9 * t) .* (t >= 0.5);
        plot(cv, x0 + w * t, y0 + 0.05 + 0.6 * h * burst + 0.6 * h * (0.08 + calm), '-', 'Color', st.E_color, ...
            'LineWidth', 1.5, 'Tag', 'D_icon');
        plot(cv, x0 + w * [0.5 1], y0 + h * [0.86 0.86], '-', 'Color', dark, 'LineWidth', 4, 'Tag', 'D_icon');
end
end

function s = panel_A_text(C, X, cfg, y_lim, nE, nI, K, kick_row, sel)
% Where every trace of panel A comes from, and what the kick of the weak row is.
lle_unkicked = C.examples(strcmp({C.examples.key}, K.key)).LLE;
s = sprintf(['Source: `%s` (stage concept_examples), preset `%s`, condition `%s` (no adaptation), the preset''s noise, ' ...
    'from the class''s initial state. Each row: the dendritic potential x_i of the first %d E (reds) and %d I (blues) ' ...
    'saved neurons, t in [%g, %g] s, y ranges per row %s (one range for the rows whose traces fit within 1.5 times the median span, a range of its own for a row that does not); bars: %g s, and at the right of every row %g units of x_i. ' ...
    'Simulated by the stage; nothing is drawn by hand and nothing is simulated in the figure function. The network ' ...
    'diagrams are drawings (draw_network_schematic): the line widths of the E and I connections, in points, are a ' ...
    'drawing choice that says weak, strong, and E stronger than I.\n\n'], C.file, C.settings.preset_name, ...
    C.settings.condition, nE, nI, cfg.t_window, mat2str(y_lim, 3), cfg.scale_bar_s, cfg.scale_bar_x);
s = [s, sprintf(['| Row | Label | Example (key) | Network | Level of chaos | Seed | n | lambda_1 (s^-1) | Mean rate E | ' ...
    'Mean rate I | At the floor | At the ceiling | SD of x | Diagram widths E, I (pt) |\n'])];
s = [s, sprintf('|---|---|---|---|---|---|---|---|---|---|---|---|---|---|\n')];
for k = 1:numel(X)
    x = X(k);
    s = [s, sprintf('| %d | %s | %s | `%s` (%s) | %g | [%d %d] | %d | %+.2f | %.3f | %.3f | %.2f | %.2f | %.3f | %g, %g |\n', ...
        k, cfg.regime_labels{k}, x.key, x.name, strrep(x.label, '\times', 'x'), x.level_of_chaos, x.seed, x.n, x.LLE, ...
        x.mean_rate_E, x.mean_rate_I, x.frac_floor, x.frac_ceiling, x.x_sd, cfg.regime_widths(k, :))]; %#ok<AGROW>
end
s = [s, sprintf(['\nMean rates, the fractions of neuron-samples at the floor or the ceiling and the SD of x (per neuron ' ...
    'over time, averaged) are over the second half of the stage''s run; lambda_1 is the class''s Benettin estimate ' ...
    'over [%g, %g] s.'], X(1).lya_interval)];
% The kick of the weak row
k = K.kick;
s_ = sel;                                     % the weak row's drawn samples and neurons
tt = K.t(s_.in_w);
v = K.x_trace([s_.iE; s_.iI], s_.in_w);
before = tt < k.t_on;
rest = mean(v(:, before), 2);
if ~any(before); rest = mean(v(:, tt >= tt(end) - 1), 2); end
dev = max(abs(v - rest), [], 1);              % the largest excursion from rest over the drawn neurons, per sample
[peak, ip] = max(dev);
tail = tt >= tt(end) - 1;
back = find(dev > 0.1 * peak, 1, 'last');
if k.fraction >= 1
    who = sprintf('every neuron (%d E, %d I)', k.n_E, k.n_I);
else
    who = sprintf('%d of the E and %d of the I neurons (a random %.3g of each type, stream %d; %d of the %d drawn traces)', ...
        k.n_E, k.n_I, k.fraction, k.seed, nnz(K.trace_kicked([s_.iE; s_.iI])), numel(s_.iE) + numel(s_.iI));
end
s = [s, sprintf(['\n\n**The kick (row %d, %s).** Tom, 2026-12-01: "fig 1 should have a kick and then a fade". The row is ' ...
    'the stage''s kicked run of the example `%s`: the same network, seeds [%d %d], initial state and noise as the ' ...
    'example''s own run (the two are equal to the bit before the pulse), with one input pulse added: %+g (units of the ' ...
    'input u, the units of x_i) to %s for %g s, from t = %g s (the triangle, "%s"). x_i rises with the membrane time ' ...
    'constant tau_d and is %.3g from rest at its largest over the drawn neurons (t = %.3g s); ' ...
    'after the pulse the activity fades: the last sample more than a tenth of the peak from rest is at t = %.3g s, ' ...
    '%.2g s after the pulse ended, and over the last second drawn the largest distance from rest is %.2g (the noise ' ...
    'about the fixed point). lambda_1 of the kicked run, estimated after the pulse, is %+.2f s^-1 (the example without ' ...
    'the kick: %+.2f s^-1), a time constant of %.2g s. The summaries of row %d in the table are of the kicked run, over ' ...
    'the second half of the run, after the pulse.'], ...
    kick_row, cfg.regime_labels{kick_row}, K.key, K.seed, k.amplitude, who, k.duration, k.t_on, cfg.kick_label, peak, ...
    tt(ip), tt(back), tt(back) - (k.t_on + k.duration), max(dev(tail)), K.LLE, lle_unkicked, ...
    -1 / K.LLE, kick_row)];
end
