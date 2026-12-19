function out = fig_outlier_plane(cfg)
% FIG_OUTLIER_PLANE Frozen-gain spectra in the complex plane, networks by conditions, with the neurons on the response curve.
%
%   out = FIG_OUTLIER_PLANE('run_dir', d)
%   out = FIG_OUTLIER_PLANE('run_dir', d, 'seed', [1 2], 'outlier_factor', 1.05)
%
% Draws what the opt-in stage outlier_spectra saved (FD-040), through
% outlier_fig_data. Reads one run directory, or the index file given as
% data_file; errors when neither holds the stage; simulates nothing.
% FD-036 (Tom, 2026-11-20, on the exploration's
% outliers_complex_plane_v3_alt: "looks awesome ... should go in the paper,
% or at least the supplement").
%
% ROWS are the networks (cfg.networks; the reference and E-to-E x 1.5).
% COLUMNS: first THE LINEAR NETWORK of the row's weights (cfg.linear; Plan
% 4, FD-059), then the conditions.
%
% THE LINEAR COLUMN, "Linear (f(x) = x)": the eigenvalues of the Jacobian
% of the network with no adaptation, no depression and unit slope,
% (-I + W)/tau_d, in 1/s, from the weights' spectrum the stage saved with
% every run (no state enters: one spectrum per network and seed). Solid
% gray circle: the theoretical bulk, radius R_W/tau_d about -1/tau_d. Dots
% left of the imaginary axis gray, right of it black (they would grow), an
% outlier clear of the bulk larger and green, as in Figure 1. It replaces
% the open diamonds the other columns carried until Plan 4 (the rightmost
% eigenvalue with every gain set to the rms gain): what the weights alone
% do is now shown as the spectrum of the weights. THE COLUMN HAS ITS OWN
% WINDOW AND SCALE: its bulk is about three times as wide as the frozen-gain
% ones (the gains there are well below 1), and a structural outlier is far
% out, shown beyond a BREAK in the real axis in the rows that have one (the
% room of the far segment is kept, empty, in the other rows, so the rows
% share one scale). One unit of Re is as long as one of Im there too. No
% inset: a linear unit has no operating point.
%
% THE CONDITION COLUMNS. Each panel overlays the calibration states of ONE
% seed (cfg.seed; the first seed of the index by default):
%   dots      every eigenvalue of the frozen-gain effective connectivity
%             M = W D at each state, as a rate (lambda - 1)/tau_d in 1/s,
%             pale and translucent, in the condition's color
%   marked    an eigenvalue farther from the center -1/tau_d than
%             outlier_factor (1.03) times the theoretical radius OF ITS OWN
%             STATE: opaque, a little larger, same color, no edge. (The
%             exploration judged against the drawn circle, the median
%             radius, which counted eigenvalues of the states with a
%             smaller bulk as inside and of those with a larger one as
%             outliers: 15.7 against 5.8 per state for single-timescale
%             adaptation in the reference network. Lead's decision.)
%   solid gray circle   the theoretical bulk: radius R_eff/tau_d from the
%             gains, the MEDIAN over the drawn states, no finite-size factor
%   thin dashed circle  that radius times the run's kappa: how far the
%             rightmost eigenvalue of a structureless matrix with the same
%             gains reaches (95th percentile of the null draws).
%             dashed_circle = false leaves it out (main Figure 5; Tom,
%             2026-11-22); the window is still sized from that radius.
%   No ringed markers for the rightmost eigenvalue (Tom, 2026-11-20), and
%   no mark for where the mode would be with equal gains (Plan 4: the linear
%   column shows what the weights alone do).
%
% AXES of the condition columns (complex_plane_axes;
% docs/Figure_style_guide.md): through the origin, 1:1, IDENTICAL in every
% condition panel, ticks only outside the largest dashed circle. The
% imaginary axis is the stability boundary. The window is fitted once to
% the drawn panels (or given: re_lim, im_lim): `margin` bulk radii around
% the center, widened on the right to the rightmost eigenvalue. NO BREAK in
% the real axis (until Plan 4 the diamonds needed one); far_lim still
% draws one when it is given. There is no break on the left (lead's
% decision): eigenvalues left of the window (with E-to-E x 1.5 and
% adaptation, one real eigenvalue per state) are not drawn; the table counts
% them, over every seed, and the caption paragraph names them.
%
% SIZE: the figure is manuscript_style canvas_w wide (or fig_w, which a
% composite sets to its block), laid out for that width, never a wider
% layout shrunk. Ticks whose labels would run together at this width are
% left out from the left (the sidecar names them).
%
% THE INSET, at the lower right corner of each condition panel (inset =
% false leaves it out): its top right corner at the panel's right edge,
% inset_height radii above the panel's bottom edge; it is inset_box inches
% large and hangs down and left from that corner, nearly all of it below
% the panel since Plan 4: the window has no far segment any more whose
% empty lower right held it, so the bulk fills the panel (Tom, 2026-11-22: "bigger";
% the rows are spaced for it: inset_clear inches from an inset's bottom to
% the top of the row below, 0.08 by default). The
% firing-rate nonlinearity, the piecewise sigmoid centered on 0, and one
% dot per neuron per drawn state at the neuron's operating point, from the
% stage's saved states (nothing is re-simulated). Horizontal: u, the
% argument of the nonlinearity relative to the neuron's own setpoint.
% Vertical: the rate plus a one-sided random offset, excitatory neurons
% from the curve UP and inhibitory ones from the curve DOWN (inset_jitter),
% in the manuscript's one E and one I color (manuscript_style E_color,
% I_color; until 2026-11-22 the dark rose and teal of
% excitatory_colormap(1) / inhibitory_colormap(1)). Neurons beyond |u| = inset_u_lim are drawn in a
% short strip past a gap in the floor or ceiling line: "further out", not
% how far. The only text on it: the letters E and I (inset_marks), each in
% its cell-type color on its side of the curve, at tick_fs (11 pt while the
% insets were small); inset_mark_pull (0 by default; 0.3 in Figure 5)
% moves each letter toward the curve by that share of its white gap.
%
% Text on the figure: the condition names above the columns, in their
% colors, the network names beside the rows, the axis names and ticks.
% The Re name is above the real axis at its right end in the bottom row
% (below it is the inset).
% Fig_Outlier_Plane_table.md has a caption paragraph and, per panel, as
% the median and range over ALL seeds of the index: the radius, kappa, the
% detachment, the marked eigenvalues per state (all, right of
% the center, right of zero) with the null's count, the eigenvalues left
% of the window, and the fractions of E and I neurons on the sloped part,
% the floor and the ceiling.
%
% See also: outlier_fig_data, complex_plane_axes, fig_outlier_dose,
%           fig_outlier_slow_variables, fig_outlier_dwell, ospec_load_run

arguments
    cfg.verbose     (1,:) char    = 'minimal'
    cfg.data_file   (1,:) char    = ''    % the stage's ospec_index.mat, instead of run_dir
    cfg.out_dir     (1,:) char    = ''
    cfg.save        (1,1) logical = true
    cfg.images      (1,1) logical = true    % false with save: write the _table.md only (the composite figures)
    cfg.visible     (1,1) logical = true
    cfg.run_dir     (1,:) char    = ''
    cfg.preset_name (1,:) char    = ''    % unused; the preset is recorded in the stage's files
    cfg.networks                  = {'reference', 'EEx1p5'}
    cfg.conditions                = {}    % names to draw, in order; empty = all the stage ran
    cfg.seed double               = []    % the seed drawn; [] = the first of the index
    cfg.outlier_factor (1,1) double {mustBePositive} = 1.03
    cfg.re_lim double             = []    % [lo hi] 1/s; [] = fitted to the drawn panels
    cfg.im_lim double             = []
    cfg.far_lim double            = []    % [f1 f2] beyond a break in the condition columns; [] = no break
    cfg.linear (1,1) logical      = true  % the leftmost column: the linear network of the row's weights
    cfg.lin_title (1,:) char      = 'Linear (f(x) = x)'
    cfg.lin_margin (1,1) double {mustBePositive} = 1.15   % the linear column's window, in its largest bulk radii from the center
    cfg.lin_far_width double      = []    % width of its far segment, 1/s; [] = 0.6 of its largest bulk radius
    cfg.lin_dot_size (1,1) double = 6
    cfg.lin_outlier_size (1,1) double = 36
    cfg.lin_left_gray (1,1) double {mustBeGreaterThanOrEqual(cfg.lin_left_gray, 0), mustBeLessThanOrEqual(cfg.lin_left_gray, 1)} = 0.62   % gray level of its dots left of the boundary
    cfg.lin_outlier_color (1,3) double = [0 0.6 0]   % its outlier far to the right (Figure 1's green)
    cfg.margin (1,1) double {mustBePositive} = 1.2     % the fitted window, in largest dashed radii from the center
    cfg.tick_step double          = []
    cfg.dot_size (1,1) double     = 5
    cfg.dot_alpha (1,1) double    = 0.25
    cfg.outlier_size (1,1) double = 10
    cfg.inset (1,1) logical       = true
    cfg.inset_u_lim (1,1) double {mustBePositive} = 1.5
    cfg.inset_jitter (1,1) double = 0.12
    cfg.inset_size (1,1) double   = 1.5
    cfg.inset_alpha (1,1) double  = 0.2
    cfg.inset_seed (1,1) double   = 1
    cfg.inset_height (1,1) double {mustBePositive} = 0.06  % the inset's TOP, in largest dashed radii above the panel's bottom edge (0.62 while a far segment kept the lower right of the panel empty)
    cfg.inset_box (1,2) double {mustBePositive} = [1.2 0.97] % the inset's [width height], inches, hanging from its top right corner ([1.3 1.05] with three columns)
    cfg.inset_marks (1,1) logical = true    % the letters E and I on the inset
    cfg.inset_mark_fs double = []           % [] = manuscript_style tick_fs
    cfg.inset_mark_pull (1,1) double {mustBeNonnegative, mustBeLessThan(cfg.inset_mark_pull, 1)} = 0   % share of the white gap between each letter and the curve taken out (0: as placed)
    cfg.inset_clear (1,1) double {mustBeNonnegative} = 0.08   % inches from an inset's bottom to the top of the row below
    cfg.dashed_circle (1,1) logical = true  % the thin dashed circle (kappa times the bulk radius); false leaves it out
    cfg.fig_w double = []                   % inches; [] = manuscript_style canvas_w (a composite passes its block's width)
end

setup_paths();
out_dir = default_out_dir(cfg.out_dir, mfilename('fullpath'));
F = outlier_fig_data(cfg, 'fig_outlier_plane', 'plane', 'networks', cfg.networks);
st = F.st;
[n_net, n_cond, n_seed] = size(F.D);
f = cfg.outlier_factor;
gray = [0.55 0.55 0.55];

%% What each panel draws (the drawn seed), in rates
P = cell(n_net, n_cond);
for w = 1:n_net
    for c = 1:n_cond
        d = F.D{w, c, F.i_seed};
        if isempty(d); continue; end
        p = struct('d', d, 'center', d.center, 'rad', median(d.rad), 'rad_cal', d.kappa * median(d.rad), ...
            'is_out', abs(d.z - d.center) > f .* d.rad);
        P{w, c} = p;
    end
end
% The linear network of each row: the weights are the same in every
% condition of a network and seed, so the first condition that ran has them.
L = cell(n_net, 1);
if cfg.linear
    for w = 1:n_net
        c = find(~cellfun(@isempty, P(w, :)), 1);
        if isempty(c); continue; end
        d = P{w, c}.d;
        L{w} = struct('z', d.z_lin, 'rad', d.rad_lin, 'center', d.center);
    end
end
drawn = [P{~cellfun(@isempty, P)}];
if isempty(drawn)
    error('fig_outlier_plane:NoSeed', 'No finished run of seed [%d %d] among the panels.', F.seeds(F.i_seed, 1), F.seeds(F.i_seed, 2));
end
if any(abs([drawn.center] - drawn(1).center) > 1e-12)
    error('fig_outlier_plane:Centers', 'The runs have different tau_d; one window does not fit them.');
end
c0 = drawn(1).center;
rad_max = max([drawn.rad_cal]);

%% One window for every panel
W = fit_window(cfg, drawn, c0, rad_max);
axes_args = {'re_lim', W.re_lim, 'im_lim', W.im_lim, 'far_lim', W.far_lim, 'bulk_center', c0, 'bulk_radius', rad_max, ...
    'tick_step', W.tick_step, 'font_size', st.tick_fs, 'line_width', st.axis_lw};
if ~isempty(W.far_lim); axes_args = [axes_args, {'gap', W.gap}]; end
g = complex_plane_axes([], axes_args{:});

%% Panels placed by hand (inches): identical sizes, 1:1
% The width is the common canvas (manuscript_style canvas_w) or the block a
% composite gives it, so the figure is drawn at the size it is printed.
fig_w = cfg.fig_w; if isempty(fig_w); fig_w = st.canvas_w; end
if isempty(cfg.inset_mark_fs); cfg.inset_mark_fs = st.tick_fs; end
left = 0.5; right = 0.05; col_gap = 0.22; bottom = 0.08;
n_lin = double(cfg.linear && any(~cellfun(@isempty, L)));   % 1: the linear column is drawn, left of the conditions
n_col = n_cond + n_lin;
pw = (fig_w - left - right - (n_col - 1) * col_gap) / n_col;
ph = pw * diff(g.y_lim) / diff(g.x_lim);
pt_in = 1 / 72;
% The linear column's own window, for a panel of this shape.
G = [];
if n_lin; G = linear_window(cfg, L, ph / pw, st.tick_fs, st.axis_lw, pw); end
% A tick whose label a dot of ANY condition panel would lie on is left out
% of every condition panel (they share their ticks); the sidecar names it.
% The real-axis tick labels are where complex_plane_axes puts them, 1.5
% tick lengths under the axis (until Plan 4 they were lowered to clear a
% diamond on the axis).
re_label_y = -1.5 * 0.018 * diff(g.y_lim);
[hidden_re, hidden_im] = covered_ticks(g, P, cfg, st.tick_fs, diff(g.x_lim) / pw, re_label_y);
% Of the real-axis ticks left, the labels must not run into each other at
% this width (a far segment beyond a break held 30, 35 and 40 within half
% an inch): from the left, a tick is kept when its label clears the last
% one kept. The sidecar names those left out.
[keep_re, thinned_re] = spaced_ticks(g, setdiff(g.re_ticks, hidden_re), st.tick_fs, pw / diff(g.x_lim));
if ~isempty(thinned_re) || ~isempty(hidden_re)
    axes_args = [axes_args, {'re_ticks', keep_re}];
    g = complex_plane_axes([], axes_args{:});
end
g.thinned_re_ticks = thinned_re;
% Above the panels: the condition titles, raised clear of the top tick label.
% A title longer than a short phrase goes on two lines, its last word on the
% second, as at this width in most figures ("Multiple-timescale
% adaptation" ran to the canvas edge; Plan 3 fix X8). The strip above the
% panels grows by the extra line; the rows of the planes keep their gap.
titles = cell(1, n_cond);
for c = 1:n_cond
    t = F.titles{c}; k = find(t == ' ', 1, 'last');
    if ~isempty(k) && numel(t) > 16; t = {t(1:k - 1), t(k + 1:end)}; end
    titles{c} = t;
end
if n_lin; titles = [{cfg.lin_title}, titles]; end
title_colors = [repmat({[0 0 0]}, 1, n_lin), F.colors];
n_title_lines = max(cellfun(@(t) numel(cellstr(t)), titles));
top_m = 0.5 * st.tick_fs * pt_in + 0.06 + 1.25 * n_title_lines * st.title_fs * pt_in;
% The inset hangs from its top right corner (inset_height radii above the
% panel's bottom edge, at its right edge) and may reach below the panel; the
% space under each row is what it needs.
drop = 0;
if cfg.inset; drop = max(0, cfg.inset_box(2) - cfg.inset_height * rad_max * pw / diff(g.x_lim)); end
row_gap = max(0.3, drop + cfg.inset_clear);
bottom = max(bottom, drop + 0.04);
g.re_ticks = setdiff(g.re_ticks, hidden_re); g.im_ticks = setdiff(g.im_ticks, hidden_im);
g.hidden_re_ticks = hidden_re; g.hidden_im_ticks = hidden_im;
fig_h = top_m + n_net * ph + (n_net - 1) * row_gap + bottom;
vis = 'on'; if ~cfg.visible; vis = 'off'; end
fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 fig_w fig_h], 'Visible', vis);
ei_col = [st.E_color; st.I_color];                % the manuscript's one E and one I color
rs = RandStream('mt19937ar', 'Seed', cfg.inset_seed);   % private: the jitter does not touch the global stream
th = linspace(0, 2 * pi, 361);
n_not_drawn = zeros(n_net, n_cond); n_marked_drawn = zeros(n_net, n_cond);
% THE AXIS NAMES ONCE, on the first panel (as Figure 1): with the linear
% column, Re is written in its top panel, under the tick labels at the
% right edge of the panel, where the room of the far segment is empty or
% holds one dot on the axis; no condition panel has room for it (until Plan
% 4 it sat above the real axis in the bottom row, over the far segment
% beyond the break; in the window without a break the bulk is there, and
% below the axis too). Without the linear column: under the tick labels of
% the bottom row (complex_plane_axes' 'below').
RE_NAME = {'', 'Re (s^{-1})'};
if n_lin; RE_NAME{2} = ''; end
lin_drawn = repmat(struct('n_left', 0, 'n_right', 0, 'n_outlier', 0, 'n_not_drawn', 0), n_net, 1);
for w = 1:n_net
    y_row = bottom + (n_net - w) * (ph + row_gap);
    if n_lin
        % The linear network of this row's weights, on its own window.
        ax = axes(fig, 'Units', 'inches', 'Position', [left, y_row, pw, ph], 'Tag', 'fig_outlier_plane_linear');
        [lin_drawn(w), cl] = draw_linear(ax, G, w, L{w}, cfg, gray, th, '');
        if w == 1
            text(ax, cl.x_lim(2), -1.5 * 0.018 * diff(cl.y_lim), {' ', 'Re (s^{-1})'}, 'HorizontalAlignment', 'right', ...
                'VerticalAlignment', 'top', 'FontSize', st.tick_fs, 'Interpreter', 'tex', 'Tag', 'complex_plane_axes', ...
                'HandleVisibility', 'off', 'Clipping', 'off');
            title(ax, titles{1}, 'FontSize', st.title_fs, 'FontWeight', 'normal', 'Color', title_colors{1}, ...
                'Units', 'data', 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'center', 'Interpreter', 'none', ...
                'Position', [mean(cl.x_lim), cl.y_lim(2) + (0.5 * st.tick_fs * pt_in + 0.06) * diff(cl.x_lim) / pw, 0]);
        end
        set(ax.YLabel, 'String', F.net_labels{w}, 'FontSize', st.label_fs, 'Visible', 'on', 'Color', 'k');
    end
    for c = 1:n_cond
        k_col = c + n_lin;                              % the column on the page
        ax = axes(fig, 'Units', 'inches', 'Position', [left + (k_col - 1) * (pw + col_gap), y_row, pw, ph]);
        names = {'re_label', RE_NAME{1 + (w == n_net)}, 'im_label', ''};   % the names once per row and per column
        if k_col == 1; names{4} = 'Im (s^{-1})'; end
        cp = complex_plane_axes(ax, axes_args{:}, names{:});
        remove_ticks(cp, hidden_re, hidden_im);
        p = P{w, c};
        if ~isempty(p)
            col = F.colors{c};
            if cfg.dashed_circle
                plot(ax, cp.x(p.center + p.rad_cal * cos(th)), p.rad_cal * sin(th), '--', 'Color', [0.72 0.72 0.72], 'LineWidth', 0.75);
            end
            plot(ax, cp.x(p.center + p.rad * cos(th)), p.rad * sin(th), '-', 'Color', gray, 'LineWidth', 1.5);
            z = p.d.z(:); is_out = p.is_out(:);
            shown = real(z) >= g.re_lim(1) & real(z) <= last_re(g) & abs(imag(z)) <= g.y_lim(2);
            n_not_drawn(w, c) = nnz(~shown);
            n_marked_drawn(w, c) = nnz(shown & is_out);
            zs = z(shown & ~is_out); zo = z(shown & is_out);
            scatter(ax, cp.x(real(zs)), imag(zs), cfg.dot_size, col, 'filled', 'MarkerFaceAlpha', cfg.dot_alpha, 'MarkerEdgeColor', 'none');
            scatter(ax, cp.x(real(zo)), imag(zo), cfg.outlier_size, col, 'filled', 'MarkerFaceAlpha', 1, 'MarkerEdgeColor', 'none');
        end
        set(ax, 'XLim', cp.x_lim, 'YLim', cp.y_lim);    % plotting must not have moved them
        if cfg.inset && ~isempty(p)
            per = ax.Position(3) / diff(cp.x_lim);      % inches per unit (1:1, so the same for Im)
            % The top right corner where it always was; the box grows down and left.
            top = ax.Position(2) + cfg.inset_height * rad_max * per;
            rect = [ax.Position(1) + ax.Position(3) - cfg.inset_box(1), top - cfg.inset_box(2), cfg.inset_box];
            draw_inset(fig, rect, p.d, ei_col, rs, cfg, st.axis_lw);
        end
        if w == 1
            % Raised above the top tick label of the imaginary axis.
            title(ax, titles{k_col}, 'FontSize', st.title_fs, 'FontWeight', 'normal', 'Color', title_colors{k_col}, ...
                'Units', 'data', 'VerticalAlignment', 'bottom', 'HorizontalAlignment', 'center', ...
                'Position', [mean(cp.x_lim), cp.y_lim(2) + (0.5 * st.tick_fs * pt_in + 0.06) * diff(cp.x_lim) / pw, 0]);
        end
        if k_col == 1
            set(ax.YLabel, 'String', F.net_labels{w}, 'FontSize', st.label_fs, 'Visible', 'on', 'Color', 'k');
        end
    end
end

%% The numbers, per panel over every seed
S = cell(n_net, n_cond);
for w = 1:n_net
    for c = 1:n_cond
        S{w, c} = panel_numbers(squeeze(F.D(w, c, :)), f, g.re_lim(1), cfg.inset_u_lim);
    end
end
% The linear network of each row, over every seed (one spectrum per seed).
SL = cell(n_net, 1);
for w = 1:n_net
    SL{w} = linear_numbers(squeeze(F.D(w, :, :)));
end

fig_tag = 'Fig_Outlier_Plane';
out = struct('figs', fig, 'files', {{}}, 'source', F.file, 'window', g, 'numbers', {S}, 'seed', F.seeds(F.i_seed, :), ...
    'linear_window', G, 'linear_numbers', {SL});
if cfg.save
    if cfg.images; save_figure_stable(out_dir, fig_tag, fig); end
    out.files = existing_outputs(out_dir, fig_tag);
    table_name = [fig_tag '_table.md'];
    fid = fopen(fullfile(out_dir, table_name), 'w');
    if fid > 0
        closer = onCleanup(@() fclose(fid));
        write_table(fid, fig_tag, F, P, S, g, cfg, rad_max, c0, n_not_drawn, n_marked_drawn, G, L, SL, lin_drawn);
        clear closer
        out.files{end + 1} = table_name;
    end
end
for w = 1:n_net
    for c = 1:n_cond
        if isempty(S{w, c}); continue; end
        vprintf(cfg.verbose, 'verbose', '%s | %s: marked per state %s (null %s), left of the window %s\n', ...
            F.networks{w}, F.cond_names{c}, mmm(S{w, c}.n_marked, '%.1f'), mmm(S{w, c}.n_marked_null, '%.1f'), ...
            mmm(S{w, c}.n_left, '%.2f'));
    end
end
if n_seed == 1
    vprintf(cfg.verbose, 'verbose', 'One seed in the index: the table''s ranges are that seed''s values.\n');
end
end

%% ------------------------------------------------------------------------
function W = fit_window(cfg, drawn, c0, rad_max)
% The window of every condition panel: given, or fitted to the drawn
% panels: `margin` largest bulk radii around the center, the right end at
% least a little right of zero and of the rightmost eigenvalue in view. No
% break unless far_lim is given. (Until Plan 4 the window was also widened
% to the equal-gain diamonds, with a break for the far ones, and to give
% the inset 1.1 radii of width right of the bulk; without the far segment
% the inset hangs from the panel's lower right corner instead.)
m = cfg.margin;
im_lim = [-m, m] * rad_max;
re_lim = [c0 - m * rad_max, max(c0 + m * rad_max, 0.1 * rad_max)];
if ~isempty(cfg.im_lim); im_lim = cfg.im_lim(:)'; end
if ~isempty(cfg.re_lim); re_lim = cfg.re_lim(:)'; end
far_lim = cfg.far_lim(:)';
pad = 0.08 * rad_max;
if isempty(cfg.re_lim)
    z = [];
    for k = 1:numel(drawn); z = [z; drawn(k).d.z(:)]; end %#ok<AGROW>
    z = z(abs(imag(z)) <= im_lim(2));
    re_lim(2) = max(re_lim(2), max(real(z)) + pad);
end
if ~isempty(far_lim) && far_lim(1) <= re_lim(2)
    error('fig_outlier_plane:Window', 'far_lim must begin right of the main window, which ends at %.3g 1/s.', re_lim(2));
end
W.gap = 0.16 * rad_max;
W.re_lim = re_lim; W.im_lim = im_lim; W.far_lim = far_lim;
W.tick_step = cfg.tick_step;
if isempty(W.tick_step); W.tick_step = nice_step(rad_max / 1.8); end
end

function G = linear_window(cfg, L, aspect, fs, lw, pw)
% The window of the linear column, one geometry for every row: lin_margin
% largest bulk radii about the center; eigenvalues a little outside the
% bulk widen it; an eigenvalue farther right (a structural outlier) gets a
% far segment beyond a break, placed per row about that row's outlier(s)
% and of one width, whose room every row keeps. The imaginary limits make
% the window the shape of the panel (aspect = height / width), so that one
% unit of Re is as long as one of Im and the panel is filled.
% Ticks, the fewest that give the scale: one pair on the imaginary axis
% just outside the bulk, one on the real axis right of the bulk, and one
% round value in a far segment (the main one gives way to it where their
% labels would meet).
have = find(~cellfun(@isempty, L))';
c0 = L{have(1)}.center;
rad = max(cellfun(@(l) l.rad, L(have)));
m = cfg.lin_margin;
pad = 0.08 * rad;
step = nice_step(rad / 1.8);
re_lim = [c0 - m * rad, max(c0 + m * rad, 0.1 * rad)];
re_tick = step * ceil((c0 + 1.02 * rad) / step);            % the first round value right of the bulk
re_lim(2) = max(re_lim(2), re_tick + pad);
near_hi = max(c0 + 1.6 * rad, re_lim(2));                   % farther right than this: beyond a break
z_far = cell(numel(L), 1);
for w = have
    zr = real(L{w}.z);
    if any(zr > re_lim(2) - pad & zr <= near_hi); re_lim(2) = max(zr(zr <= near_hi)) + pad; end
    z_far{w} = zr(zr > near_hi);
end
has_far = ~cellfun(@isempty, z_far);
far_w = cfg.lin_far_width; if isempty(far_w); far_w = 0.6 * rad; end
gap = 0.12 * rad;
% The imaginary half-height: the bulk with its margin and every eigenvalue
% in view, and no less than the panel's shape asks; when the eigenvalues
% ask for more, the real window grows on both sides to keep the shape.
z_all = cell2mat(cellfun(@(l) l.z(:), L(have), 'UniformOutput', false));
half = max(m * rad, 1.06 * max(abs(imag(z_all))));
x_span = diff(re_lim) + any(has_far) * (gap + far_w);
if 2 * half / aspect > x_span
    re_lim = re_lim + [-1 1] * (2 * half / aspect - x_span) / 2;
    near_hi = max(near_hi, re_lim(2));
else
    half = x_span * aspect / 2;
end
far = cell(numel(L), 1);
for w = find(has_far)'
    zr = z_far{w}(z_far{w} > near_hi);
    if isempty(zr); has_far(w) = false; continue; end
    span = [min(zr), max(zr)];
    if diff(span) > 0.8 * far_w
        error('fig_outlier_plane:LinearFarSpread', ['The linear network of row %d has eigenvalues from %.3g to %.3g 1/s ' ...
            'right of the window; the far segment is %.3g wide (lin_far_width).'], w, span(1), span(2), far_w);
    end
    f1 = max(re_lim(2) + 1e-6 * rad, mean(span) - far_w / 2);
    far{w} = [f1, f1 + far_w];
end
im_tick = step * ceil(1.15 * rad / step);                   % its label clear of the top of the circle
if im_tick > 0.95 * half; im_tick = step * ceil(1.02 * rad / step); end
if im_tick > 0.95 * half; im_tick = []; end
im_ticks = [-im_tick, im_tick];
in_per_unit = pw / (diff(re_lim) + any(has_far) * (gap + far_w));
label_w = @(t) 0.56 * fs / 72 * (numel(sprintf('%g', abs(t))) + (t < 0));
G = struct('re_lim', re_lim, 'im_lim', [-half, half], 'gap', gap, 'far_width', far_w, 'rad', rad, 'center', c0, ...
    'tick_step', step, 'im_ticks', im_ticks, 'in_per_unit', in_per_unit, 'has_far', has_far);
G.far = far; G.re_ticks = cell(numel(L), 1); G.args = cell(numel(L), 1); G.dropped_re_tick = nan(numel(L), 1);
base = {'re_lim', re_lim, 'im_lim', [-half, half], 'tick_step', step, 'im_ticks', im_ticks, 'font_size', fs, 'line_width', lw};
proto = far(find(has_far, 1));
for w = have
    ticks = re_tick;
    args = base;
    if has_far(w)
        tf = round(mean(far{w}) / 10) * 10;                 % a round value at the outlier
        if tf < far{w}(1) || tf > far{w}(2); tf = round(mean(far{w})); end
        x_far = re_lim(2) + gap + (tf - far{w}(1));
        if (x_far - re_tick) * in_per_unit < (label_w(re_tick) + label_w(tf)) / 2 + 0.1
            G.dropped_re_tick(w) = re_tick; ticks = [];     % the far value is the one labeled
        end
        ticks = [ticks, tf]; %#ok<AGROW>
        args = [args, {'far_lim', far{w}, 'gap', gap}]; %#ok<AGROW>
    elseif ~isempty(proto)
        args = [args, {'far_lim', proto{1}, 'gap', gap, 'draw_far', false}]; %#ok<AGROW>
    end
    G.re_ticks{w} = ticks;
    G.args{w} = [args, {'re_ticks', ticks}];
end
end

function [s, cp] = draw_linear(ax, G, w, l, cfg, gray, th, re_label)
% One panel of the linear column: the bulk circle, the eigenvalues left of
% the stability boundary gray and first, right of it black on top, an
% outlier clear of the bulk and right of it larger and green (Figure 1's
% rule and colors: fig_main1_concept_networks).
s = struct('n_left', 0, 'n_right', 0, 'n_outlier', 0, 'n_not_drawn', 0);
if isempty(l)
    cp = complex_plane_axes(ax, 're_lim', G.re_lim, 'im_lim', G.im_lim, 're_ticks', [], 'im_ticks', G.im_ticks, 're_label', '', 'im_label', '');
    return
end
cp = complex_plane_axes(ax, G.args{w}{:}, 're_label', re_label, 'im_label', 'Im (s^{-1})');
plot(ax, cp.x(l.center + l.rad * cos(th)), l.rad * sin(th), '-', 'Color', gray, 'LineWidth', 1.5);
z = l.z(:);
hi = G.re_lim(2); if G.has_far(w); hi = G.far{w}(2); end
shown = real(z) >= G.re_lim(1) & real(z) <= hi & abs(imag(z)) <= G.im_lim(2) & ~cp.in_break(real(z));
is_out = abs(z - l.center) > 1.2 * l.rad & real(z) > l.center + l.rad;
crossed = real(z) > 0;
sides = {~crossed, cfg.lin_left_gray * [1 1 1], 'linear_eig_left'; crossed, [0 0 0], 'linear_eig_right'};
for q = 1:2
    zs = z(shown & ~is_out & sides{q, 1});
    scatter(ax, cp.x(real(zs)), imag(zs), cfg.lin_dot_size, sides{q, 2}, 'filled', 'MarkerEdgeColor', 'none', 'Tag', sides{q, 3});
end
zo = z(shown & is_out);
scatter(ax, cp.x(real(zo)), imag(zo), cfg.lin_outlier_size, cfg.lin_outlier_color, 'filled', 'MarkerEdgeColor', 'none', ...
    'Tag', 'linear_eig_outlier');
set(ax, 'XLim', cp.x_lim, 'YLim', cp.y_lim);
s.n_left = nnz(shown & ~is_out & ~crossed); s.n_right = nnz(shown & ~is_out & crossed);
s.n_outlier = nnz(shown & is_out); s.n_not_drawn = nnz(~shown);
end

function s = linear_numbers(runs)
% The linear network of one row over every seed (runs: conditions by seeds;
% the weights are the same in every condition, so each seed's first run).
% One value per seed: the bulk radius, the rightmost real part, the number
% of eigenvalues right of zero, the outliers (Figure 1's rule against the
% seed's own radius) and the rightmost outlier.
s = [];
n_seed = size(runs, 2);
keep = false(1, n_seed);
v = struct('rad', nan(1, n_seed), 'rightmost', nan(1, n_seed), 'n_right', nan(1, n_seed), ...
    'n_outlier', nan(1, n_seed), 'outlier', nan(1, n_seed), 'seeds', zeros(n_seed, 2));
for k = 1:n_seed
    c = find(~cellfun(@isempty, runs(:, k)), 1);
    if isempty(c); continue; end
    d = runs{c, k}; keep(k) = true;
    z = d.z_lin;
    is_out = abs(z - d.center) > 1.2 * d.rad_lin & real(z) > d.center + d.rad_lin;
    v.rad(k) = d.rad_lin; v.rightmost(k) = max(real(z)); v.n_right(k) = nnz(real(z) > 0);
    v.n_outlier(k) = nnz(is_out); v.seeds(k, :) = d.seed;
    if any(is_out); v.outlier(k) = max(real(z(is_out))); end
end
if ~any(keep); return; end
s = v;
for name = {'rad', 'rightmost', 'n_right', 'n_outlier', 'outlier'}
    s.(name{1}) = v.(name{1})(keep);
end
s.seeds = v.seeds(keep, :);
end

function [keep, dropped] = spaced_ticks(g, ticks, fs, in_per_unit)
% Of the real-axis ticks given, those whose labels clear each other, kept
% from the left: a label is about 0.56 em per character wide and needs
% 0.1 in beside it.
keep = []; dropped = []; right_edge = -Inf;
for t = ticks(:)'
    w = 0.56 * fs / 72 * (numel(sprintf('%g', abs(t))) + (t < 0));
    xc = g.x(t) * in_per_unit;
    if xc - w / 2 >= right_edge + 0.1
        keep(end + 1) = t; right_edge = xc + w / 2; %#ok<AGROW>
    else
        dropped(end + 1) = t; %#ok<AGROW>
    end
end
end

function hi = last_re(g)
if isempty(g.far_lim); hi = g.re_lim(2); else; hi = g.far_lim(2); end
end

function draw_inset(fig, rect, d, ei_col, rs, cfg, lw)
% The nonlinearity with every neuron's operating point at every drawn
% state. Horizontal: u in [-L, L], then a gap, then a strip for the neurons
% beyond, on each side. E above the curve, I below it.
L = cfg.inset_u_lim; gap = 0.2 * L; strip = 0.4 * L; jit = cfg.inset_jitter;
u = d.u(:); r = d.rate(:);
ty = repmat(d.type, 1, size(d.u, 2)); ty = ty(:);
ax = axes(fig, 'Units', 'inches', 'Position', rect, 'Visible', 'off', 'Tag', 'fig_outlier_plane_inset');
hold(ax, 'on');
set(ax, 'XLim', [-1 1] * (L + gap + strip + 0.05), 'YLim', [-jit - 0.06, 1 + jit + 0.06], 'Clipping', 'off');
x = u;
lo = u < -L; hi = u > L;
x(lo) = -L - gap - strip * rs.rand(nnz(lo), 1);
x(hi) =  L + gap + strip * rs.rand(nnz(hi), 1);
y = r + jit * rs.rand(numel(r), 1) .* (3 - 2 * ty);     % type 1 (E) up, type 2 (I) down
order = rs.randperm(numel(x));                          % neither type is drawn on top of the other
scatter(ax, x(order), y(order), cfg.inset_size, ei_col(ty(order), :), 'filled', ...
    'MarkerFaceAlpha', cfg.inset_alpha, 'MarkerEdgeColor', 'none');
uu = linspace(-L, L, 400);
plot(ax, uu, SRNNCellTypePairs.piecewiseSigmoid(uu, d.S_a, 0), 'k-', 'LineWidth', 0.75 * lw);
plot(ax, [-L - gap - strip, -L - gap], [0 0], 'k-', 'LineWidth', 0.75 * lw);   % the floor, beyond the gap
plot(ax, [L + gap, L + gap + strip], [1 1], 'k-', 'LineWidth', 0.75 * lw);     % the ceiling, beyond the gap
if cfg.inset_marks
    % Which row of dots is which (Tom, 2026-11-21: the one text allowed on
    % the inset). "E" on the side of the curve its dots are jittered to
    % (above), "I" below, each in its cell-type color, in the two empty
    % corners of the inset.
    mark = {'FontSize', cfg.inset_mark_fs, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
        'Tag', 'fig_outlier_plane_inset_mark'};
    hE = text(ax, -0.7 * L, 0.5 + 2 * jit, 'E', 'Color', ei_col(1, :), mark{:});
    hI = text(ax,  0.7 * L, 0.5 - 2 * jit, 'I', 'Color', ei_col(2, :), mark{:});
    if cfg.inset_mark_pull > 0
        % Each letter moved toward the curve so that the white gap between
        % the letter's box and the nearest point of the drawn curve (sigmoid,
        % floor and ceiling) shrinks by inset_mark_pull, measured in inches
        % (Tom, 2026-11-23, Figure 5: "the red E and blue I can be closer to
        % the sigmoid by about 30%"). The letters move along the line to
        % that nearest point; the inset itself does not move.
        sl = linspace(0, 1, 60)';
        P = [uu(:), SRNNCellTypePairs.piecewiseSigmoid(uu(:), d.S_a, 0); ...
            -L - gap - strip * sl, zeros(60, 1); L + gap + strip * sl, ones(60, 1)];
        for h = [hE, hI]
            pull_mark(ax, h, P, rect, cfg.inset_mark_pull);
        end
    end
end
end

function pull_mark(ax, h, P, rect, pull)
% Moves the text h toward the polyline points P (data units) so that the gap
% from its box (Extent) to the nearest point shrinks by the share pull.
s = [rect(3) / diff(ax.XLim), rect(4) / diff(ax.YLim)];   % inches per data unit
e = h.Extent;
lo = e(1:2) .* s; hi = (e(1:2) + e(3:4)) .* s;            % the letter's box, inches
Q = P .* s;
B = min(max(Q, lo), hi);                                  % each curve point's nearest point of the box
[gap_in, k] = min(vecnorm(Q - B, 2, 2));
if gap_in <= 0; return; end
step = -pull * (B(k, :) - Q(k, :)) ./ s;                  % toward the curve, data units
h.Position(1:2) = h.Position(1:2) + step;
end

function s = panel_numbers(runs, f, re_left, u_lim)
% One value per seed of each number of a panel (rows of the table give
% their median and range). Counts are means per state.
runs = runs(~cellfun(@isempty, runs));
if isempty(runs); s = []; return; end
n = numel(runs);
fields = {'rad', 'kappa', 'detachment', 'n_marked', 'n_marked_right', 'n_marked_unstable', 'n_beyond', ...
    'n_marked_null', 'n_left', 'left_lo', 'left_hi', 'E_slope', 'E_floor', 'E_ceil', 'I_slope', 'I_floor', 'I_ceil', 'u_beyond'};
s = cell2struct(repmat({nan(1, n)}, numel(fields), 1), fields, 1);
s.seeds = zeros(n, 2);
for k = 1:n
    d = runs{k};
    s.seeds(k, :) = d.seed;
    dist = abs(d.z - d.center);
    out = dist > f .* d.rad;
    s.rad(k) = median(d.rad);
    s.kappa(k) = d.kappa;
    s.detachment(k) = d.ratio_theory_med;
    s.n_marked(k) = mean(sum(out, 1));
    s.n_marked_right(k) = mean(sum(out & real(d.z) > d.center, 1));
    s.n_marked_unstable(k) = mean(sum(out & real(d.z) > 0, 1));
    s.n_beyond(k) = mean(sum(dist > d.rad, 1));
    out_null = abs(d.z_null - d.center) > f .* reshape(d.rad, 1, 1, []);
    s.n_marked_null(k) = mean(sum(out_null, 1), 'all');
    is_left = real(d.z) < re_left;
    s.n_left(k) = mean(sum(is_left, 1));
    if any(is_left(:))
        s.left_lo(k) = min(real(d.z(is_left))); s.left_hi(k) = max(real(d.z(is_left)));
    end
    names = 'EI';
    for q = 1:2
        is = d.type == q;
        s.([names(q) '_slope'])(k) = mean(d.slope(is, :) > 0, 'all');
        s.([names(q) '_floor'])(k) = mean(d.slope(is, :) == 0 & d.rate(is, :) < 0.5, 'all');
        s.([names(q) '_ceil'])(k)  = mean(d.slope(is, :) == 0 & d.rate(is, :) >= 0.5, 'all');
    end
    s.u_beyond(k) = mean(abs(d.u) > u_lim, 'all');
end
end

function write_table(fid, fig_tag, F, P, S, g, cfg, rad_max, c0, n_not_drawn, n_marked_drawn, G, L, SL, lin_drawn)
f = cfg.outlier_factor;
[n_net, n_cond, n_seed] = size(F.D);
first = F.D{find(~cellfun(@isempty, F.D), 1)};
seed = F.seeds(F.i_seed, :);
if isempty(g.far_lim)
    break_txt = 'There is no break in the real axis of the condition panels.';
else
    break_txt = sprintf(['THE REAL AXIS OF THE CONDITION PANELS IS BROKEN: the stretch from %.3g to %.3g 1/s is left out (the gap, with a slanted ' ...
        'stroke on each side), and the segment to its right runs from %.3g to %.3g 1/s at the same scale; it is drawn in ' ...
        'every condition panel.'], g.re_lim(2), g.far_lim(1), g.far_lim);
end
% The eigenvalues left of the window, named: which panels have them, and where.
left_txt = {};
for w = 1:n_net
    for c = 1:n_cond
        s = S{w, c};
        if isempty(s) || ~any(s.n_left > 0); continue; end
        left_txt{end + 1} = sprintf('%s, %s: %s per state, real parts from %.3g to %.3g 1/s', F.networks{w}, ...
            F.cond_names{c}, mmm(s.n_left, '%.2g'), min(s.left_lo), max(s.left_hi)); %#ok<AGROW>
    end
end
if isempty(left_txt)
    left_txt = 'No eigenvalue of any seed lies left of the window.';
else
    left_txt = ['EIGENVALUES LEFT OF THE WINDOW ARE NOT DRAWN (there is no break on the left). Over all seeds: ' ...
        strjoin(left_txt, '; ') '.'];
end
% The circle kappa times the bulk radius: drawn dashed, or not drawn
% (dashed_circle = false) though it still sizes the window and the ticks.
calib = ['that radius times kappa, how far the rightmost eigenvalue of a structureless matrix with the same ' ...
    'entries and gains reaches (95th percentile of the null draws)'];
if cfg.dashed_circle
    dash_txt = ['THIN DASHED CIRCLE: ' calib '.'];
    dash_name = 'dashed circle';
else
    dash_txt = ['NO DASHED CIRCLE is drawn; the window and the ticks are still sized from the circle of ' calib '.'];
    dash_name = 'such circle';
end
fprintf(fid, '# %s\n\n', fig_tag);
if isempty(G)
    lin_cols = 'Columns: the conditions.';
else
    lin_cols = 'Columns: the linear network of the row''s weights, then the conditions.';
    far_rows = find(G.has_far)';
    if isempty(far_rows)
        lin_break = 'No eigenvalue lies far right of the bulk, so its real axis has no break.';
    else
        parts = arrayfun(@(w) sprintf('%s: the stretch from %.3g to %.3g 1/s is left out and the segment beyond it runs from %.3g to %.3g 1/s', ...
            F.networks{w}, G.re_lim(2), G.far{w}(1), G.far{w}), far_rows, 'UniformOutput', false);
        lin_break = sprintf(['ITS REAL AXIS IS BROKEN in the rows with an eigenvalue far right of the bulk (%s; the gap has a ' ...
            'slanted stroke on each side, the scale is the same on both sides); the other rows keep the room of that ' ...
            'segment empty, so that the rows share one scale.'], strjoin(parts, '; '));
    end
    ticks_txt = '';
    if any(~isnan(G.dropped_re_tick))
        ticks_txt = sprintf(' In a row with a break the real-axis tick at %g 1/s gives way to the one at the outlier.', ...
            G.dropped_re_tick(find(~isnan(G.dropped_re_tick), 1)));
    end
    fprintf(fid, ['FIRST COLUMN, "%s": the network with the row''s weights and a linear unit in place of the neuron (no ' ...
        'adaptation, no depression, slope 1 everywhere). Its Jacobian is (-I + W)/tau_d, so the dots are the eigenvalues ' ...
        'of the weight matrix W drawn as rates (lambda - 1)/tau_d in 1/s, one spectrum per network (no state enters), ' ...
        'network seed [%d %d]. SOLID GRAY CIRCLE: the theoretical bulk of W, centered on -1/tau_d = %.3g 1/s, radius ' ...
        'R_W/tau_d. GRAY DOTS: eigenvalues left of the imaginary axis; BLACK DOTS: right of it, directions that grow in ' ...
        'the linear network; LARGER GREEN DOT: an outlier, an eigenvalue farther from the center than 1.2 bulk radii and ' ...
        'right of the bulk. This column is what the weights alone do; the condition columns show what is left of it at ' ...
        'the states the network visits. THE COLUMN HAS ITS OWN WINDOW AND SCALE (the bulk of W is about three times as ' ...
        'wide as the frozen-gain ones): real axis [%.3g, %.3g] 1/s, imaginary axis [%.3g, %.3g] 1/s, one unit of Re as ' ...
        'long as one of Im; ticks at %s 1/s on the imaginary axis and, per row, at %s 1/s on the real axis.%s %s No ' ...
        'inset in this column: a linear unit has no operating point.\n\n'], cfg.lin_title, seed, c0, G.re_lim, G.im_lim, ...
        strjoin(compose('%g', G.im_ticks), ', '), ...
        strjoin(cellfun(@(t) strjoin([compose('%g', t), repmat({'none'}, 1, isempty(t))], ', '), G.re_ticks(~cellfun(@isempty, L)), 'UniformOutput', false), ' / '), ...
        ticks_txt, lin_break);
    fprintf(fid, ['The linear network per row, median over the %d seed(s) with [min, max]: the bulk radius R_W/tau_d, the ' ...
        'rightmost real part of its eigenvalues, the number of eigenvalues right of zero, the number of outliers and the ' ...
        'rightmost outlier; then, for the drawn seed, the dots in view (gray, black, green) and those not drawn.\n\n'], n_seed);
    fprintf(fid, ['| network | seeds | bulk radius (1/s) | rightmost Re (1/s) | right of zero | outliers | outlier Re (1/s) | ' ...
        'drawn: radius (1/s) | drawn: rightmost Re (1/s) | drawn: gray | drawn: black | drawn: green | not drawn |\n']);
    fprintf(fid, '|---|---|---|---|---|---|---|---|---|---|---|---|---|\n');
    for w = 1:n_net
        s = SL{w};
        if isempty(s) || isempty(L{w}); continue; end
        fprintf(fid, '| %s | %d | %s | %s | %s | %s | %s | %.4g | %.4g | %d | %d | %d | %d |\n', F.networks{w}, size(s.seeds, 1), ...
            mmm(s.rad, '%.3g'), mmm(s.rightmost, '%.4g'), mmm(s.n_right, '%.3g'), mmm(s.n_outlier, '%.3g'), mmm(s.outlier, '%.4g'), ...
            L{w}.rad, max(real(L{w}.z)), lin_drawn(w).n_left, lin_drawn(w).n_right, lin_drawn(w).n_outlier, lin_drawn(w).n_not_drawn);
    end
    fprintf(fid, '\n');
end
fprintf(fid, ['Rows: the networks (%s). %s THE CONDITION COLUMNS: each panel overlays the %d calibration states of one ' ...
    'run, network seed [%d %d] (%d neurons; the states are spread evenly over the measured window, %s). DOTS: every ' ...
    'eigenvalue of the frozen-gain effective connectivity (each neuron''s outgoing weights times its gain at that ' ...
    'state, slow variables held), drawn as a rate (lambda - 1)/tau_d in 1/s, so the imaginary axis is the stability ' ...
    'boundary. SOLID GRAY CIRCLE: the theoretical bulk, centered on -1/tau_d = %.3g 1/s, radius R_eff/tau_d predicted ' ...
    'from the gains, the median over the drawn states, with no finite-size factor. %s OPAQUE, LARGER DOTS: eigenvalues farther from the center than %.3g times the ' ...
    'theoretical radius of THEIR OWN state, in any direction (so a marked dot can lie inside the drawn median circle ' ...
    'and an unmarked one outside it). The rightmost eigenvalue of each state is not ringed, and nothing marks where ' ...
    'the mode would be with equal gains: what the weights alone do is the first column.\n\n'], ...
    strjoin(F.networks, ', '), lin_cols, first.n_cal, seed, first.n, F.window_txt, c0, dash_txt, f);
taud_runs = F.D(~cellfun(@isempty, F.D));
if any(cellfun(@(d) isfield(d, 'per_neuron_tau') && d.per_neuron_tau, taud_runs))
    % Items 2 and 3 of docs/TAU_D_SPREAD_DEFINITIONS.md (FractionalReservoirRust).
    fprintf(fid, ['A DENDRITIC TIME CONSTANT PER NEURON (tau_i = tau_d exp(s z_i), tau_d = %.3g s the nominal value): the ' ...
        'dots are the eigenvalues of the frozen-gain Jacobian T^-1 (M - I) itself, T = diag(tau_i), in 1/s (with one ' ...
        'tau_d these are (lambda - 1)/tau_d), and those of the linear column T^-1 (W - I), with the same tau_i. The ' ...
        'gray circles are the theoretical bulk FOR THE NOMINAL tau_d; the bulk of the rate spectrum is then the ' ...
        'level set R~(z) = 1 of the radius of the dendrite-filtered gains, a near-circle within a few hundredths of ' ...
        '1/s of the drawn one at its right edge. The rightmost rates and the edge in the tables are the exact ones.\n\n'], ...
        taud_runs{1}.tau_d);
end
fprintf(fid, ['AXES OF THE CONDITION PANELS: through the origin (`complex_plane_axes`), one unit of Re as long as one unit of Im, identical in ' ...
    'every condition panel: real axis [%.3g, %.3g] 1/s, imaginary axis [%.3g, %.3g] 1/s; ticks only outside the largest %s ' ...
    '(radius %.3g 1/s). %s %s %s\n\n'], g.re_lim, g.y_lim, dash_name, rad_max, break_txt, left_txt, hidden_ticks_text(g));
if cfg.inset
    a = first.S_a / 2;
    fprintf(fid, ['INSET (lower right of each panel; the letters E and I mark the two cell types). The black curve is the firing-rate nonlinearity, ' ...
        'the piecewise sigmoid (S_a = %g): rate 0 (floor) below u = %g, quadratic up to %g, slope 1 up to %g, quadratic ' ...
        'up to %g, rate 1 (ceiling) above. Each dot is one neuron at one of the drawn states, at its operating point; ' ...
        'excitatory neurons in orange-red ABOVE the curve, inhibitory ones in blue BELOW it (the one E and one I color ' ...
        'of `manuscript_style`, E_color and I_color; they are not the condition colors). Horizontal: ' ...
        'u = x - (c/K) sum_k a_k - S_c, the argument of the nonlinearity relative to the neuron''s own setpoint, so ' ...
        'that every neuron lies on the one curve; shown from %g to %g. Vertical: the rate, plus a uniform random ' ...
        'offset of 0 to %g away from the curve (up for E, down for I; fixed seed %d): the dots are ON the curve, and ' ...
        'the band at a flat part is one rate. A neuron beyond the shown range of u is drawn in the short strip past ' ...
        'the gap in the floor line (left) or the ceiling line (right), at a random place in it. The operating points ' ...
        'are the stage''s saved states; nothing is re-simulated.\n\n'], first.S_a, a - 1, -a, a, 1 - a, ...
        -cfg.inset_u_lim, cfg.inset_u_lim, cfg.inset_jitter, cfg.inset_seed);
end
fprintf(fid, ['Numbers per panel: the median over the %d seed(s) of the index, with [min, max] where the seeds differ ' ...
    '(seeds: %s). Counts of eigenvalues are means per state over a run''s calibration states. `radius` is the median ' ...
    'over those states (the solid circle of that seed); `detachment` is Re lambda_1 over the state''s own R_eff, ' ...
    'median over the whole window; `marked` the ' ...
    'eigenvalues beyond %.3g own radii, of which `right of center` (Re > -1/tau_d) and `right of zero` (locally ' ...
    'unstable with the slow variables held); `beyond 1.00` those beyond the own radius itself; `null` the count ' ...
    'beyond %.3g own radii for the structureless matrices saved with each state (what chance alone marks); ' ...
    '`left of window` the eigenvalues with real part below %.3g 1/s. Data: `%s`.\n\n'], n_seed, ...
    strjoin(arrayfun(@(k) sprintf('[%d %d]', F.seeds(k, :)), 1:n_seed, 'UniformOutput', false), ', '), f, f, g.re_lim(1), F.file);
fprintf(fid, ['| network | condition | seeds | radius (1/s) | kappa | detachment | marked | right of center | ' ...
    'right of zero | beyond 1.00 | null | left of window |\n']);
fprintf(fid, '|---|---|---|---|---|---|---|---|---|---|---|---|\n');
for w = 1:n_net
    for c = 1:n_cond
        s = S{w, c};
        if isempty(s); continue; end
        fprintf(fid, '| %s | %s | %d | %s | %s | %s | %s | %s | %s | %s | %s | %s |\n', F.networks{w}, F.cond_names{c}, ...
            size(s.seeds, 1), mmm(s.rad, '%.3g'), mmm(s.kappa, '%.3f'), mmm(s.detachment, '%.3f'), ...
            mmm(s.n_marked, '%.1f'), mmm(s.n_marked_right, '%.1f'), mmm(s.n_marked_unstable, '%.1f'), ...
            mmm(s.n_beyond, '%.1f'), mmm(s.n_marked_null, '%.1f'), mmm(s.n_left, '%.2f'));
    end
end
fprintf(fid, ['\nThe neurons on the response curve: fractions of neuron-states (all neurons, all calibration states) ' ...
    'on the sloped part (slope > 0), the floor (rate 0) and the ceiling (rate 1), by cell type, and the fraction ' ...
    'beyond the inset''s range of u (drawn in the strips). Median over seeds [min, max].\n\n']);
fprintf(fid, '| network | condition | E sloped | E floor | E ceiling | I sloped | I floor | I ceiling | beyond u range |\n');
fprintf(fid, '|---|---|---|---|---|---|---|---|---|\n');
for w = 1:n_net
    for c = 1:n_cond
        s = S{w, c};
        if isempty(s); continue; end
        fprintf(fid, '| %s | %s | %s | %s | %s | %s | %s | %s | %s |\n', F.networks{w}, F.cond_names{c}, ...
            mmm(s.E_slope, '%.3f'), mmm(s.E_floor, '%.3f'), mmm(s.E_ceil, '%.3f'), mmm(s.I_slope, '%.3f'), ...
            mmm(s.I_floor, '%.3f'), mmm(s.I_ceil, '%.3f'), mmm(s.u_beyond, '%.3f'));
    end
end
fprintf(fid, ['\nThe drawn panels (seed [%d %d]): the radii of the two circles, the marked dots in view, and the ' ...
    'eigenvalue dots outside the window on any side (not drawn), totals over the %d states.\n\n'], seed, first.n_cal);
if cfg.dashed_circle; dash_col = 'dashed radius (1/s)'; else; dash_col = 'kappa times radius (1/s; not drawn)'; end
fprintf(fid, '| network | condition | solid radius (1/s) | %s | marked, in view | not drawn |\n', dash_col);
fprintf(fid, '|---|---|---|---|---|---|\n');
for w = 1:n_net
    for c = 1:n_cond
        p = P{w, c};
        if isempty(p); continue; end
        fprintf(fid, '| %s | %s | %.3g | %.3g | %d | %d |\n', F.networks{w}, F.cond_names{c}, p.rad, p.rad_cal, ...
            n_marked_drawn(w, c), n_not_drawn(w, c));
    end
end
if F.n_failed > 0
    fprintf(fid, '\n%d run(s) of these networks did not finish and are not in the numbers.\n', F.n_failed);
end
end

function s = mmm(v, fmt)
% median [min, max] over seeds, collapsed when they coincide; NaN ignored.
v = v(~isnan(v));
if isempty(v)
    s = '-';
elseif isscalar(v) || max(v) == min(v)
    s = sprintf(fmt, median(v));
else
    s = sprintf([fmt ' [' fmt ', ' fmt ']'], median(v), min(v), max(v));
end
end

function s = nice_step(x)
% 1, 2 or 5 times a power of ten, the largest not above x.
e = 10^floor(log10(x));
m = [1 2 5 10];
s = e * m(find(m * e <= x, 1, 'last'));
end

function [hidden_re, hidden_im] = covered_ticks(g, P, cfg, fs, units_per_inch, re_label_y)
% The ticks whose LABEL a drawn dot of any condition panel would lie on
% (polish list of 2026-11-22: marked eigenvalues at the left end of the
% real axis sat on the "-30"). The label boxes are those of
% complex_plane_axes: under the real axis, centered on the tick; left of
% the imaginary axis, centered on the tick's height. Sizes from the font
% (a digit is about 0.56 em wide), a little generous, plus the marker's
% radius.
pt = units_per_inch / 72;                            % one point, in axis units
tl = 0.018 * diff(g.y_lim);                          % complex_plane_axes' tick length
x = []; y = []; r = [];
for k = 1:numel(P)
    p = P{k};
    if isempty(p); continue; end
    z = p.d.z(:); is_out = p.is_out(:);
    keep = real(z) >= g.re_lim(1) & real(z) <= last_re(g) & abs(imag(z)) <= g.y_lim(2);
    z = z(keep); is_out = is_out(keep);
    x = [x; g.x(real(z))]; %#ok<AGROW>
    y = [y; imag(z)]; %#ok<AGROW>
    r = [r; (sqrt(cfg.dot_size) / 2) * pt * ~is_out + (sqrt(cfg.outlier_size) / 2) * pt * is_out]; %#ok<AGROW>
end
label_w = @(t) 0.56 * fs * pt * (numel(sprintf('%g', abs(t))) + (t < 0));
label_h = 0.85 * fs * pt;
top = re_label_y - 0.1 * fs * pt;                       % the glyphs begin a little under the top of the text box
hidden_re = [];
for t = g.re_ticks
    xc = g.x(t); w = label_w(t);
    if any(abs(x - xc) <= w / 2 + r & y <= top + r & y >= top - label_h - r)
        hidden_re(end + 1) = t; %#ok<AGROW>
    end
end
hidden_im = [];
for t = g.im_ticks
    w = label_w(t);
    if any(x <= -1.6 * tl + r & x >= -1.6 * tl - w - r & abs(y - t) <= label_h / 2 + r)
        hidden_im(end + 1) = t; %#ok<AGROW>
    end
end
end

function remove_ticks(cp, hidden_re, hidden_im)
% Delete the tick marks and labels complex_plane_axes drew at the hidden
% ticks: each label is a text at the tick's place, its mark the handle
% drawn just before it.
h = cp.handles;
for k = 2:numel(h)
    if ~isgraphics(h(k), 'text') || iscell(h(k).String) || ~isgraphics(h(k - 1), 'line'); continue; end
    pos = h(k).Position;
    is_re = strcmp(h(k).HorizontalAlignment, 'center') && any(abs(cp.x(hidden_re) - pos(1)) < 1e-9);
    is_im = strcmp(h(k).HorizontalAlignment, 'right') && any(abs(hidden_im - pos(2)) < 1e-9);
    if is_re || is_im; delete(h([k - 1, k])); end
end
end

function s = hidden_ticks_text(g)
% The sidecar's sentences on the ticks left out.
thinned = '';
if ~isempty(g.thinned_re_ticks)
    thinned = [' Real-axis ticks also left out so that their labels do not run together at this width: ' ...
        strjoin(compose('%g', g.thinned_re_ticks), ', ') ' 1/s.'];
end
if isempty(g.hidden_re_ticks) && isempty(g.hidden_im_ticks)
    s = ['No tick was left out under a mark.' thinned];
    return;
end
parts = {};
if ~isempty(g.hidden_re_ticks); parts{end + 1} = ['on the real axis at ' strjoin(compose('%g', g.hidden_re_ticks), ', ') ' 1/s']; end
if ~isempty(g.hidden_im_ticks); parts{end + 1} = ['on the imaginary axis at ' strjoin(compose('%g', g.hidden_im_ticks), ', ') ' 1/s']; end
s = ['TICKS LEFT OUT, in every condition panel, because an eigenvalue dot of some panel lies where the tick''s ' ...
    'label would be: ' strjoin(parts, ' and ') '. The window is unchanged.' thinned];
end
