function out = fig_outlier_slow_variables(cfg)
% FIG_OUTLIER_SLOW_VARIABLES What the slow variables do to the structural mode: the full Jacobian's spectrum near zero, the mode with the gains frozen and its continuation.
%
%   out = FIG_OUTLIER_SLOW_VARIABLES('run_dir', d)
%   out = FIG_OUTLIER_SLOW_VARIABLES('run_dir', d, 'seed', [1 2], 're_lim', [-14 10], 'im_lim', [-9 9])
%
% Draws what the opt-in stage outlier_spectra saved (FD-040), through
% outlier_fig_data. Reads one run directory, or the index file given as
% data_file; errors when neither holds the stage, or when the networks
% asked for have no dense full-Jacobian spectra; simulates nothing.
% FD-038 (Tom, 2026-11-20: "should go in the supplement"). Supplementary.
%
% ROWS are the networks (the reference and E-to-E x 1.5), COLUMNS the
% conditions. Each panel is a close-up, near the origin, of the spectrum
% of the FULL Jacobian (adaptation and depression free to respond) at the
% calibration states of ONE seed (cfg.seed; the first of the index),
% overlaid, in 1/s:
%   dots            EVERY eigenvalue of the full Jacobian in the window, in
%                   the condition's color (Plan 4, FD-059). Until then the
%                   eigenvalues with less than x_thr (0.1) of their
%                   eigenvector's squared norm in the dendritic variables
%                   (mostly slow modes of single neurons, on and near the
%                   negative real axis) were a separate faint gray layer,
%                   and before 2026-11-22 they were not drawn at all, which
%                   left white lens-shaped voids there. The threshold is
%                   no longer used in the drawing.
%   open circles    THE STRUCTURAL MODE WITH THE GAINS FROZEN: at each
%                   state, the eigenvalue of the frozen-gain matrix whose
%                   eigenvector overlaps most with that of the structural
%                   mode (the eigenvalue of the weights that the network's
%                   structure makes: the outlier for E-to-E x 1.5, the
%                   rightmost eigenvalue of W for the reference; the
%                   stage's ospec_snapshot), as a rate, with its conjugate
%                   when complex. This is the mode S8 panel B follows
%                   (fig_ostruct_summary), on the same seed. Until Plan 4
%                   the open circles were the RIGHTMOST frozen-gain
%                   eigenvalue, which is the structural mode only where
%                   the mode stays the rightmost (E-to-E x 1.5 with
%                   multiple timescales; without adaptation and with one
%                   timescale the structural mode is deep in the left half
%                   plane there and the rightmost eigenvalue is some bulk
%                   edge mode, so A and B showed different things: Tom's
%                   decision, handoff of 2026-12-01).
%   filled circles  its CONTINUATION: the eigenvalue of the full Jacobian
%                   whose dendritic pattern overlaps most with that frozen
%                   mode, with its conjugate (condition color, black edge)
%   arrows          at an edge of the window, pointing out, open and
%                   filled: the frozen mode or its continuation lies
%                   beyond that edge (the sidecar says where). The fitted
%                   window follows the panels with slow variables, and a
%                   mark left of mark_floor does not widen it.
% The circles and arrows are drawn last, over the cloud. Without adaptation
% there are no slow variables and the two coincide (the open circle is
% under the filled one).
%
% AXES (complex_plane_axes; docs/Figure_style_guide.md): through the
% origin, 1:1, IDENTICAL in every panel, no break. The window is given
% (re_lim, im_lim) or fitted once to the marks of the drawn panels that
% lie right of mark_floor: it holds every such open and filled circle,
% with room above and below, and
% extends one half-height left of the leftmost of them. The imaginary axis is
% the stability boundary. Ticks only where the spectrum is not: one on the
% real axis right of zero, one near each end of the imaginary axis (the
% window is a cut through the bulk, which fills its left side, so there
% are no ticks on the negative real axis). The panels share their window
% and their ticks, so the tick LABELS are on the outer panels only, as for
% any shared axes: the real ones on the bottom row, the imaginary ones on
% the first column (the reference network's outliers fill the right side
% of its panels, where a label would lie on them whatever the window). The
% real tick is the largest multiple of a round step whose label no open or
% filled circle of the bottom row comes within 1.5 pt of; the imaginary
% one likewise for the first column (the sidecar names a tick left out).
%
% THE AXIS NAMES, the same in every panel that has one. "Re" (bottom row)
% is outside the window, from the right end of the real axis rightward,
% under its tick labels; the gaps between the columns are made wide
% enough for it. "Im" (first column) is right of the top of the imaginary
% axis, as high in the window as it goes, and raised over the highest
% open or filled circle that would be under it (1.5 pt clear); what then
% reaches above the window gets a strip over each row, the titles raised
% by it. So they read at any window: set inside the window by fixed
% rules, they met the outliers and the "-8" once the window shrank to
% +/-8 (the fastmedium run, 2026-11-24).
%
% SIZE: the figure is manuscript_style canvas_w wide (or fig_w, which a
% composite passes: its block's width), so it is drawn at the size it is
% printed; three columns of that width hold the condition titles side by
% side. The height follows from the window (1:1).
%
% Text on the figure: the condition names, in their colors, the network
% names, the axis names and ticks. Fig_Outlier_Slow_Variables_table.md has
% a caption paragraph and, per panel, median [min, max] over ALL seeds of
% the per-run medians: the structural mode frozen, its continuation, the
% two overlaps (frozen mode with the structural eigenvector; continuation
% with the frozen mode: how safely each is identified) and how often the
% mode is the rightmost frozen-gain eigenvalue; then the same for the
% RIGHTMOST frozen-gain eigenvalue (what the circles showed until Plan 4),
% the number of eigenvalues beyond zero, the full Jacobian's abscissa, and
% how often the rightmost one's continuation is the same eigenvalue when
% the dendritic fraction that admits a candidate is 0.02 or 0.3 in place
% of x_thr.
%
% See also: outlier_fig_data, complex_plane_axes, ospec_dense_spectrum,
%           fig_outlier_plane, fig_outlier_dwell

arguments
    cfg.verbose     (1,:) char    = 'minimal'
    cfg.data_file   (1,:) char    = ''
    cfg.out_dir     (1,:) char    = ''
    cfg.save        (1,1) logical = true
    cfg.images      (1,1) logical = true    % false with save: write the _table.md only (the composite figures)
    cfg.visible     (1,1) logical = true
    cfg.run_dir     (1,:) char    = ''
    cfg.preset_name (1,:) char    = ''    % unused
    cfg.networks                  = {'reference', 'EEx1p5'}
    cfg.conditions                = {}
    cfg.seed double               = []    % the seed drawn; [] = the first of the index
    cfg.x_thr (1,1) double {mustBeGreaterThanOrEqual(cfg.x_thr, 0), mustBeLessThanOrEqual(cfg.x_thr, 1)} = 0.1   % the table's count of network modes only; not used in the drawing
    cfg.re_lim double             = []    % [lo hi] 1/s; [] = fitted to the marks of the drawn panels
    cfg.im_lim double             = []
    cfg.mark_floor double         = []    % 1/s; a mark with a real part below it does not widen the fitted window (an arrow at the left edge); [] = -1.5/tau_d
    cfg.im_pad (1,1) double {mustBeGreaterThanOrEqual(cfg.im_pad, 1)} = 1.45   % the fitted half-height, in largest |Im| of the fitted marks
    cfg.dot_size (1,1) double     = 5
    cfg.dot_alpha (1,1) double    = 0.2
    cfg.mark_size (1,1) double    = 7
    cfg.fig_w double = []                   % inches; [] = manuscript_style canvas_w (a composite passes its block's width)
    cfg.panel_w double = []                 % inches; [] = the panels fill the width. Smaller: the same columns (titles), wider gaps, shorter rows (S7, FD-057)
    cfg.row_gap (1,1) double = 0.25         % inches between the network rows
end

setup_paths();
out_dir = default_out_dir(cfg.out_dir, mfilename('fullpath'));
F = outlier_fig_data(cfg, 'fig_outlier_slow_variables', 'slow', 'networks', cfg.networks, 'x_thr', cfg.x_thr);
st = F.st;
[n_net, n_cond, n_seed] = size(F.D);

%% The marks of the drawn panels, and one window for all
P = F.D(:, :, F.i_seed);
drawn = [P{~cellfun(@isempty, P)}];
if isempty(drawn)
    error('fig_outlier_slow_variables:NoSeed', 'No finished run of seed [%d %d] among the panels.', F.seeds(F.i_seed, 1), F.seeds(F.i_seed, 2));
end
% The marks are the structural mode with the gains frozen and its
% continuation. One far in the left half plane (the mode of a pinned
% network: tens of 1/s left of the bulk's center) would stretch the window
% until nothing near zero could be read; it gets an arrow at the left edge.
mark_floor = cfg.mark_floor;
if isempty(mark_floor); mark_floor = -1.5 / drawn(1).tau_d; end
% The window is fitted to the panels WITH slow variables, the subject of
% the figure. Without adaptation the frozen matrix is the full Jacobian;
% that column is the control and takes the others' window. (In the
% reference network without adaptation the structural mode is a bulk-edge
% eigenvalue with an overlap of about 0.15, which lands anywhere on the
% bulk's right side from state to state, up to 16 1/s off the real axis:
% fitted to it, the window was twice as high and the continuations near
% zero could not be read.) A mark outside the window gets an arrow.
fit_to = drawn([drawn.has_slow]);
if isempty(fit_to); fit_to = drawn; end
marks = [fit_to.mode_frozen, fit_to.mode_cont];
marks = marks(isfinite(marks) & real(marks) >= mark_floor);
half = cfg.im_pad * max([abs(imag(marks)), 1]);
im_lim = [-half, half];
re_lim = [min([real(marks), 0]) - half, max([real(marks), 0]) + 0.15 * half];
if ~isempty(cfg.im_lim); im_lim = cfg.im_lim(:)'; end
if ~isempty(cfg.re_lim); re_lim = cfg.re_lim(:)'; end
step = nice_step(im_lim(2) / 4);
im_tick = step * (1:floor(0.92 * im_lim(2) / step));          % the candidates; one pair is drawn (below)
re_step = nice_step(max(re_lim(2), eps) / 2);
re_ticks = re_step:re_step:re_lim(2);
im_ticks = [-im_tick, im_tick]; im_ticks = im_ticks(im_ticks ~= 0 & im_ticks >= im_lim(1) & im_ticks <= im_lim(2));
axes_args = {'re_lim', re_lim, 'im_lim', im_lim, 're_ticks', re_ticks, 'im_ticks', unique(im_ticks), ...
    'font_size', st.tick_fs, 'line_width', st.axis_lw};
g = complex_plane_axes([], axes_args{:});

%% Panels placed by hand (inches): identical sizes, 1:1
% The width is the common canvas (manuscript_style canvas_w) or the block a
% composite gives it. The margins are what the type needs, in inches: the
% network name left of the first column, the condition titles above, the
% axis names outside each window (Re right of it, Im over it); the columns
% as close as that allows.
fig_w = cfg.fig_w; if isempty(fig_w); fig_w = st.canvas_w; end
pt_in = 1 / 72;
RE_NAME = 'Re (s^{-1})'; IM_NAME = 'Im (s^{-1})';
name_sz = text_inches({RE_NAME, IM_NAME}, st.tick_fs);
re_room = name_sz(1, 1) + 0.12;                     % right of every plane: the Re name and its gap to the next
left = 0.5; right = 0.05; bottom = 0.08;
col_gap = max(0.22, re_room); trail = max(0, re_room - right);
pw = (fig_w - left - right - trail - (n_cond - 1) * col_gap) / n_cond;
if ~isempty(cfg.panel_w) && cfg.panel_w < pw
    % Smaller planes in the same columns: each panel centered in its column,
    % so the condition titles keep their room and the rows get shorter.
    pw_col = pw; pw = cfg.panel_w;
    left = left + (pw_col - pw) / 2; col_gap = col_gap + (pw_col - pw);
end
ph = pw * diff(g.y_lim) / diff(g.x_lim);
upi = diff(g.x_lim) / pw;                           % axis units per inch (1:1)
in_view = @(m) m(real(m) >= re_lim(1) & real(m) <= re_lim(2) & abs(imag(m)) <= im_lim(2));   % the circles drawn (the others are arrows at the edges)
marks_of = @(D) cellfun(@(d) in_view([with_conjugates(d.mode_frozen), with_conjugates(d.mode_cont)]), D(~cellfun(@isempty, D)), 'UniformOutput', false);
m_re = marks_of(P(n_net, :)); m_im = marks_of(P(:, 1));
% The Im name (first column): right of the top of the imaginary axis, as
% high in the window as it goes, raised over the highest open or filled
% circle under it (1.5 pt clear) where one would be under it; the part
% above the window gets a strip of its own over each row (the titles go
% up by it).
tl = 0.018 * diff(g.y_lim);
r_mark = (cfg.mark_size / 2 + 1 + 1.5) / 72 * upi;
z = [m_im{:}]; z = z(isfinite(z));
under = real(z) >= 1.2 * tl - r_mark & real(z) <= 1.2 * tl + name_sz(2, 1) * upi + r_mark;
im_y = g.y_lim(2) - name_sz(2, 2) * upi;            % hanging from the top of the window
if any(under); im_y = max(im_y, max(imag(z(under))) + r_mark); end
im_room = max(0, im_y + name_sz(2, 2) * upi - g.y_lim(2)) / upi;
row_gap = max(cfg.row_gap, im_room + 0.04);
top_m = 0.1 + 1.25 * st.title_fs * pt_in + im_room;
% The tick labels are on the outer panels (real: bottom row; imaginary:
% first column). On each axis the one tick drawn is the largest of the
% candidates whose label none of those panels' marks comes near; when
% every candidate is covered, the largest (the sidecar says so).
hidden_re = covered_ticks(g, [m_re{:}], cfg.mark_size, st.tick_fs, upi);
[~, hidden_im] = covered_ticks(g, [m_im{:}], cfg.mark_size, st.tick_fs, upi);
re_keep = setdiff(g.re_ticks, hidden_re); im_keep = setdiff(g.im_ticks, hidden_im);
if isempty(re_keep); re_keep = g.re_ticks; hidden_re = []; end
if isempty(im_keep); im_keep = g.im_ticks; hidden_im = []; end
re_keep = max(re_keep);
im_keep = im_keep(abs(im_keep) == max(abs(im_keep)));
hidden_re = hidden_re(hidden_re > re_keep);                  % the larger ticks passed over
hidden_im = hidden_im(abs(hidden_im) > max(abs(im_keep)));
axes_args = {'re_lim', re_lim, 'im_lim', im_lim, 're_ticks', re_keep, 'im_ticks', im_keep, ...
    'font_size', st.tick_fs, 'line_width', st.axis_lw};
g = complex_plane_axes([], axes_args{:});
g.hidden_re_ticks = hidden_re; g.hidden_im_ticks = hidden_im;
fig_h = top_m + n_net * ph + (n_net - 1) * row_gap + bottom;
vis = 'on'; if ~cfg.visible; vis = 'off'; end
fig = figure('Color', 'w', 'Units', 'inches', 'Position', [1 1 fig_w fig_h], 'Visible', vis);
n_marks_out = zeros(n_net, n_cond);
n_dots = zeros(n_net, n_cond);
off_left = cell(n_net, n_cond);                     % the marks left of the window: [frozen; continuation] as [n, min Re, max Re]
r_arrow = (cfg.mark_size / 2 + 1) / 72 * upi;       % a mark's radius with its edge, axis units
for w = 1:n_net
    for c = 1:n_cond
        ax = axes(fig, 'Units', 'inches', 'Position', ...
            [left + (c - 1) * (pw + col_gap), bottom + (n_net - w) * (ph + row_gap), pw, ph]);
        % Names and tick labels on the outer panels: Re on the bottom row,
        % Im on the first column; the names outside the window.
        names = {'re_label', '', 'im_label', '', 're_label_side', 'right', 'im_label_y', im_y, ...
            're_tick_labels', w == n_net, 'im_tick_labels', c == 1};
        if w == n_net; names{2} = RE_NAME; end
        if c == 1;     names{4} = IM_NAME; end
        cp = complex_plane_axes(ax, axes_args{:}, names{:});
        d = P{w, c};
        if ~isempty(d)
            col = F.colors{c};
            % Every eigenvalue of the full Jacobian in the window, one color.
            z = d.lam(isfinite(d.lam));
            z = z(real(z) >= re_lim(1) & real(z) <= re_lim(2) & abs(imag(z)) <= im_lim(2));
            n_dots(w, c) = numel(z);
            scatter(ax, cp.x(real(z)), imag(z), cfg.dot_size, col, 'filled', 'MarkerFaceAlpha', cfg.dot_alpha, ...
                'MarkerEdgeColor', 'none', 'Tag', 'slow_variables_spectrum');
            % The structural mode, frozen (open) and free (filled), LAST and
            % with black edges, so that it reads on the cloud.
            fr = with_conjugates(d.mode_frozen);
            ct = with_conjugates(d.mode_cont);
            in = @(m) real(m) >= re_lim(1) & real(m) <= re_lim(2) & abs(imag(m)) <= im_lim(2);
            plot(ax, cp.x(real(fr(in(fr)))), imag(fr(in(fr))), 'o', 'MarkerSize', cfg.mark_size, 'MarkerFaceColor', 'w', ...
                'MarkerEdgeColor', 'k', 'LineWidth', 1.25, 'Tag', 'slow_variables_frozen');
            plot(ax, cp.x(real(ct(in(ct)))), imag(ct(in(ct))), 'o', 'MarkerSize', cfg.mark_size, 'MarkerFaceColor', col, ...
                'MarkerEdgeColor', 'k', 'LineWidth', 1.0, 'Tag', 'slow_variables_continuation');
            % A mark outside the window: an arrow at the edge it lies beyond,
            % pointing out, at the mark's place along that edge; the open
            % one (frozen) nearer the edge than the filled (free).
            kinds = {fr, 'w', 1.25, 1.3; ct, col, 1.0, 3.9};
            off_left{w, c} = zeros(2, 5);
            x_top = [];                                 % the arrows at the top edge
            for q = 1:2
                m = kinds{q, 1}; m = m(~in(m));
                if isempty(m); continue; end
                off_left{w, c}(q, :) = [numel(m), min(real(m)), max(real(m)), min(abs(imag(m))), max(abs(imag(m)))];
                x_top = [x_top; offscale_arrows(ax, m, re_lim, im_lim, r_arrow, kinds{q, 4}, cfg.mark_size + 1, kinds{q, 2}, kinds{q, 3})]; %#ok<AGROW>
            end
            % The Im name hangs from the top of the window right of the
            % imaginary axis, where an arrow at the top edge may be: it then
            % begins right of the arrow (and may run into the gap between
            % the columns, which is empty at that height).
            if c == 1 && im_y < im_lim(2) && ~isempty(x_top)
                hit = x_top(x_top >= 1.2 * tl - r_mark & x_top <= 1.2 * tl + name_sz(2, 1) * upi + r_mark);
                if ~isempty(hit)
                    for h = cp.handles(isgraphics(cp.handles, 'text'))
                        if isequal(h.String, IM_NAME); h.Position(1) = max(hit) + r_mark; end
                    end
                end
            end
            m = [fr, ct];
            n_marks_out(w, c) = nnz(~in(m));
        end
        set(ax, 'XLim', cp.x_lim, 'YLim', cp.y_lim);
        if w == 1
            % Raised by the strip that holds the Im name over the window.
            tt = title(ax, F.titles{c}, 'FontSize', st.title_fs, 'FontWeight', 'normal', 'Color', F.colors{c});
            tt.Units = 'inches'; tt.Position(2) = tt.Position(2) + im_room; tt.Units = 'data';
        end
        if c == 1
            set(ax.YLabel, 'String', F.net_labels{w}, 'FontSize', st.label_fs, 'Visible', 'on', 'Color', 'k');
        end
    end
end

%% The numbers, per panel over every seed (one value per run: its median over the states)
S = cell(n_net, n_cond);
for w = 1:n_net
    for c = 1:n_cond
        runs = squeeze(F.D(w, c, :)); runs = runs(~cellfun(@isempty, runs));
        if isempty(runs); continue; end
        runs = [runs{:}];
        s = struct();
        s.n_seeds = numel(runs);
        % The structural mode (the circles)
        s.mode_frozen_re = arrayfun(@(d) median(real(d.mode_frozen)), runs);
        s.mode_frozen_im = arrayfun(@(d) median(abs(imag(d.mode_frozen))), runs);
        s.mode_cont_re = arrayfun(@(d) median(real(d.mode_cont)), runs);
        s.mode_cont_im = arrayfun(@(d) median(imag(d.mode_cont)), runs);
        s.mode_ov_M = arrayfun(@(d) median(d.mode_ov_M), runs);
        s.mode_cont_ov = arrayfun(@(d) median(d.mode_cont_ov), runs);
        s.mode_cont_ov_all = [runs.mode_cont_ov];                     % every state of every seed
        s.mode_is_rightmost = arrayfun(@(d) mean(d.mode_is_rightmost), runs);
        s.lam0_re = arrayfun(@(d) real(d.lam0_rate), runs);
        % The rightmost frozen-gain eigenvalue (the circles until Plan 4)
        s.frozen_re = arrayfun(@(d) median(real(d.frozen)), runs);
        s.cont_re = arrayfun(@(d) median(real(d.cont)), runs);
        s.cont_im = arrayfun(@(d) median(imag(d.cont)), runs);
        s.cont_ov = arrayfun(@(d) median(d.cont_ov), runs);
        s.cont_ov_all = [runs.cont_ov];                               % every state of every seed
        s.cont_xfrac = arrayfun(@(d) median(d.cont_xfrac), runs);
        s.n_pos = arrayfun(@(d) median(d.n_pos), runs);
        s.frac_unstable = arrayfun(@(d) mean(d.n_pos > 0), runs);
        s.abscissa = arrayfun(@(d) median(d.abscissa), runs);
        s.same_lo = arrayfun(@(d) mean(d.same_alt(1, :)), runs);
        s.same_hi = arrayfun(@(d) mean(d.same_alt(2, :)), runs);
        S{w, c} = s;
    end
end

fig_tag = 'Fig_Outlier_Slow_Variables';
out = struct('figs', fig, 'files', {{}}, 'source', F.file, 'window', g, 'numbers', {S}, 'seed', F.seeds(F.i_seed, :), ...
    'off_left', {off_left}, 'mark_floor', mark_floor);
if cfg.save
    if cfg.images; save_figure_stable(out_dir, fig_tag, fig); end
    out.files = existing_outputs(out_dir, fig_tag);
    table_name = [fig_tag '_table.md'];
    fid = fopen(fullfile(out_dir, table_name), 'w');
    if fid > 0
        closer = onCleanup(@() fclose(fid));
        first = drawn(1);
        fprintf(fid, '# %s\n\n', fig_tag);
        fprintf(fid, ['Rows: the networks (%s). Columns: the conditions. A close-up near the origin of the spectrum of ' ...
            'the FULL Jacobian (adaptation and depression variables free to respond), in 1/s, at the %d calibration ' ...
            'states of one run, network seed [%d %d] (%d neurons), overlaid. DOTS: every eigenvalue of the full ' ...
            'Jacobian in the window, in the condition''s color (dots drawn, per panel in reading order: %s). OPEN ' ...
            'CIRCLES: the STRUCTURAL MODE with the gains frozen: at each state, the eigenvalue of the frozen-gain ' ...
            'effective connectivity whose eigenvector overlaps most with the eigenvector of the structural mode, as a ' ...
            'rate (lambda - 1)/tau_d (slow variables held), with its conjugate when it is complex. The structural mode ' ...
            'is the eigenvalue of the weight matrix that the network''s structure makes: the outlier of the block ' ...
            'means where there is one (E-to-E x 1.5), the rightmost eigenvalue of the weights in the reference ' ...
            'network, which has no outlier. It is the mode the summary of the structures follows (fig_ostruct_summary), ' ...
            'not in general the rightmost frozen-gain eigenvalue: the table says how often the two are the same. FILLED ' ...
            'CIRCLES: the eigenvalue of the full Jacobian whose dendritic pattern overlaps most with that frozen mode ' ...
            '(its continuation), with its conjugate. The circles are drawn last, with black edges. ARROWS at an ' ...
            'edge of the window, pointing out: the mode lies beyond that edge, open for the frozen mode and filled ' ...
            'for its continuation; the next paragraph says where. Without adaptation there are no slow variables, the ' ...
            'two coincide, and the open circle lies under the filled one. With adaptation the full spectrum solves ' ...
            'z = (lambda(M(z)) - 1)/tau_d with the gains filtered by the slow variables, so a frozen mode that is real, ' ...
            'or nearly so, can continue as a complex pair, a slow oscillation in the band between the adaptation ' ...
            'filter and the dendritic low-pass; the table says where each panel''s continuation lies.\n\n'], ...
            strjoin(F.networks, ', '), first.n_cal, F.seeds(F.i_seed, :), first.n, ...
            strjoin(arrayfun(@(v) sprintf('%d', v), reshape(n_dots.', 1, []), 'UniformOutput', false), ', '));
        if isfield(drawn(1), 'per_neuron_tau') && drawn(1).per_neuron_tau
            fprintf(fid, ['A DENDRITIC TIME CONSTANT PER NEURON (tau_d = %g s the nominal value): the frozen rates are the ' ...
                'eigenvalues of T^-1 (M - I) itself, T = diag(tau_i), the mode''s eigenvector of that matrix followed into ' ...
                'the full Jacobian; the full spectrum solves det((I + z T) - M(z)) = 0, and the linear network''s rate is ' ...
                'its own T^-1 (W - I)''s. Where tau_d appears above it is the nominal value.\n\n'], drawn(1).tau_d);
        end
        off_txt = {};
        kind_names = {'frozen mode', 'continuation'};
        for w = 1:n_net
            for c = 1:n_cond
                if isempty(off_left{w, c}); continue; end
                for q = 1:2
                    v = off_left{w, c}(q, :);
                    if v(1) == 0; continue; end
                    off_txt{end + 1} = sprintf(['%s, %s: the %s at %d of the marks (conjugates counted), real parts from ' ...
                        '%.3g to %.3g 1/s, |Im| from %.3g to %.3g 1/s'], ...
                        F.networks{w}, F.cond_names{c}, kind_names{q}, v(1), v(2), v(3), v(4), v(5)); %#ok<AGROW>
                end
            end
        end
        if isempty(off_txt)
            fprintf(fid, 'OFF SCALE: no mark lies outside the window; no arrow is drawn.\n\n');
        else
            fprintf(fid, ['OFF SCALE (the arrows, at the edge the mark lies beyond; the window is fitted to the panels with ' ...
                'slow variables, and a mark with a real part below %.3g 1/s does not widen it): %s. A structural mode ' ...
                'tens of 1/s left of zero belongs to a network whose carrier neurons sit on the floor or the ceiling of ' ...
                'the nonlinearity: stable because pinned. Where the overlap of the frozen mode with the structural ' ...
                'eigenvector is low (the table), as for the bulk-edge mode of the reference network without ' ...
                'adaptation, the mark is a different eigenvalue of the bulk''s edge from state to state.\n\n'], ...
                mark_floor, strjoin(off_txt, '; '));
        end
        fprintf(fid, ['AXES: through the origin (`complex_plane_axes`), one unit of Re as long as one unit of Im, ' ...
            'identical in every panel, no break: real axis [%.3g, %.3g] 1/s, imaginary axis [%.3g, %.3g] 1/s. The ' ...
            'imaginary axis is the stability boundary. The view is a cut: the spectrum continues to the left, above ' ...
            'and below. One tick right of zero on the real axis and one near each end of the imaginary axis, clear of ' ...
            'the bulk, labelled on the outer panels only (real: the bottom row; imaginary: the first column). %s ' ...
            'Marks (open or filled) outside the view, per panel in reading order: %s. Data: `%s`.\n\n'], ...
            g.re_lim, g.y_lim, hidden_ticks_text(g), strjoin(arrayfun(@(v) sprintf('%d', v), reshape(n_marks_out.', 1, []), 'UniformOutput', false), ', '), F.file);
        fprintf(fid, ['THE STRUCTURAL MODE (the circles and arrows), per panel, over the %d seed(s) of the index: each run ' ...
            'gives the median over its calibration states, and the table the median of those over seeds with [min, ' ...
            'max]. `structural` is the real part of the structural eigenvalue of the weights as a rate, ' ...
            '(lambda_0 - 1)/tau_d: the linear network; `frozen Re`, `frozen |Im|` the mode with the gains frozen; ' ...
            '`free Re`, `free Im` its continuation in the full Jacobian; `overlap, frozen` the modulus of the inner ' ...
            'product of the frozen mode''s eigenvector with the structural one, each normalized (1: the same pattern; ' ...
            'low: the pattern is spread over several eigenvalues and the choice among them is not sharp, as for the ' ...
            'bulk-edge mode of the reference network); `overlap, free` the same between the continuation''s dendritic ' ...
            'pattern and the frozen mode''s, per run and, in the next column, the smallest and largest over every ' ...
            'state of every seed; `rightmost` the fraction of states at which the mode is the rightmost frozen-gain ' ...
            'eigenvalue. Rates in 1/s.\n\n'], n_seed);
        fprintf(fid, ['| network | condition | seeds | structural | frozen Re | frozen \\|Im\\| | free Re | free Im | ' ...
            'overlap, frozen | overlap, free | overlap, free, all states | rightmost |\n']);
        fprintf(fid, '|---|---|---|---|---|---|---|---|---|---|---|---|\n');
        for w = 1:n_net
            for c = 1:n_cond
                s = S{w, c};
                if isempty(s); continue; end
                fprintf(fid, '| %s | %s | %d | %s | %s | %s | %s | %s | %s | %s | [%.2f, %.2f] | %s |\n', ...
                    F.networks{w}, F.cond_names{c}, s.n_seeds, mmm(s.lam0_re, '%.3g'), mmm(s.mode_frozen_re, '%.3g'), ...
                    mmm(s.mode_frozen_im, '%.3g'), mmm(s.mode_cont_re, '%.3g'), mmm(s.mode_cont_im, '%.3g'), ...
                    mmm(s.mode_ov_M, '%.2f'), mmm(s.mode_cont_ov, '%.2f'), min(s.mode_cont_ov_all), max(s.mode_cont_ov_all), ...
                    mmm(s.mode_is_rightmost, '%.2f'));
            end
        end
        fprintf(fid, ['\nTHE RIGHTMOST FROZEN-GAIN EIGENVALUE (not drawn; the circles of this figure until Plan 4) and the ' ...
            'spectrum, the same way. `frozen` is the real part of the ' ...
            'rightmost frozen-gain rate; `continuation` the real and imaginary part of the full-Jacobian eigenvalue ' ...
            'that carries its pattern; `overlap` the modulus of the inner product of the two dendritic patterns, ' ...
            'each normalized (1: the same pattern), per run and, in the next column, the smallest and largest over ' ...
            'every state of every seed; `x fraction` the share of the continuation''s eigenvector in the dendritic ' ...
            'variables; `beyond zero` the number of eigenvalues of the full Jacobian with positive real part and ' ...
            '`unstable states` the fraction of states with any; `abscissa` its rightmost real part (with adaptation, ' ...
            'in a stable network, a single-neuron slow mode); `same at 0.02`, `same at 0.3` the fraction of states ' ...
            'at which the continuation is the same eigenvalue when a candidate needs that dendritic fraction ' ...
            'instead of %g. Rates in 1/s.\n\n'], cfg.x_thr);
        fprintf(fid, ['| network | condition | seeds | frozen Re | continuation Re | continuation Im | overlap | ' ...
            'overlap, all states | x fraction | beyond zero | unstable states | abscissa | same at 0.02 | same at 0.3 |\n']);
        fprintf(fid, '|---|---|---|---|---|---|---|---|---|---|---|---|---|---|\n');
        for w = 1:n_net
            for c = 1:n_cond
                s = S{w, c};
                if isempty(s); continue; end
                fprintf(fid, '| %s | %s | %d | %s | %s | %s | %s | [%.2f, %.2f] | %s | %s | %s | %s | %s | %s |\n', ...
                    F.networks{w}, F.cond_names{c}, s.n_seeds, mmm(s.frozen_re, '%.3g'), mmm(s.cont_re, '%.3g'), ...
                    mmm(s.cont_im, '%.3g'), mmm(s.cont_ov, '%.2f'), min(s.cont_ov_all), max(s.cont_ov_all), ...
                    mmm(s.cont_xfrac, '%.2f'), mmm(s.n_pos, '%.3g'), mmm(s.frac_unstable, '%.2f'), ...
                    mmm(s.abscissa, '%.3g'), mmm(s.same_lo, '%.2f'), mmm(s.same_hi, '%.2f'));
            end
        end
        if F.n_failed > 0
            fprintf(fid, '\n%d run(s) of these networks did not finish and are not in the numbers.\n', F.n_failed);
        end
        clear closer
        out.files{end + 1} = table_name;
    end
end
for w = 1:n_net
    for c = 1:n_cond
        if isempty(S{w, c}); continue; end
        vprintf(cfg.verbose, 'verbose', '%s | %s: continuation %s %+si 1/s, overlap %s\n', F.networks{w}, F.cond_names{c}, ...
            mmm(S{w, c}.cont_re, '%.3g'), mmm(S{w, c}.cont_im, '%.3g'), mmm(S{w, c}.cont_ov, '%.2f'));
    end
end
end

%% ------------------------------------------------------------------------
function x_top = offscale_arrows(ax, m, re_lim, im_lim, r, k, ms, face, lw)
% Arrows for the marks m that lie outside the window: beyond the left or
% right edge, a triangle pointing that way at the mark's height (kept
% inside the window); else beyond the top or bottom, one at the mark's real
% part. k radii r inside the edge, so that the open and the filled arrow of
% one mode stand side by side. Marks at one place give one arrow.
clampy = @(y) min(max(y, im_lim(1) + r), im_lim(2) - r);
side = {real(m) < re_lim(1), '<', @(z) [repmat(re_lim(1) + k * r, numel(z), 1), clampy(imag(z(:)))]; ...
    real(m) > re_lim(2), '>', @(z) [repmat(re_lim(2) - k * r, numel(z), 1), clampy(imag(z(:)))]; ...
    real(m) >= re_lim(1) & real(m) <= re_lim(2) & imag(m) > im_lim(2), '^', @(z) [real(z(:)), repmat(im_lim(2) - k * r, numel(z), 1)]; ...
    real(m) >= re_lim(1) & real(m) <= re_lim(2) & imag(m) < im_lim(1), 'v', @(z) [real(z(:)), repmat(im_lim(1) + k * r, numel(z), 1)]};
x_top = zeros(0, 1);                                    % where the arrows at the top edge are (the Im name is up there)
for q = 1:size(side, 1)
    if ~any(side{q, 1}); continue; end
    xy = unique(round(side{q, 3}(m(side{q, 1})), 6), 'rows');
    if side{q, 2} == '^'; x_top = xy(:, 1); end
    plot(ax, xy(:, 1), xy(:, 2), side{q, 2}, 'MarkerSize', ms, 'MarkerFaceColor', face, 'MarkerEdgeColor', 'k', ...
        'LineWidth', lw, 'Clipping', 'off', 'Tag', 'slow_variables_offscale');
end
end

function [hidden_re, hidden_im] = covered_ticks(g, z, mark_size, fs, units_per_inch)
% The ticks whose LABEL an open or filled circle would lie on. The label
% boxes are those of complex_plane_axes: under the real axis, centered on
% the tick; left of the imaginary axis, centered on the tick's height.
% Sizes from the font (a digit is about 0.56 em wide), a little generous,
% plus the marker's radius. (fig_outlier_plane does the same for its dots
% and diamonds.)
pt = units_per_inch / 72;                            % one point, in axis units
tl = 0.018 * diff(g.y_lim);                          % complex_plane_axes' tick length
z = z(isfinite(z));
x = real(z); y = imag(z);                            % no break in this figure: the plotted x is the real part
r = (mark_size / 2 + 1 + 1.5) * pt;                  % the marker, its edge and 1.5 pt of clearance
label_w = @(t) 0.56 * fs * pt * (numel(sprintf('%g', abs(t))) + (t < 0));
label_h = 0.85 * fs * pt;
top = -1.5 * tl - 0.1 * fs * pt;                     % the glyphs begin a little under the top of the text box
hidden_re = [];
for t = g.re_ticks
    if any(abs(x - t) <= label_w(t) / 2 + r & y <= top + r & y >= top - label_h - r)
        hidden_re(end + 1) = t; %#ok<AGROW>
    end
end
hidden_im = [];
for t = g.im_ticks
    if any(x <= -1.6 * tl + r & x >= -1.6 * tl - label_w(t) - r & abs(y - t) <= label_h / 2 + r)
        hidden_im(end + 1) = t; %#ok<AGROW>
    end
end
end

function s = hidden_ticks_text(g)
% The sidecar's sentence on the ticks left out.
if isempty(g.hidden_re_ticks) && isempty(g.hidden_im_ticks)
    s = 'No tick was left out under a mark.';
    return;
end
parts = {};
if ~isempty(g.hidden_re_ticks); parts{end + 1} = ['on the real axis at ' strjoin(compose('%g', g.hidden_re_ticks), ', ') ' 1/s']; end
if ~isempty(g.hidden_im_ticks); parts{end + 1} = ['on the imaginary axis at ' strjoin(compose('%g', g.hidden_im_ticks), ', ') ' 1/s']; end
s = ['TICKS PASSED OVER, in every panel, because an open or filled circle of a panel that carries the tick labels ' ...
    'comes near where the label would be: ' strjoin(parts, ' and ') '; the largest clear tick is drawn. The window is unchanged.'];
end

function z = with_conjugates(z)
% The conjugate of each complex eigenvalue appended; a real one (|Im| below
% 1e-9 of the larger of its modulus and 1) is kept once, on the real axis.
z = z(:).';
z = z(isfinite(z));
is_real = abs(imag(z)) <= 1e-9 * max(abs(z), 1);
z(is_real) = real(z(is_real));
z = [z, conj(z(~is_real))];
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

function sz = text_inches(strs, fs)
% The width and height, in inches, of each string set at fs points (tex), one row each.
f = figure('Visible', 'off', 'Units', 'inches', 'Position', [0 0 4 2]);
cleaner = onCleanup(@() close(f));
ax = axes(f, 'Units', 'inches', 'Position', [0 0 4 2], 'Visible', 'off');
sz = zeros(numel(strs), 2);
for k = 1:numel(strs)
    h = text(ax, 0, 0, strs{k}, 'FontSize', fs, 'Interpreter', 'tex', 'Units', 'inches');
    e = h.Extent; sz(k, :) = e(3:4);
end
end
