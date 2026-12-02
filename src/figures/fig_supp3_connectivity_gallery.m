function out = fig_supp3_connectivity_gallery(cfg)
% FIG_SUPP3_CONNECTIVITY_GALLERY Supplementary S3: a gallery of connectivity structures, each a weight image above its equal-gain spectrum.
%
%   out = FIG_SUPP3_CONNECTIVITY_GALLERY('run_dir', d)
%   out = FIG_SUPP3_CONNECTIVITY_GALLERY('run_dir', d, 'n_cols', 4)
%
% S3 of the figure plan (future registry name fig_supp3_grouped; Plan 2,
% package B): extends Figure 1A and names the structures S7 uses. Reads the
% gallery the opt-in stage concept_examples saved (cx_load; structure
% only, nothing was simulated for it); errors when the run directory does
% not hold the stage or the stage has no gallery; simulates nothing.
%
% One tile per structure, in the stage's order, n_cols per row:
%   top     the structure as a SUM of two matrices (Tom, 2026-11-22), on a
%           representative 30 x 30 piece of the network (weight_image_sample,
%           draw_weight_image): left the balanced matrix of the network's
%           own draw (E columns red, I columns blue, absent connections
%           white, one color range for every tile: w_clim, default the 95th
%           percentile of the nonzero |w| of all pieces), a plus sign, and
%           right the matrix the structure ADDED, from the construction (the
%           stage's added_part: the block-mean shift on the network's own
%           connections, or the low-rank term), on a color range of its
%           own (its largest |entry| on the piece; the table gives it), so
%           that it can be seen. A tile to which nothing was added (the
%           balanced network; the local outlier, which is a draw of the
%           balanced ensemble chosen for its outlier) shows one image.
%   bottom  the eigenvalues of J = (-I + W)/tau_d with every gain 1, in
%           1/s (complex_plane_axes: axes through the origin, 1:1, ONE
%           window and scale for every tile, the imaginary axis the
%           stability boundary, ticks outside the bulk only), the bulk
%           circle in gray; as in Figure 1, eigenvalues left of the
%           boundary gray, right of it black, and an outlier far to the
%           right (farther from -1/tau_d than R/tau_d + 0.2 of the largest
%           radius, and right of the bulk's edge) larger and green. The
%           window holds every eigenvalue on the left (no left
%           break); eigenvalues far to the right (beyond c0 + far_factor
%           radii) are drawn beyond a break, the far segment placed for the
%           tile that has them and left empty in the others.
%   traces  (Plan 4, package O4, FD-059: the unadapted activity of the
%           old Figure 1, panel C, moves here) under the spectrum of every
%           network the stage RAN, i.e. its examples: the dendritic
%           potential x_i of n_E E and n_I I neurons of the run without
%           adaptation over t_window (draw_dendritic_traces), E red and I
%           blue; one y range for the networks whose traces fit within 1.5
%           times the median span, a range of its own for one that does not
%           (the runaway); a time scale bar under the first. The gallery
%           itself is structure only (nothing was run for it), so an
%           example is placed on the gallery tile of the SAME network (same
%           name, weight seed and level of chaos, and the same eigenvalues),
%           and an example with no such tile (the reference at gain 0.15,
%           the strong rotating mode) gets a tile of its own, drawn as the
%           others. The tiles with traces come first, in the examples'
%           order, then the rest of the gallery in the stage's order; a row
%           of tiles without traces takes no room for them. traces = false
%           draws the gallery alone, as before.
% The tile's title names the structure (cfg.titles, one per tile in the
% order drawn, or by key).
%
% Writes Fig_Supp3_Connectivity_Gallery.{png,svg,fig} and its _table.md.
%
% See also: concept_examples_stage_plan, cx_load, fig_main1_concept_networks,
%           draw_weight_image, complex_plane_axes, draw_dendritic_traces

arguments
    cfg.verbose     (1,:) char    = 'minimal'
    cfg.data_file   (1,:) char    = ''
    cfg.out_dir     (1,:) char    = ''
    cfg.save        (1,1) logical = true
    cfg.visible     (1,1) logical = true
    cfg.run_dir     (1,:) char    = ''
    cfg.preset_name (1,:) char    = ''    % unused; the preset is recorded in the stage's file
    cfg.titles                    = {}
    cfg.n_cols (1,1) double       = 4
    cfg.w_clim double             = []
    cfg.far_factor (1,1) double   = 2.4   % eigenvalues right of center + far_factor * largest radius go beyond the break
    cfg.tick_step double          = 100
    cfg.re_tick_candidates double = [-150 100 250]   % per tile, those outside its bulk and inside its window are drawn
    cfg.im_tick_candidates double = [-75 75]
    cfg.dot_size (1,1) double     = 5
    cfg.outlier_size (1,1) double = 30
    cfg.left_gray (1,1) double    = 0.62      % gray level of the eigenvalues left of the boundary
    cfg.outlier_color (1,3) double = [0 0.6 0] % an outlier far to the right
    cfg.fig_width double          = []    % inches; [] (the default): manuscript_style's canvas_w
    cfg.image_size (1,1) double   = 0.85  % inches, each of the two images of a tile
    cfg.plus_w (1,1) double       = 0.3   % inches between the two images, for the plus sign
    cfg.traces (1,1) logical      = true  % the unadapted runs of the stage's examples under their tiles
    cfg.t_window (1,2) double     = [0 6] % s, the traces' window
    cfg.n_E (1,1) double          = 4     % E neurons per trace panel
    cfg.n_I (1,1) double          = 4     % I neurons per trace panel
    cfg.scale_bar_s (1,1) double  = 2     % s, the time scale bar under the first trace panel
    cfg.trace_h (1,1) double      = 1.3   % inches, a trace panel's height
end

setup_paths();
out_dir = default_out_dir(cfg.out_dir, mfilename('fullpath'));
C = cx_load(cfg.run_dir, cfg.data_file, 'fig_supp3_connectivity_gallery');
if isempty(C.gallery)
    error('fig_supp3_connectivity_gallery:NoGallery', 'The stage file %s holds no gallery.', C.file);
end
if ~isfield(C.gallery, 'added_part')
    error('fig_supp3_connectivity_gallery:NoAddedPart', ['The stage file %s predates the added matrices ' ...
        '(added_part, 2026-11-22); run the concept_examples stage again.'], C.file);
end
[X, ex_of, titles] = gallery_tiles(C, cfg.traces);
m = numel(X);
st = manuscript_style();
fs = st.tick_fs;
gray = [0.55 0.55 0.55];                    % the bulk circle
col_left = cfg.left_gray * [1 1 1];
col_right = [0 0 0];
if ~isempty(cfg.titles)
    if numel(cfg.titles) ~= m
        error('fig_supp3_connectivity_gallery:Titles', 'titles has %d entries for %d tiles.', numel(cfg.titles), m);
    end
    titles = cellstr(cfg.titles);
end

%% One window for every tile
c0 = X(1).center;
if any(abs([X.center] - c0) > 1e-12)
    error('fig_supp3_connectivity_gallery:Centers', 'The structures have different tau_d; one window does not fit them.');
end
rad_max = max([X.R_rate]);
far_cut = c0 + cfg.far_factor * rad_max;
z_all = vertcat(X.ev);
z_main = z_all(real(z_all) <= far_cut);
pad = 0.1 * rad_max;
re_lim = [min(min(real(z_main)), c0 - rad_max) - pad, max(max(real(z_main)), c0 + rad_max) + pad];
re_lim(2) = max(re_lim(2), 0.15 * rad_max);
if ~isempty(cfg.re_tick_candidates); re_lim(2) = max(re_lim(2), max(cfg.re_tick_candidates(cfg.re_tick_candidates <= far_cut)) + 0.05 * rad_max); end
im_lim = [-1 1] * (max(max(abs(imag(z_all))), rad_max) + pad);
far = cell(1, m);
z_far = z_all(real(z_all) > far_cut);
far_w = 0.7 * rad_max;
if ~isempty(z_far) && max(real(z_far)) - min(real(z_far)) > 0.8 * far_w
    far_w = max(real(z_far)) - min(real(z_far)) + 0.3 * rad_max;
end
for k = 1:m
    z = X(k).ev(real(X(k).ev) > far_cut);
    if isempty(z); continue; end
    mid = mean([min(real(z)), max(real(z))]);
    f1 = max(re_lim(2) + 1e-6 * rad_max, mid - far_w / 2);
    far{k} = [f1, f1 + far_w];
end
has_far = ~cellfun(@isempty, far);
proto_far = [];
if any(has_far); proto_far = far{find(has_far, 1)}; end
geom_args = {'re_lim', re_lim, 'im_lim', im_lim, 'tick_step', cfg.tick_step, 'font_size', fs, 'line_width', st.axis_lw};
if ~isempty(proto_far); geom_args = [geom_args, {'gap', 0.12 * rad_max}]; end
g = complex_plane_axes([], geom_args{:}, 'far_lim', proto_far);

%% Layout (inches)
nc = min(cfg.n_cols, m);
nr = ceil(m / nc);
has_tr = ex_of > 0;
row_tr = arrayfun(@(r) any(has_tr((r - 1) * nc + 1:min(r * nc, m))), 1:nr);   % a row with traces
W_in = cfg.fig_width;
if isempty(W_in); W_in = st.canvas_w; end
left = 0.05; right = 0; col_gap = 0.2;     % the drawing fills the canvas (the axes boxes are wider than their axis lines)
tr_inset = 0.45;                            % a trace panel starts this far right of its tile, for its tick labels
if any(has_tr); left = 0.8; right = 0.05; end   % and the first one's two-line axis name left of them
pw = (W_in - left - right - (nc - 1) * col_gap) / nc;
ph = pw * diff(g.y_lim) / diff(g.x_lim);
half_h = 0.5 * st.tick_fs / 72 * diff(g.y_lim) / ph;   % half the height of a tick label, in 1/s
img = min(cfg.image_size, (pw - cfg.plus_w) / 2);
pair_w = 2 * img + cfg.plus_w;
title_h = 0.35; gap_is = 0.2; row_gap = 0.3; top = 0.15; bottom = 0.45;
gap_tr = 0.3; bar_h = 0.35;                % above a trace panel; under it, the time scale bar
tile_h = title_h + img + gap_is + ph;
row_h = tile_h + row_tr * (gap_tr + cfg.trace_h + bar_h);
row_top = top + [0, cumsum(row_h(1:end - 1) + row_gap)];   % inches from the top of the canvas
H_in = top + sum(row_h) + (nr - 1) * row_gap + bottom - row_tr(end) * bar_h;   % the scale bar is under the first trace row only
if H_in > st.canvas_max_h
    warning('fig_supp3_connectivity_gallery:Tall', 'The gallery is %.2f in tall, over canvas_max_h (%.2f in).', ...
        H_in, st.canvas_max_h);
end
vis = 'on'; if ~cfg.visible; vis = 'off'; end
fig = figure('Color', 'w', 'Units', 'inches', 'Position', [0.5 0.5 W_in H_in], 'Visible', vis, ...
    'PaperPositionMode', 'auto');

w_clim = cfg.w_clim;
if isempty(w_clim)
    v = [];
    for k = 1:m; s = X(k).sample.W; v = [v; abs(s(s ~= 0))]; end %#ok<AGROW>
    w_clim = prctile(v, 95);
end
th = linspace(0, 2 * pi, 361);
n_out = zeros(1, m);
add_clim = zeros(1, m);
ax_img = gobjects(1, m); ax_add = gobjects(1, m); ax_spec = gobjects(1, m);
for k = 1:m
    r = ceil(k / nc); c = k - (r - 1) * nc;
    x0 = left + (c - 1) * (pw + col_gap);
    y_top = H_in - row_top(r) - title_h;
    a = X(k).added_part;
    add_clim(k) = max(abs(a.W(:)));
    % The tile's title over the whole image row, on an axes of its own.
    ax_t = axes(fig, 'Units', 'inches', 'Position', [x0 + (pw - pair_w) / 2, y_top - img, pair_w, img], ...
        'XLim', [0 pair_w], 'YLim', [0 img], 'Visible', 'off', 'Tag', 'tile_title');
    title(ax_t, titles{k}, 'FontSize', st.title_fs, 'FontWeight', 'normal', 'Color', 'k', 'Visible', 'on');
    if add_clim(k) > 0
        % balanced + added
        ax_img(k) = axes(fig, 'Units', 'inches', 'Position', [x0 + (pw - pair_w) / 2, y_top - img, img, img]);
        draw_weight_image(ax_img(k), a.base_W, X(k).sample.type, w_clim, 'divider', true, 'line_width', st.axis_lw);
        text(ax_t, pair_w / 2, img / 2, '+', 'FontSize', st.title_fs, 'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'middle', 'Tag', 'plus');
        ax_add(k) = axes(fig, 'Units', 'inches', 'Position', [x0 + (pw + pair_w) / 2 - img, y_top - img, img, img], ...
            'Tag', 'added');
        draw_weight_image(ax_add(k), a.W, X(k).sample.type, add_clim(k), 'divider', true, 'line_width', st.axis_lw);
    else
        % nothing added: the matrix itself
        ax_img(k) = axes(fig, 'Units', 'inches', 'Position', [x0 + (pw - img) / 2, y_top - img, img, img]);
        draw_weight_image(ax_img(k), X(k).sample.W, X(k).sample.type, w_clim, 'divider', true, 'line_width', st.axis_lw);
    end

    ax = axes(fig, 'Units', 'inches', 'Position', [x0, y_top - img - gap_is - ph, pw, ph]);
    ax_spec(k) = ax;
    args = [geom_args, {'bulk_center', X(k).center, 'bulk_radius', 1.15 * X(k).R_rate}];
    if ~isempty(proto_far)
        if has_far(k)
            args = [args, {'far_lim', far{k}}]; %#ok<AGROW>
        else
            args = [args, {'far_lim', proto_far, 'draw_far', false}]; %#ok<AGROW>
        end
    end
    names = {'re_label', '', 'im_label', ''};
    if k == 1; names{2} = 'Re (s^{-1})'; end    % the names once, on a tile with nothing at its right end
    if k == 1; names{4} = 'Im (s^{-1})'; end
    args = [args, tick_args(cfg, X(k), re_lim, far{k}, im_lim, half_h)]; %#ok<AGROW>
    cp = complex_plane_axes(ax, args{:}, names{:});
    % Axis names at label_fs (complex_plane_axes sets one font size). Its
    % texts are hidden handles, which findobj misses, and the Re name under
    % the ticks is the cell {' ', name}: so through cp.handles.
    for hx = reshape(cp.handles(isgraphics(cp.handles, 'text')), 1, [])
        s = hx.String; if iscell(s); s = s{end}; end
        if ~isempty(s) && any(strcmp(s, names([2 4]))); hx.FontSize = st.label_fs; end
        % Off the tick labels and the bulk: the Re name to the end of the
        % tile's empty far segment, off the Im tick label under the axis;
        % the Im name level with the top of its axis, above the bulk.
        if k == 1 && iscell(hx.String) && strcmp(s, names{2}); hx.Position(1) = cp.x_lim(2); end
        if k == 1 && ~iscell(hx.String) && strcmp(s, names{4}); hx.VerticalAlignment = 'middle'; end
    end
    plot(ax, cp.x(X(k).center + X(k).R_rate * cos(th)), X(k).R_rate * sin(th), '-', 'Color', gray, 'LineWidth', 1.25);
    z = X(k).ev;
    % gray left of the boundary, black right of it, an outlier far to the right larger and green
    is_out = abs(z - X(k).center) > X(k).R_rate + 0.2 * rad_max & real(z) > X(k).center + X(k).R_rate;
    n_out(k) = nnz(is_out);
    if any(cp.in_break(real(z)))
        error('fig_supp3_connectivity_gallery:InBreak', 'Tile %d (%s) has an eigenvalue in the removed stretch.', k, X(k).key);
    end
    crossed = real(z) > 0;
    zl = z(~is_out & ~crossed); zr = z(~is_out & crossed); zo = z(is_out);
    scatter(ax, cp.x(real(zl)), imag(zl), cfg.dot_size, col_left, 'filled', 'MarkerEdgeColor', 'none', 'Tag', 'eig_left');
    scatter(ax, cp.x(real(zr)), imag(zr), cfg.dot_size, col_right, 'filled', 'MarkerEdgeColor', 'none', 'Tag', 'eig_crossed');
    scatter(ax, cp.x(real(zo)), imag(zo), cfg.outlier_size, cfg.outlier_color, 'filled', 'MarkerEdgeColor', 'none', ...
        'Tag', 'eig_outlier');
    set(ax, 'XLim', cp.x_lim, 'YLim', cp.y_lim);
end

%% The unadapted traces, under the spectra of the networks the stage ran
ax_tr = gobjects(1, m);
y_lims = nan(m, 2);
k_tr = find(has_tr);
if ~isempty(k_tr)
    EX = C.examples;
    spans = zeros(numel(k_tr), 2);
    for j = 1:numel(k_tr)
        spans(j, :) = trace_span(EX(ex_of(k_tr(j))), cfg);
    end
    % one range for the networks whose traces fit within 1.5 times the
    % median span, a range of its own for one that does not (the runaway)
    width = diff(spans, 1, 2);
    own = width > 1.5 * median(width);
    shared = [min(spans(~own, 1)), max(spans(~own, 2))];
    first_in_row = false(1, m);
    for r = find(row_tr); first_in_row(find(has_tr((r - 1) * nc + 1:min(r * nc, m)), 1) + (r - 1) * nc) = true; end
    for j = 1:numel(k_tr)
        k = k_tr(j);
        r = ceil(k / nc); c = k - (r - 1) * nc;
        x0 = left + (c - 1) * (pw + col_gap);
        y_tr = H_in - row_top(r) - tile_h - gap_tr - cfg.trace_h;
        ax_tr(k) = axes(fig, 'Units', 'inches', 'Position', [x0 + tr_inset, y_tr, pw - tr_inset, cfg.trace_h], 'Tag', 'traces');
        yr = shared; if own(j); yr = spans(j, :); end
        ylab = ''; if first_in_row(k); ylab = {'Dendritic', 'potential x_i'}; end
        bar = 0; if j == 1; bar = cfg.scale_bar_s; end
        e = EX(ex_of(k));
        o = draw_dendritic_traces(ax_tr(k), e.t, e.x_trace, e.trace_type, 't_window', cfg.t_window, 'y_range', yr, ...
            'n_E', cfg.n_E, 'n_I', cfg.n_I, 'y_label', ylab, 'scale_bar_s', bar);
        y_lims(k, :) = o.y_lim;
    end
end

fig_tag = 'Fig_Supp3_Connectivity_Gallery';
out = struct('figs', fig, 'files', {{}}, 'source', C.file, 'window', g, 'far', {far}, 'w_clim', w_clim, ...
    'add_clim', add_clim, 'n_out', n_out, 'titles', {titles}, 'example_of_tile', ex_of, 'y_lims', y_lims, ...
    'height_in', H_in, 'axes', struct('image', ax_img, 'added', ax_add, 'spectrum', ax_spec, 'traces', ax_tr));
if cfg.save
    true_minus_ticks(fig);   % the true minus on every numeric tick label, last before export
    save_figure_stable(out_dir, fig_tag, fig, canvas_export_args());   % the whole canvas, untrimmed
    out.files = existing_outputs(out_dir, fig_tag);
    table_name = [fig_tag '_table.md'];
    fid = fopen(fullfile(out_dir, table_name), 'w');
    if fid > 0
        closer = onCleanup(@() fclose(fid));
        write_table(fid, fig_tag, C, X, titles, g, w_clim, add_clim, rad_max, ex_of, y_lims, cfg);
        clear closer
        out.files{end + 1} = table_name;
    end
end
end

%% ------------------------------------------------------------------------
function [T, ex_of, titles] = gallery_tiles(C, with_traces)
% The tiles in the order drawn, ex_of(k) the example whose run tile k
% shows (0: none), and the titles. Without traces: the gallery as saved.
% With them: each example on the gallery tile of the same network (same
% name, weight seed, level of chaos and eigenvalues), or on a tile of its
% own when the gallery has none; those tiles first, in the examples'
% order, then the rest of the gallery.
G = C.gallery;
g_titles = cx_gallery_names(G);   % the gallery's titles by key, as S7 panel B names them
EX = struct([]);
if with_traces && isfield(C, 'examples'); EX = C.examples; end
if isempty(EX) || ~isfield(EX, 'x_trace')
    T = G; ex_of = zeros(1, numel(G)); titles = g_titles;
    return
end
fn = fieldnames(G);
if ~all(isfield(EX, fn))
    error('fig_supp3_connectivity_gallery:ExampleFields', 'The examples of %s lack gallery fields: %s.', C.file, ...
        strjoin(fn(~isfield(EX, fn)), ', '));
end
EXs = orderfields(rmfield(EX, setdiff(fieldnames(EX), fn)), G);
T = EXs([]); ex_of = []; titles = {};
used = false(1, numel(G));
for j = 1:numel(EX)
    hit = 0;
    for k = find(~used)
        if same_network(EX(j), G(k)); hit = k; break; end
    end
    if hit > 0
        T(end + 1) = G(hit); titles{end + 1} = g_titles{hit}; used(hit) = true; %#ok<AGROW>
    else
        T(end + 1) = EXs(j); titles{end + 1} = example_title(EX(j)); %#ok<AGROW>
    end
    ex_of(end + 1) = j; %#ok<AGROW>
end
T = [T, G(~used)];
titles = [titles, g_titles(~used)];
ex_of = [ex_of, zeros(1, nnz(~used))];
end

function tf = same_network(e, g)
% One network: the same construction and draw, confirmed by its spectrum.
tf = strcmp(e.name, g.name) && isequal(double(e.seed(:)'), double(g.seed(:)')) && e.level_of_chaos == g.level_of_chaos ...
    && numel(e.ev) == numel(g.ev);
if tf
    a = sort(e.ev, 'ComparisonMethod', 'real'); b = sort(g.ev, 'ComparisonMethod', 'real');
    tf = max(abs(a - b)) <= 1e-9 * max(abs(a));
end
end

function t = example_title(e)
% The title of an example the gallery has no tile for: 'Reference' for the
% reference network, 'Strong rotating mode' for Figure 1's oscillation
% example (the rank-two mode at (2.5 +- 1i) R; the gallery's rotating mode
% is at (1.4 +- 1i) R), else the network's label; with its gain when that
% is not 1 ('Reference, gain 0.15').
if strcmp(e.name, 'reference')
    t = 'Reference';
elseif strcmp(e.key, 'oscillation')
    t = 'Strong rotating mode';
else
    t = e.label;
end
if e.level_of_chaos ~= 1; t = sprintf('%s, gain %g', t, e.level_of_chaos); end
end

function s = trace_span(e, cfg)
% [min max] of the traces draw_dendritic_traces draws for example e.
in_w = e.t >= cfg.t_window(1) & e.t <= cfg.t_window(2);
v = e.x_trace([find(e.trace_type == 1, cfg.n_E); find(e.trace_type == 2, cfg.n_I)], in_w);
s = [min(v(:)), max(v(:))];
end

function write_table(fid, fig_tag, C, X, titles, g, w_clim, add_clim, rad_max, ex_of, y_lims, cfg)
fprintf(fid, '# %s\n\n', fig_tag);
fprintf(fid, ['Source: `%s` (stage concept_examples: the gallery, structure only, and the examples, which were ' ...
    'also run). Preset `%s`, condition `%s`.\n\n'], ...
    C.file, C.settings.preset_name, C.settings.condition);
fprintf(fid, ['Top of each tile: a %d x %d piece of the weights (submatrix on half E, half I neurons, image seed %d) ' ...
    'as the balanced matrix of the network''s own draw (color range +-%.4g, every tile) plus the matrix the structure ' ...
    'added (from the construction; color range +- the "Added range" column, per tile). A tile with nothing added ' ...
    'shows the matrix alone. Bottom: the eigenvalues of J = (-I + W)/tau_d with every gain 1 (1/s); gray circle radius ' ...
    'R/tau_d about -1/tau_d; dots gray left of the stability boundary, black right of it; larger and green: an ' ...
    'outlier far to the right (farther from the center than R/tau_d + %.3g 1/s and right of the bulk''s edge). ' ...
    'Window Re [%g, %g], Im [%g, %g] 1/s in every tile.\n\n'], C.settings.n_image, C.settings.n_image, ...
    C.settings.image_seed, w_clim, 0.2 * rad_max, g.re_lim, g.im_lim);
fprintf(fid, ['| Structure | Network | Level of chaos | Weight seed | R/tau_d (1/s) | Eigenvalues clear of the bulk (1/s) | ' ...
    'Added mode (1/s) | Block means x n_pre: K (EE, EI, IE, II) | Added | Shift of each connection (EE, EI, IE, II) | ' ...
    'Added range on the piece | Largest added entry (network) |\n']);
fprintf(fid, '|---|---|---|---|---|---|---|---|---|---|---|---|\n');
for k = 1:numel(X)
    x = X(k);
    z = x.ev(abs(x.ev - x.center) > x.R_rate + 0.2 * rad_max);
    z = z(imag(z) >= 0);
    zs = strjoin(arrayfun(@(v) sprintf('%.1f%+.1fi', real(v), imag(v)), z(:)', 'UniformOutput', false), ', ');
    if isempty(zs); zs = 'none'; end
    lr = '';
    if ~isnan(x.lowrank_rate); lr = sprintf('%.1f%+.1fi', real(x.lowrank_rate), imag(x.lowrank_rate)); end
    a = x.added_part;
    dm = a.delta_mu;
    fprintf(fid, ['| %s | `%s` (%s) | %g | [%d %d] | %.2f | %s | %s | %.2f, %.2f, %.2f, %.2f | %s | %.4f, %.4f, %.4f, %.4f | ' ...
        '%.4g | %.4g |\n'], titles{k}, x.name, x.label, x.level_of_chaos, x.seed, x.R_rate, zs, lr, x.K_struct(1, 1), ...
        x.K_struct(1, 2), x.K_struct(2, 1), x.K_struct(2, 2), a.kind, dm(1, 1), dm(1, 2), dm(2, 1), dm(2, 2), add_clim(k), a.max_abs);
end
fprintf(fid, ['\nOnly the upper half-plane member of a conjugate pair is listed. K is (post, pre), the structural mean ' ...
    'matrix of ospec_weight_stats (realized block mean, zeros included, times the presynaptic count). Added: ' ...
    '"blockmean" is the change of the block means applied to every existing connection of the block (the sparsity ' ...
    'mask and the random part are the same draw as the balanced matrix); "lowrank" is the added term U G U'' ' ...
    '(dense, every pair); "none": nothing was put in (the local outlier is a draw of the balanced ensemble, chosen ' ...
    'because it has an outlier). The shift is (post, pre): EI is I-to-E.\n']);
k_tr = find(ex_of > 0);
if isempty(k_tr); return; end
EX = C.examples;
fprintf(fid, ['\n## The unadapted runs (traces under the spectra)\n\n' ...
    'Under the spectrum of each network that the stage ran: the dendritic potential x_i of the first %d E (red) and ' ...
    'the first %d I (blue) neurons of the network WITHOUT ADAPTATION (condition `%s`: no spike-frequency adaptation, ' ...
    'no depression or facilitation), t in [%g, %g] s of a %g s run from the class''s initial state with the ' ...
    'preset''s noise (the class''s %s integrator at %g Hz, sampled every %g s), with every gain 1 unless the title ' ...
    'gives another. One y range for the networks whose traces fit within 1.5 times the median span, a range of ' ...
    'its own for one that does not; the time scale bar is %g s. The weights are drawn with the weight seeds below ' ...
    '(rng_seeds; the noise from the class''s default noise seed, which follows rng_seeds), the same seeds as the ' ...
    'tile''s matrix and spectrum. The gallery is structure only, so a run is shown on the gallery tile of the same ' ...
    'network (same name, weight seed, level of chaos and eigenvalues); the stage''s other examples have tiles of ' ...
    'their own, drawn as the rest: "Reference, gain 0.15" is the reference matrix times 0.15 and "Strong ' ...
    'rotating mode" the reference plus a rank-two term placed at (2.5 +- 1i) R (the gallery''s rotating mode is ' ...
    'at (1.4 +- 1i) R).\n\n'], cfg.n_E, cfg.n_I, C.settings.condition, cfg.t_window, C.settings.T, ...
    C.settings.ode_solver, C.settings.fs, C.settings.dt_sample, cfg.scale_bar_s);
fprintf(fid, ['| Tile | Example | Network | Level of chaos | Weight seed | Neurons shown (index) | y range | ' ...
    'Mean rate E | Mean rate I | At the floor | At the ceiling | SD of x | lambda_1 (1/s) | over (s) |\n']);
fprintf(fid, '|---|---|---|---|---|---|---|---|---|---|---|---|---|---|\n');
for k = k_tr
    e = EX(ex_of(k));
    idx = [e.trace_idx(find(e.trace_type == 1, cfg.n_E)); e.trace_idx(find(e.trace_type == 2, cfg.n_I))];
    fprintf(fid, '| %s | %s | `%s` | %g | [%d %d] | %s | [%g, %g] | %.3f | %.3f | %.2f | %.2f | %.3f | %+.2f | [%g, %g] |\n', ...
        titles{k}, e.key, e.name, e.level_of_chaos, e.seed, mat2str(idx'), y_lims(k, :), e.mean_rate_E, e.mean_rate_I, ...
        e.frac_floor, e.frac_ceiling, e.x_sd, e.LLE, e.lya_interval);
end
fprintf(fid, ['\nMeans, floor and ceiling fractions (rate below 1e-6 or above 1 - 1e-6, over neurons and samples) ' ...
    'and the SD of x (per neuron over time, averaged) are over the second half of the run. lambda_1: the ' ...
    'class''s Benettin estimate.\n']);
end

function a = tick_args(cfg, x, re_lim, far_k, im_lim, half_h)
% The candidate ticks that fall outside this tile's bulk (1.15 radii, as
% its clear interval) and inside its window; [] leaves complex_plane_axes'
% multiples. A tick whose LABEL an eigenvalue clear of the bulk would sit on
% is not drawn in that tile. The label of a tick on the imaginary axis is
% left of the axis and the label of a tick on the real axis below it, so the
% spot is a box on that side of the tick, in units of the tile's radius
% (the fonts are fixed and the window is about six radii wide). Until
% 2026-11-22 only eigenvalues within 0.35 radii of the imaginary axis
% counted, on either side: a conjugate pair at -21 +- 81i 1/s (0.44 radii
% left, where the label is) sat on the '75' and '-75' of its tile.
a = {};
R = x.R_rate;
clear_re = x.center + [-1 1] * 1.15 * R;
clear_im = [-1 1] * max(1.15 * R, R + 1.1 * half_h);   % the label is about 2 half_h tall: its lower edge clears the circle (E-I loop, R 64.6: its 75 sat on the circle)
marked = x.ev(abs(x.ev - x.center) > 1.05 * R);
if ~isempty(cfg.re_tick_candidates)
    t = cfg.re_tick_candidates;
    ok = (t <= clear_re(1) | t >= clear_re(2)) & t >= re_lim(1) & t <= re_lim(2) & t ~= 0;
    if ~isempty(far_k); ok = (ok & t <= re_lim(2) - 0.4 * R) | (t >= far_k(1) & t <= far_k(2)); end   % no main tick against the break
    for j = 1:numel(t)       % the label: below the axis, about a radius wide
        if any(abs(real(marked) - t(j)) < 0.6 * R & imag(marked) < -0.04 * R & imag(marked) > -0.75 * R); ok(j) = false; end
    end
    a = [a, {'re_ticks', t(ok)}];
end
if ~isempty(cfg.im_tick_candidates)
    t = cfg.im_tick_candidates;
    ok = (t <= clear_im(1) | t >= clear_im(2)) & t >= im_lim(1) & t <= im_lim(2) & t ~= 0;
    for j = 1:numel(t)       % the label: left of the axis, about a radius wide
        if any(real(marked) > -1.1 * R & real(marked) < 0.3 * R & abs(imag(marked) - t(j)) < 0.3 * R); ok(j) = false; end
    end
    a = [a, {'im_ticks', t(ok), 'im_clear', clear_im}];   % im_clear too: with no tick left the default multiples would bring 75 back
end
end
