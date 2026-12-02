function out = draw_dendritic_traces(ax, t, x, type, opts)
% DRAW_DENDRITIC_TRACES The dendritic potential x_i of a few E and I neurons over a time window, on one axes.
%
%   out = DRAW_DENDRITIC_TRACES(ax, t, x, type)
%   out = DRAW_DENDRITIC_TRACES(ax, t, x, type, 't_window', [0 6], 'y_range', [-10 10], ...
%             'y_label', {'Dendritic', 'potential x_i'}, 'scale_bar_s', 2)
%
%   ax    the axes to draw into (held on)
%   t     1 x nt, s
%   x     k x nt, the potentials of the kept neurons (the concept_examples
%         stage's x_trace)
%   type  k x 1, 1 for an E neuron and 2 for an I neuron (its trace_type)
%
% Draws the first n_E E and the first n_I I traces in the window, E in
% E_color and I in I_color of manuscript_style (pure red, blue), E first.
% The y range is y_range rounded out to a round step (the traces' own span
% when y_range is empty), with at most four ticks; the time axis is hidden,
% and when scale_bar_s > 0 a time scale bar of that length is drawn under
% the axes at the window's start, labeled '<s> s'. y_label (char or a cell
% of lines, TeX) at label_fs when not empty.
%
%   out.y_lim   the y range drawn
%   out.span    [min max] of the traces drawn in the window
%   out.lines   the line handles, E then I
%
% Written for the connectivity gallery S3 (fig_supp3_connectivity_gallery,
% Plan 4 package O4). Figure 1's own row C (fig_main1_concept_networks)
% draws the same quantity with its own code and colormap shades and is
% left as it was.
%
% See also: fig_supp3_connectivity_gallery, cx_load, manuscript_style

arguments
    ax (1,1)
    t (1,:) double
    x (:,:) double
    type (:,1) double
    opts.t_window (1,2) double     = [t(1), t(end)]
    opts.y_range double            = []
    opts.n_E (1,1) double          = 4
    opts.n_I (1,1) double          = 4
    opts.y_label                   = ''
    opts.scale_bar_s (1,1) double  = 0
    opts.line_width (1,1) double   = 0.8
end

if size(x, 2) ~= numel(t) || size(x, 1) ~= numel(type)
    error('draw_dendritic_traces:Size', 'x is %d x %d for %d times and %d types.', size(x), numel(t), numel(type));
end
in_w = t >= opts.t_window(1) & t <= opts.t_window(2);
if ~any(in_w)
    error('draw_dendritic_traces:Window', 't_window [%g %g] s lies outside the trace (%g to %g s).', ...
        opts.t_window, t(1), t(end));
end
st = manuscript_style();
iE = find(type == 1, opts.n_E);
iI = find(type == 2, opts.n_I);
v = x([iE; iI], in_w);
out.span = [min(v(:)), max(v(:))];
hold(ax, 'on');
tt = t(in_w);
out.lines = gobjects(0);
for j = 1:numel(iE)
    out.lines(end + 1) = plot(ax, tt, x(iE(j), in_w), '-', 'Color', st.E_color, 'LineWidth', opts.line_width, 'Tag', 'trace_E');
end
for j = 1:numel(iI)
    out.lines(end + 1) = plot(ax, tt, x(iI(j), in_w), '-', 'Color', st.I_color, 'LineWidth', opts.line_width, 'Tag', 'trace_I');
end
yr = opts.y_range;
if isempty(yr); yr = out.span; end
yl = nice_lim(yr);
out.y_lim = yl;
set(ax, 'XLim', opts.t_window, 'YLim', yl, 'FontSize', st.tick_fs, 'LineWidth', st.axis_lw, 'Box', 'off', ...
    'TickDir', 'out', 'YTick', nice_ticks(yl), 'Color', 'none');
ax.XAxis.Visible = 'off';
if ~isempty(opts.y_label)
    ylabel(ax, opts.y_label, 'FontSize', st.label_fs, 'Interpreter', 'tex');
end
if opts.scale_bar_s > 0
    xb = opts.t_window(1) + [0 opts.scale_bar_s];
    yb = yl(1) - 0.08 * diff(yl);
    plot(ax, xb, [yb yb], 'k-', 'LineWidth', 2.5, 'Clipping', 'off', 'Tag', 'time_scale_bar');
    text(ax, mean(xb), yb - 0.04 * diff(yl), sprintf('%g s', opts.scale_bar_s), 'FontSize', st.tick_fs, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'Tag', 'time_scale_label');
end
end

%% ------------------------------------------------------------------------
function yl = nice_lim(yl)
step = nice_step(diff(yl) / 4);
yl = [floor(yl(1) / step) * step, ceil(yl(2) / step) * step];
if diff(yl) == 0; yl = yl + [-1 1]; end
end

function t = nice_ticks(yl)
% The finest round step (1, 2 or 5 times a power of ten) that gives at most
% four ticks.
step = nice_step(diff(yl) / 4);
t = (ceil(yl(1) / step):floor(yl(2) / step)) * step;
while numel(t) > 4
    p = 10 ^ floor(log10(step)); q = round(step / p);
    if q < 2; step = 2 * p; elseif q < 5; step = 5 * p; else; step = 10 * p; end
    t = (ceil(yl(1) / step):floor(yl(2) / step)) * step;
end
end

function s = nice_step(raw)
if ~(raw > 0); s = 1; return; end
p = 10 ^ floor(log10(raw));
q = raw / p;
if q >= 5; s = 5 * p; elseif q >= 2; s = 2 * p; else; s = p; end
end
