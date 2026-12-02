function H = draw_network_schematic(ax, center, radius, opts)
% DRAW_NETWORK_SCHEMATIC A recurrent excitatory/inhibitory network as a small diagram: neurons on a ring, connections colored by the presynaptic type.
%
%   H = DRAW_NETWORK_SCHEMATIC(ax, center, radius)
%   H = DRAW_NETWORK_SCHEMATIC(ax, center, radius, 'e_width', 2.5, 'i_width', 0.6)
%
%   ax      an axes whose two data units have the same length on the page
%           (see schematic_arrow)
%   center  [x y] of the ring, data units
%   radius  of the ring through the neurons' centers, data units
%
%   n_E, n_I     (5, 2) neurons of each type; the I neurons are spread
%                evenly around the ring
%   e_width, i_width   (1.5, 1.5) points: the line width of the connections
%                FROM an E and from an I neuron. This is how the diagram
%                says weak (thin), strong (thick) or imbalanced (E thick,
%                I thin) structural connectivity.
%   offsets      ([2 3]) every neuron projects to the neurons this many
%                places further round the ring (a fixed, regular pattern:
%                the diagram is the same on every call)
%   bend         (0.35) how far a connection bows toward the ring's center
%                (0 straight, 1 through the center)
%   node_radius  ([] = 0.17 radius) data units
%   heads        (true) E connections end in an arrowhead, I connections in
%                a dot (schematic_arrow); false: plain lines, for a diagram
%                too small for them
%   head_size    ([] = 0.2 radius) data units
%   E_color, I_color   ([] = manuscript_style's E_color and I_color)
%   start_angle  (90) degrees, where the first neuron sits
%   tag          ('net') prefix of the Tags: <tag>_node_E, <tag>_node_I,
%                <tag>_edge_E, <tag>_edge_I
%
%   H.nodes   1 x n patches;  H.edges   1 x m lines;  H.heads
%   H.xy      n x 2, the neurons' centers;  H.type   1 x n (1 E, 2 I)
%   H.pairs   m x 2, [from to] of every connection
%
% A diagram, not a draw of the model's weights: the pattern is regular and
% dense enough to read as "recurrent", nothing more.
%
% See also: schematic_arrow, draw_neuron_adaptation_schematic, fig_main_roadmap

arguments
    ax
    center (1,2) double
    radius (1,1) double {mustBePositive}
    opts.n_E (1,1) double {mustBeInteger, mustBePositive} = 5
    opts.n_I (1,1) double {mustBeInteger, mustBeNonnegative} = 2
    opts.e_width (1,1) double {mustBePositive} = 1.5
    opts.i_width (1,1) double {mustBePositive} = 1.5
    opts.offsets (1,:) double {mustBeInteger, mustBePositive} = [2 3]
    opts.bend (1,1) double = 0.35
    opts.node_radius double = []
    opts.heads (1,1) logical = true
    opts.head_size double = []
    opts.E_color double = []
    opts.I_color double = []
    opts.start_angle (1,1) double = 90
    opts.tag (1,:) char = 'net'
end
st = manuscript_style();
if isempty(opts.E_color); opts.E_color = st.E_color; end
if isempty(opts.I_color); opts.I_color = st.I_color; end
if isempty(opts.node_radius); opts.node_radius = 0.17 * radius; end
if isempty(opts.head_size); opts.head_size = 0.2 * radius; end
colors = [opts.E_color; opts.I_color];
widths = [opts.e_width, opts.i_width];
names = 'EI';

n = opts.n_E + opts.n_I;
type = ones(1, n);
if opts.n_I > 0
    type(round((1:opts.n_I) * n / opts.n_I)) = 2;
end
ang = deg2rad(opts.start_angle) - (0:n - 1) * 2 * pi / n;
xy = center + radius * [cos(ang(:)), sin(ang(:))];

was_held = ishold(ax);
hold(ax, 'on');
pairs = zeros(0, 2);
for i = 1:n
    for d = opts.offsets
        j = mod(i - 1 + d, n) + 1;
        if j ~= i; pairs(end + 1, :) = [i j]; end %#ok<AGROW>
    end
end
% I connections first, E on top (as the model's plots layer the types)
[~, order] = sort(type(pairs(:, 1)), 'descend');
pairs = pairs(order, :);
m = size(pairs, 1);
edges = gobjects(1, m); heads = gobjects(1, 0);
r_node = opts.node_radius;
for k = 1:m
    i = pairs(k, 1); j = pairs(k, 2); q = type(i);
    mid = (xy(i, :) + xy(j, :)) / 2;
    ctrl = mid + opts.bend * (center - mid);
    u0 = ctrl - xy(i, :); u0 = u0 / norm(u0);
    u1 = ctrl - xy(j, :); u1 = u1 / norm(u1);
    p0 = xy(i, :) + r_node * u0;
    p1 = xy(j, :) + 1.15 * r_node * u1;       % a hair short of the target
    head = 'none';
    if opts.heads; if q == 1; head = 'arrow'; else; head = 'dot'; end; end
    hs = opts.head_size; if q == 2; hs = 0.6 * hs; end
    A = schematic_arrow(ax, [p0; ctrl; p1], 'color', colors(q, :), 'line_width', widths(q), 'head', head, ...
        'head_size', hs, 'tag', sprintf('%s_edge_%s', opts.tag, names(q)));
    edges(k) = A.line;
    if ~isempty(A.head); heads(end + 1) = A.head; end %#ok<AGROW>
end
th = linspace(0, 2 * pi, 49)';
nodes = gobjects(1, n);
for i = 1:n
    nodes(i) = patch(ax, 'XData', xy(i, 1) + r_node * cos(th), 'YData', xy(i, 2) + r_node * sin(th), ...
        'FaceColor', colors(type(i), :), 'EdgeColor', 'w', 'LineWidth', 0.75, ...
        'Tag', sprintf('%s_node_%s', opts.tag, names(type(i))));
end
if ~was_held; hold(ax, 'off'); end
H = struct('nodes', nodes, 'edges', edges, 'heads', heads, 'xy', xy, 'type', type, 'pairs', pairs);
end
