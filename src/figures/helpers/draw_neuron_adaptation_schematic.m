function H = draw_neuron_adaptation_schematic(ax, origin, scale, opts)
% DRAW_NEURON_ADAPTATION_SCHEMATIC One strongly driven excitatory neuron with its two local negative-feedback loops (SFA at the soma, STD at the terminals) and its outgoing connections: structural weight as a wide band, effective weight as the thinner core.
%
%   H = DRAW_NEURON_ADAPTATION_SCHEMATIC(ax, origin, scale)
%   H = DRAW_NEURON_ADAPTATION_SCHEMATIC(ax, origin, scale, 'effective', 0.3, 'legend', true)
%
%   ax      an axes whose two data units have the same length on the page
%           (see schematic_arrow)
%   origin  [x y], the drawing's bottom-left corner, data units
%   scale   data units per drawing unit. The drawing is H.size = [4.0 3.53]
%           drawing units (2.75 without the legend); with the axes in
%           inches and scale 1 the type sizes of manuscript_style fit it.
%
% WHAT IS DRAWN, left to right
%   - three thick arrows into the neuron, 'Strong drive'
%   - the neuron (soma, E color) with a loop from it back onto itself that
%     ends in a bar: spike-frequency adaptation, the postsynaptic negative
%     feedback (sfa_color)
%   - its axon, branching to three terminals on three target neurons (E, I,
%     E; open circles). Each branch is drawn twice: a wide gray band, the
%     STRUCTURAL weight W, which does not change, and inside it a thin core
%     in the E color, the EFFECTIVE weight, 'effective' of the band's width
%   - a loop at a terminal, back onto the terminal, ending in a bar:
%     short-term synaptic depression, the presynaptic negative feedback
%     (std_color)
%   - with 'legend', two lines under the drawing naming the band and the core
%
%   effective    (0.3) the core's width as a fraction of the band's: how
%                much of the structural weight is left. A drawing choice,
%                not a number from the model.
%   band_width   (11) points
%   legend       (true)
%   legend_text  ({'Structural weight W (fixed)', 'Effective weight, M = W D'})
%   labels       (true) 'Strong drive', 'SFA (postsynaptic)', 'STD (presynaptic)'
%   font_size    ([] = manuscript_style's tick_fs)
%   E_color, I_color   ([] = manuscript_style's)
%   sfa_color    ([0.95 0.40 0.04]) the orange of draw_adaptation_concepts
%   std_color    ([0 0.60 0.55])    its teal
%   band_color   ([0.80 0.80 0.80])
%   drive_color  ([0.25 0.25 0.25])
%
%   H.size      [w h] in drawing units; H.extent [x y w h] in data units
%   H.soma, H.targets, H.bands, H.cores, H.sfa, H.std, H.drive, H.text
%               the graphics objects (Tags neuron_soma, neuron_target,
%               neuron_band, neuron_core, neuron_sfa, neuron_std,
%               neuron_drive, neuron_text)
%
% A diagram of the model's two mechanisms (Equations_stability_paper.md:
% SFA subtracts from the neuron's input, depression multiplies its output on
% each outgoing route), not a simulation.
%
% See also: schematic_arrow, draw_network_schematic, fig_main_roadmap

arguments
    ax
    origin (1,2) double = [0 0]
    scale (1,1) double {mustBePositive} = 1
    opts.effective (1,1) double {mustBeGreaterThan(opts.effective, 0), mustBeLessThanOrEqual(opts.effective, 1)} = 0.3
    opts.band_width (1,1) double {mustBePositive} = 11
    opts.legend (1,1) logical = true
    opts.legend_text (1,2) cell = {'Structural weight W (fixed)', 'Effective weight, M = W D'}
    opts.labels (1,1) logical = true
    opts.font_size double = []
    opts.E_color double = []
    opts.I_color double = []
    opts.sfa_color (1,3) double = [0.95 0.40 0.04]
    opts.std_color (1,3) double = [0 0.60 0.55]
    opts.band_color (1,3) double = [0.80 0.80 0.80]
    opts.drive_color (1,3) double = [0.25 0.25 0.25]
end
st = manuscript_style();
if isempty(opts.E_color); opts.E_color = st.E_color; end
if isempty(opts.I_color); opts.I_color = st.I_color; end
if isempty(opts.font_size); opts.font_size = st.tick_fs; end
fs = opts.font_size;
at = @(p) origin + scale * p;               % drawing units to data units
y0 = 0; if opts.legend; y0 = 0.78; end      % the legend's two lines sit under the drawing
core_w = max(opts.effective * opts.band_width, 0.75);
th = linspace(0, 2 * pi, 73)';
was_held = ishold(ax);
hold(ax, 'on');
txt = gobjects(1, 0);

%% Geometry (drawing units; the drawing proper is 4.0 x 2.75)
soma_c = [1.45, 1.30 + y0]; soma_r = 0.34;
branch = [2.45, soma_c(2)];
term_x = 3.12; bouton_r = 0.085;
term_y = soma_c(2) + [0.78, 0, -0.78];
target_r = 0.21; target_x = term_x + 2 * bouton_r + target_r + 0.07;

%% The drive
drive = gobjects(1, 0);
for a = [152 180 208]
    tip = soma_c + (soma_r + 0.06) * [cosd(a), sind(a)];
    tail = [0.12, soma_c(2) + 2.1 * (tip(2) - soma_c(2))];
    A = schematic_arrow(ax, [at(tail); at(tip)], 'color', opts.drive_color, 'line_width', 3, 'head', 'arrow', ...
        'head_size', 0.2 * scale, 'tag', 'neuron_drive');
    drive = [drive, A.line, A.head]; %#ok<AGROW>
end

%% The outgoing connections: band (structural) under core (effective)
bands = gobjects(1, 3); cores = gobjects(1, 3); targets = gobjects(1, 3);
target_colors = [opts.E_color; opts.I_color; opts.E_color];
for k = 1:3
    P = [branch; [branch(1) + 0.38, term_y(k)]; [term_x, term_y(k)]];
    A = schematic_arrow(ax, [at(P(1, :)); at(P(2, :)); at(P(3, :))], 'color', opts.band_color, ...
        'line_width', opts.band_width, 'head', 'none', 'tag', 'neuron_band');
    bands(k) = A.line;
end
% the trunk, from the soma to the branch point, at the core's width
plot(ax, scale * [soma_c(1) + soma_r, branch(1)] + origin(1), scale * [1 1] * soma_c(2) + origin(2), '-', ...
    'Color', opts.E_color, 'LineWidth', max(core_w, 2.5), 'Tag', 'neuron_axon');
for k = 1:3
    P = [branch; [branch(1) + 0.38, term_y(k)]; [term_x, term_y(k)]];
    A = schematic_arrow(ax, [at(P(1, :)); at(P(2, :)); at(P(3, :))], 'color', opts.E_color, ...
        'line_width', core_w, 'head', 'none', 'tag', 'neuron_core');
    cores(k) = A.line;
    c = at([term_x + bouton_r, term_y(k)]);
    patch(ax, 'XData', c(1) + scale * bouton_r * cos(th), 'YData', c(2) + scale * bouton_r * sin(th), ...
        'FaceColor', opts.E_color, 'EdgeColor', 'none', 'Tag', 'neuron_bouton');
    c = at([target_x, term_y(k)]);
    targets(k) = patch(ax, 'XData', c(1) + scale * target_r * cos(th), 'YData', c(2) + scale * target_r * sin(th), ...
        'FaceColor', 'w', 'EdgeColor', target_colors(k, :), 'LineWidth', 2, 'Tag', 'neuron_target');
end

%% The soma and its SFA loop
p0 = soma_c + (soma_r + 0.03) * [cosd(48), sind(48)];
p3 = soma_c + (soma_r + 0.09) * [cosd(132), sind(132)];
A_sfa = schematic_arrow(ax, [at(p0); at(p0 + [0.62 0.92]); at(p3 + [-0.62 0.92]); at(p3)], 'color', opts.sfa_color, ...
    'line_width', 2.5, 'head', 'bar', 'head_size', 0.24 * scale, 'tag', 'neuron_sfa');
c = at(soma_c);
soma = patch(ax, 'XData', c(1) + scale * soma_r * cos(th), 'YData', c(2) + scale * soma_r * sin(th), ...
    'FaceColor', opts.E_color, 'EdgeColor', 'none', 'Tag', 'neuron_soma');
txt(end + 1) = text(ax, c(1), c(2), 'E', 'Color', 'w', 'FontSize', fs, 'FontWeight', 'bold', ...
    'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'Tag', 'neuron_text');

%% The STD loop, at the lowest terminal
b = [term_x + bouton_r, term_y(3)];
q0 = b + (bouton_r + 0.04) * [cosd(-80), sind(-80)];
q3 = b + (bouton_r + 0.08) * [cosd(-140), sind(-140)];
A_std = schematic_arrow(ax, [at(q0); at(q0 + [0.12 -0.66]); at(q3 + [-0.70 -0.46]); at(q3)], 'color', opts.std_color, ...
    'line_width', 2.5, 'head', 'bar', 'head_size', 0.2 * scale, 'tag', 'neuron_std');

%% Words
if opts.labels
    p = at([soma_c(1), soma_c(2) + soma_r + 0.78]);
    txt(end + 1) = text(ax, p(1), p(2), 'SFA (postsynaptic)', 'Color', opts.sfa_color, 'FontSize', fs, ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'Tag', 'neuron_text');
    p = at([0.05, soma_c(2) - 0.82]);
    txt(end + 1) = text(ax, p(1), p(2), 'Strong drive', 'Color', opts.drive_color, 'FontSize', fs, ...
        'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'Tag', 'neuron_text');
    p = at([term_x - 0.34, term_y(3) - 0.5]);
    txt(end + 1) = text(ax, p(1), p(2), 'STD (presynaptic)', 'Color', opts.std_color, 'FontSize', fs, ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle', 'Tag', 'neuron_text');
end

%% The legend: the band and the core, named
if opts.legend
    yl = [0.40, 0.10];
    for k = 1:2
        xs = scale * [0.12 0.62] + origin(1); ys = scale * yl(k) * [1 1] + origin(2);
        plot(ax, xs, ys, '-', 'Color', opts.band_color, 'LineWidth', opts.band_width, 'Tag', 'neuron_legend');
        if k == 2
            plot(ax, xs, ys, '-', 'Color', opts.E_color, 'LineWidth', core_w, 'Tag', 'neuron_legend');
        end
        txt(end + 1) = text(ax, origin(1) + scale * 0.74, ys(1), opts.legend_text{k}, 'FontSize', fs, 'Color', 'k', ...
            'HorizontalAlignment', 'left', 'VerticalAlignment', 'middle', 'Tag', 'neuron_text'); %#ok<AGROW>
    end
end
if ~was_held; hold(ax, 'off'); end
sz = [4.0, 2.75 + y0];
H = struct('size', sz, 'extent', [origin, scale * sz], 'soma', soma, 'targets', targets, 'bands', bands, ...
    'cores', cores, 'sfa', [A_sfa.line, A_sfa.head], 'std', [A_std.line, A_std.head], 'drive', drive, 'text', txt);
end
