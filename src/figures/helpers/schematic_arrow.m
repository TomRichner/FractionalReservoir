function H = schematic_arrow(ax, P, opts)
% SCHEMATIC_ARROW A straight or curved connector of a schematic drawing, with an arrowhead, a bar, a dot or nothing at its end.
%
%   H = SCHEMATIC_ARROW(ax, P)
%   H = SCHEMATIC_ARROW(ax, P, 'color', c, 'line_width', 2, 'head', 'bar', 'head_size', 0.12)
%
%   ax     an axes whose two data units have the same length on the page
%          (DataAspectRatio [1 1 1], or limits in inches on an axes
%          positioned in inches): the head is drawn in data units
%   P      m x 2 control points [x y] of a Bezier curve: 2 a straight line,
%          3 a quadratic, 4 a cubic (any m >= 2 works). The curve starts at
%          P(1, :) and ends at P(end, :), where the head is.
%
%   color       ([0 0 0])
%   line_width  (1.5) points
%   head        'arrow' (default) a filled triangle whose tip is the end of
%               the curve (excitation, or simply direction); 'bar' a short
%               line across the end (inhibition, negative feedback); 'dot'
%               a filled disc centered on the end; 'none'
%   head_size   (0.1) data units: the triangle's length (its width is 0.8
%               of it), the bar's length, the disc's diameter
%   tag         ('schematic_arrow') Tag of the line; the head's is the
%               same with '_head' appended
%   n           (60) points the curve is drawn with
%
%   H.line, H.head   the graphics objects (H.head empty for 'none')
%   H.xy             n x 2, the curve's points as drawn (an 'arrow' curve
%                    stops at the triangle's base)
%
% The first of the schematic helpers (Plan 4, the roadmap figure): MATLAB's
% annotation arrows live in figure coordinates, cannot be curved and cannot
% end in a bar, so the schematics draw their connectors as data.
%
% See also: draw_network_schematic, draw_neuron_adaptation_schematic, fig_main_roadmap

arguments
    ax
    P (:,2) double
    opts.color (1,3) double = [0 0 0]
    opts.line_width (1,1) double {mustBePositive} = 1.5
    opts.head (1,:) char {mustBeMember(opts.head, {'arrow', 'bar', 'dot', 'none'})} = 'arrow'
    opts.head_size (1,1) double {mustBeNonnegative} = 0.1
    opts.tag (1,:) char = 'schematic_arrow'
    opts.n (1,1) double {mustBeInteger, mustBeGreaterThanOrEqual(opts.n, 2)} = 60
end
if size(P, 1) < 2
    error('schematic_arrow:Points', 'P needs at least two control points.');
end

xy = bezier_points(P, opts.n);
tip = xy(end, :);
% The direction the curve arrives with: from the point one head length
% back along the curve (for a very short curve, from its start).
seg = sqrt(sum(diff(xy, 1, 1) .^ 2, 2));
back = flipud(cumsum(flipud(seg)));         % arc length from each point to the end
k = find(back >= opts.head_size, 1, 'last');
if isempty(k); k = 1; end
dir = tip - xy(k, :);
if norm(dir) == 0; dir = P(end, :) - P(1, :); end
dir = dir / max(norm(dir), eps);
nrm = [-dir(2), dir(1)];

was_held = ishold(ax);
hold(ax, 'on');
head = gobjects(0);
s = opts.head_size;
switch opts.head
    case 'arrow'
        % the line stops at the triangle's base, so a thick line does not
        % show beside the tip
        xy = [xy(1:k, :); tip - s * dir];
        tri = [tip; tip - s * dir + 0.4 * s * nrm; tip - s * dir - 0.4 * s * nrm];
        head = patch(ax, 'XData', tri(:, 1), 'YData', tri(:, 2), 'FaceColor', opts.color, 'EdgeColor', opts.color, ...
            'LineWidth', 0.5, 'LineJoin', 'miter', 'Tag', [opts.tag '_head']);
    case 'bar'
        b = [tip + 0.5 * s * nrm; tip - 0.5 * s * nrm];
        head = plot(ax, b(:, 1), b(:, 2), '-', 'Color', opts.color, 'LineWidth', 1.25 * opts.line_width, ...
            'Tag', [opts.tag '_head']);
    case 'dot'
        th = linspace(0, 2 * pi, 49)';
        head = patch(ax, 'XData', tip(1) + 0.5 * s * cos(th), 'YData', tip(2) + 0.5 * s * sin(th), ...
            'FaceColor', opts.color, 'EdgeColor', 'none', 'Tag', [opts.tag '_head']);
end
line = plot(ax, xy(:, 1), xy(:, 2), '-', 'Color', opts.color, 'LineWidth', opts.line_width, 'Tag', opts.tag);
if ~was_held; hold(ax, 'off'); end
H = struct('line', line, 'head', head, 'xy', xy);
end

%% ------------------------------------------------------------------------
function xy = bezier_points(P, n)
% De Casteljau: n points of the Bezier curve with control points P.
t = linspace(0, 1, n)';
m = size(P, 1);
B = repmat(reshape(P, 1, m, 2), n, 1, 1);    % n x m x 2
for level = 1:m - 1
    B = (1 - t) .* B(:, 1:end - 1, :) + t .* B(:, 2:end, :);
end
xy = reshape(B, n, 2);
end
