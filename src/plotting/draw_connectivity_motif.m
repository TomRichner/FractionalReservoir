function h = draw_connectivity_motif(ax, W, opts)
%DRAW_CONNECTIVITY_MOTIF Draw four signed population means in dedicated axes.
%   h = draw_connectivity_motif(ax, W) replaces the contents of ax. W(post,pre)
%   has rows = targets and columns = sources, both ordered E, I. Route names
%   read TARGET FIRST: [EE EI; IE II], so EI means I -> E in the upper right.
%   Supply normalized values in [-1,1]. Zero is white, +1 red, -1 blue.
%   All motifs use the same linear color scale, independent of panel maxima.
%
%   Name-value options:
%     axis_labels  true for E/I ticks and Presynaptic/Postsynaptic labels
%     routes       false by default. Both switches off gives a bare icon.
%     font_size    points for all text (default 10)
%     route_color  MATLAB color name or RGB triple (default white)
%     outline      add a thin black halo around the route letters (false)
%     gap          separation in square widths (default 0.1, 0 = touching)
%     density      occupancy probability in each illustrative 4-by-4 grid
%                  (default 1 = solid). Masks do not sample the network.
%     seed         local random seed (default 1). Reuse for matched masks.
%
%   ref = [2/3 -2/3; 2/3 -2/3];
%   strong = ref; strong(1,1) = 1;  % E -> E x 1.5
%   fig = figure('Visible','off'); layout = tiledlayout(fig,1,2);
%   draw_connectivity_motif(nexttile(layout), ref, routes=true);
%   draw_connectivity_motif(nexttile(layout), strong, routes=true);
%   ax = axes('Parent',fig,'Position',[.8 .8 .1 .1]);
%   draw_connectivity_motif(ax, ref, axis_labels=false, gap=0);
%
%   h.blocks and h.routes are indexed like W (routes empty if disabled).
%   See also draw_weight_image, example_connectivity_motif

arguments
    ax (1,1) matlab.graphics.axis.Axes
    W {mustBeNumeric, mustBeReal, mustBeFinite, mustBeGreaterThanOrEqual(W,-1), mustBeLessThanOrEqual(W,1)}
    opts.axis_labels (1,1) logical = true
    opts.routes (1,1) logical = false
    opts.font_size (1,1) double {mustBeFinite, mustBePositive} = 10
    opts.route_color = 'white'
    opts.outline (1,1) logical = false
    opts.gap (1,1) double {mustBeFinite, mustBeNonnegative} = 0.1
    opts.density (1,1) double {mustBeNonnegative, mustBeLessThanOrEqual(opts.density,1)} = 1
    opts.seed (1,1) double {mustBeInteger, mustBeNonnegative, mustBeLessThanOrEqual(opts.seed,4294967295)} = 1
end
% A (2,2) arguments declaration would silently expand a scalar.
validateattributes(W, {'numeric'}, {'size',[2 2]});
routeColor = validatecolor(opts.route_color);
stream = RandStream('mt19937ar','Seed',opts.seed);
types = {'E','I'};
centers = [0.5 1.5+opts.gap];
limits = [0 2+opts.gap];

cla(ax,'reset');
% Match draw_weight_image, with the shared range already normalized.
colormap(ax,redwhiteblue_colormap(256));
clim(ax,[-1 1]);
set(ax,'XLim',limits,'YLim',limits,'YDir','reverse', ...
    'DataAspectRatio',[1 1 1],'Visible','off','SortMethod','childorder');
if opts.axis_labels
    set(ax,'Visible','on','XAxisLocation','top','TickLength',[0 0], ...
        'XTick',centers,'YTick',centers,'XTickLabel',types,'YTickLabel',types, ...
        'FontSize',opts.font_size,'Box','off');
    xlabel(ax,'Presynaptic','FontSize',opts.font_size);
    ylabel(ax,'Postsynaptic','FontSize',opts.font_size);
end

h.blocks = gobjects(2,2);
h.routes = gobjects(0);
% Image coordinates specify pixel centers, inset by half a subunit.
edges = [-3 3]/8;
for post = 1:2
    for pre = 1:2
        x = centers(pre);
        y = centers(post);
        w = double(W(post,pre));
        mask = rand(stream,4,4) < opts.density;
        h.blocks(post,pre) = image('Parent',ax,'XData',x+edges, ...
            'YData',y+edges,'CData',w*mask,'CDataMapping','scaled');
        if opts.routes
            route = [types{post} types{pre}];
            style = {'HorizontalAlignment','center','VerticalAlignment','middle', ...
                'FontSize',opts.font_size,'FontWeight','bold','Interpreter','none'};
            if opts.outline
                % MATLAB text has no glyph stroke. Layer black copies behind
                % the foreground, offset by a small fraction of the em size.
                radius = 0.045 * opts.font_size;
                for angle = (0:7)*pi/4
                    t = text(ax,x,y,route,style{:},'Color','k','Units','data');
                    t.Units = 'points';
                    t.Position = t.Position + radius*[cos(angle) sin(angle) 0];
                    t.Units = 'data';
                end
            end
            h.routes(post,pre) = text(ax,x,y,route,style{:},'Color',routeColor);
        end
    end
end
end
