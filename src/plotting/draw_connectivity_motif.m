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
%     arrows       true changes routes=true to source -> target notation.
%                  Upper right EI becomes I→E, lower left IE becomes E→I.
%     bold         logical 2-by-2 mask (post,pre), default false throughout
%     factors      positive 2-by-2 scale factors (post,pre), default ones.
%                  Non-unit factors print above the route, e.g. 1.5× over EE.
%                  Supply factors explicitly. W controls only the colors.
%     font_size    points for all text (default 17)
%     route_color  MATLAB color name or RGB triple (default white)
%     outline      add a thin black halo around the route letters (false)
%     gap          separation in square widths (default 0.1, 0 = touching)
%     density      occupancy probability in each illustrative 5-by-5 grid
%                  (default 1 = solid). Masks do not sample the network.
%     seed         local random seed (default 1). Reuse for matched masks.
%
%   ref = [2/3 -2/3; 2/3 -2/3];
%   strong = ref; strong(1,1) = 1;  % E -> E x 1.5
%   fig = figure('Visible','off'); layout = tiledlayout(fig,1,2);
%   draw_connectivity_motif(nexttile(layout), ref, routes=true);
%   draw_connectivity_motif(nexttile(layout), strong, routes=true, ...
%       bold=[true false; false false], factors=[1.5 1; 1 1]);
%   ax = axes('Parent',fig,'Position',[.8 .8 .1 .1]);
%   draw_connectivity_motif(ax, ref, axis_labels=false, gap=0);
%
%   h.blocks and h.routes are indexed like W (routes empty if disabled).
%   h.labels contains the four population markers and two axis captions.
%   See also draw_weight_image, example_connectivity_motif

arguments
    ax (1,1) matlab.graphics.axis.Axes
    W {mustBeNumeric, mustBeReal, mustBeFinite, mustBeGreaterThanOrEqual(W,-1), mustBeLessThanOrEqual(W,1)}
    opts.axis_labels (1,1) logical = true
    opts.routes (1,1) logical = false
    opts.arrows (1,1) logical = false
    opts.bold (2,2) logical = false(2)
    opts.factors (2,2) double {mustBeReal, mustBeFinite, mustBePositive} = ones(2)
    opts.font_size (1,1) double {mustBeFinite, mustBePositive} = 17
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
set(ax,'FontName','Helvetica','FontSize',opts.font_size,'TitleFontWeight','normal', ...
    'XLim',limits,'YLim',limits,'YDir','reverse', ...
    'DataAspectRatio',[1 1 1],'Visible','off','SortMethod','childorder');
% Keep the rulers hidden. A trailing blank line on each axis caption
% reserves one line for the E/I labels, independent of the axes size.
h.labels = gobjects(0);
if opts.axis_labels
    label = {'FontName',ax.FontName,'FontSize',opts.font_size, ...
        'FontWeight','normal','Color','k','Interpreter','none','Clipping','off'};
    for k = 1:2
        h.labels(k) = text(ax,centers(k),0,types{k},label{:}, ...
            'HorizontalAlignment','center','VerticalAlignment','bottom');
        h.labels(k+2) = text(ax,0,centers(k),[types{k} ' '],label{:}, ...
            'HorizontalAlignment','right','VerticalAlignment','middle');
    end
    mid = mean(centers);
    h.labels(5) = text(ax,mid,0,{'Presynaptic',' '},label{:}, ...
        'HorizontalAlignment','center','VerticalAlignment','bottom');
    h.labels(6) = text(ax,0,mid,{'Postsynaptic',' '},label{:}, ...
        'HorizontalAlignment','center','VerticalAlignment','bottom','Rotation',90);
end

h.blocks = gobjects(2,2);
h.routes = gobjects(0);
% Image coordinates specify pixel centers, inset by half a subunit.
n = 5;
edges = [-1 1] * (1-1/n)/2;
for post = 1:2
    for pre = 1:2
        x = centers(pre);
        y = centers(post);
        w = double(W(post,pre));
        mask = rand(stream,n,n) < opts.density;
        h.blocks(post,pre) = image('Parent',ax,'XData',x+edges, ...
            'YData',y+edges,'CData',w*mask,'CDataMapping','scaled');
        if opts.routes
            name = [types{post} types{pre}];
            if opts.arrows
                name = [types{pre} '→' types{post}];
            end
            factor = opts.factors(post,pre);
            if factor ~= 1
                route = {sprintf('%g×',factor),name};
            else
                route = name;
            end
            weight = 'normal';
            if opts.bold(post,pre)
                weight = 'bold';
            end
            style = {'HorizontalAlignment','center','VerticalAlignment','middle', ...
                'FontName',ax.FontName,'FontSize',opts.font_size, ...
                'FontWeight',weight,'Interpreter','none'};
            if opts.outline
                % MATLAB text has no glyph stroke. Layer black copies behind
                % the foreground, offset by a small fraction of the em size.
                radius = 0.06 * opts.font_size;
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
