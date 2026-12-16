% Test the graphics themselves so the checks also work without a display.
fig = figure('Visible','off');
cleanup = onCleanup(@() close(fig));
ax = axes(fig);
W = [1 -1; 0 .5];
before = rng;
h = draw_connectivity_motif(ax,W,routes=true,route_color='k',font_size=8);
assert(isequal(before,rng));
assert(isequal(reshape({h.routes.String},2,2),{'EE','EI';'IE','II'}));
assert(isequal(h.routes(1,2).Position,[1.6 .5 0]));
assert(isequal(h.routes(1,2).Color,[0 0 0]) && h.routes(1,2).FontSize == 8);
assert(strcmp(ax.YDir,'reverse') && strcmp(ax.Visible,'off'));
assert(strcmp(h.labels(5).String{1},'Presynaptic') && strcmp(h.labels(6).String{1},'Postsynaptic'));
assert(all(strcmp({h.labels.FontName},'Helvetica')) && all([h.labels.FontSize]==8));
assert(isequal(ax.DataAspectRatio,[1 1 1]));
assert(abs(h.blocks(1,2).XData(1)-h.blocks(1,1).XData(2)-.2-.1)<1e-12);
assert(isequal(colormap(ax),redwhiteblue_colormap(256)) && isequal(clim(ax),[-1 1]));
for k = 1:4
    assert(strcmp(h.blocks(k).CDataMapping,'scaled'));
    assert(isequal(h.blocks(k).CData,repmat(W(k),5,5)));
end

h = draw_connectivity_motif(ax,W,axis_labels=false,gap=0,density=0);
assert(strcmp(ax.Visible,'off') && isempty(h.routes) && isempty(findobj(ax,'Type','text')));
assert(isequal(ax.XLim,[0 2]) && all(h.blocks(1).CData == 0,'all'));
previousMask = [];
for seed = [4 4 5]
    h = draw_connectivity_motif(ax,ones(2),density=.65,seed=seed,routes=true,outline=true,arrows=true);
    assert(isequal(reshape({h.routes.String},2,2),{'E→E','I→E';'E→I','I→I'}));
    assert(h.routes(1).FontSize==17 && strcmp(ax.TitleFontWeight,'normal'));
    mask = cat(3,h.blocks.CData) < 1;
    assert(any(mask,'all') && ~all(mask,'all') && isequal(before,rng));
    if ~isempty(previousMask)
        assert(isequal(previousMask,mask) == (seed==4));
    end
    previousMask = mask;
end

for arrows = [false true]
    bold = [true false; false false];
    h = draw_connectivity_motif(ax,W,routes=true,arrows=arrows,bold=bold,factors=[1.5 1; 1 1]);
    assert(isequal(reshape(strcmp({h.routes.FontWeight},'bold'),2,2),bold));
    names = {'EE','E→E'};
    assert(isequal(h.routes(1).String(:),{'1.5×';names{1+arrows}}));
end
invalid = {{W,'factors',[0 1;1 1]},{0},{zeros(2,3)},{W*2},{W*NaN},{W*1i},{W,'density',1.1}, ...
    {W,'gap',-1},{W,'seed',.5},{W,'font_size',0},{W,'route_color','bad'}};
for k = 1:numel(invalid)
    rejected = false;
    try
        draw_connectivity_motif(ax,invalid{k}{:});
    catch
        rejected = true;
    end
    assert(rejected,'Invalid input %d accepted',k);
end
clear cleanup
