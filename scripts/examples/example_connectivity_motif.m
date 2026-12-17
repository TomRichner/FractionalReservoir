function fig = example_connectivity_motif()
%EXAMPLE_CONNECTIVITY_MOTIF Compare two networks on one fixed color scale.
%   After setup_paths, run fig = example_connectivity_motif();
%   exportgraphics(fig,'motifs.png','Resolution',300);
ref = [2/3 -2/3; 2/3 -2/3];
strong = ref;
strong(1,1) = 1;
fig = figure('Visible','off','Color','w','Units','inches','Position',[1 1 9 2.65]);
lefts = [.075 .315 .515 .715];
panel = 0;
for density = [1 0.65]
    for isStrong = [false true]
        W = ref;
        label = 'Reference';
        if isStrong
            W = strong;
            label = 'E-to-E \times 1.5';
        end
        panel = panel+1;
        ax = axes('Parent',fig,'Units','normalized','Position',[lefts(panel) .07 .153 .52]);
        emphasis = false(2);
        emphasis(1,1) = isStrong;
        draw_connectivity_motif(ax,W,axis_labels=density==1,routes=true, ...
            bold=emphasis,factors=1+0.5*emphasis, ...
            density=density,seed=4,outline=density<1,arrows=density<1);
        text(ax,.5,1.56,label,'Units','normalized','HorizontalAlignment','center', ...
            'FontSize',19,'FontName',ax.FontName,'FontWeight','normal','Interpreter','tex');
    end
end
% Two small, unlabeled insets with touching blocks.
pair = {ref,strong};
for k = 1:2
    ax = axes('Parent',fig,'Position',[.92 .37-.24*(k-1) .06 .204]);
    draw_connectivity_motif(ax,pair{k},axis_labels=false,gap=0);
end
end
