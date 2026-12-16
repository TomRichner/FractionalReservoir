function fig = example_connectivity_motif()
%EXAMPLE_CONNECTIVITY_MOTIF Compare two networks on one fixed color scale.
%   After setup_paths, run fig = example_connectivity_motif();
%   exportgraphics(fig,'motifs.png','Resolution',300);
ref = [2/3 -2/3; 2/3 -2/3];
strong = ref;
strong(1,1) = 1;
fig = figure('Visible','off','Color','w','Units','inches','Position',[1 1 8.5 2.5]);
left = 0.05;
for density = [1 0.65]
    for isStrong = [false true]
        W = ref;
        label = 'Reference';
        if isStrong
            W = strong;
            label = 'E-to-E \times 1.5';
        end
        ax = axes('Parent',fig,'Units','normalized','Position',[left .08 .164 .56]);
        left = left + .215;
        draw_connectivity_motif(ax,W,axis_labels=density==1,routes=true, ...
            density=density,seed=4,outline=density<1,font_size=10);
        title(ax,label,'FontSize',11,'Interpreter','tex','Visible','on');
    end
end
% Two small, unlabeled insets with touching blocks.
pair = {ref,strong};
for k = 1:2
    ax = axes('Parent',fig,'Position',[.90 .54-.24*(k-1) .06 .204]);
    draw_connectivity_motif(ax,pair{k},axis_labels=false,gap=0);
end
end
