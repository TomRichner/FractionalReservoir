function style_main4_grouped(fig)
% STYLE_MAIN4_GROUPED Presentation-only styling of the native grouped figure.
% Also accepts an existing saved FIG, without recomputing data or statistics.
%
% CONDITIONS (FD-006). The figure holds six sensitivity panels (upper, from
% fig_sensitivity_medians, the conditions overlaid) and one rate panel per
% condition (lower, from fig_lle_vs_rate). Which conditions they are is read
% from the figure itself: each rate panel's title and each legend entry is a
% condition title (srnn_condition_titles), which grouped_condition_label
% inverts to the condition NAME; colours come from the name. Nothing here
% lists conditions, so three, four or any other number style alike. With
% more than three rate panels the canvas widens in proportion (N/3); with
% three it is the 910 x 807.5 canvas of before.
st = manuscript_style();
axs = findall(fig,'Type','axes');
n_rate = nnz(arrayfun(@(ax)ax.Position(2)<=.3,axs));
assert(numel(axs)-n_rate==6 && n_rate>=1,'style_main4_grouped:Axes', ...
    'Expected six sensitivity panels and at least one rate panel; found %d and %d.',numel(axs)-n_rate,n_rate);
% Fixed70% width/85% height of the1300-by-950 creation baseline (three rate panels).
fig.Units='pixels'; fig.Position=[40 40 910*max(1,n_rate/3) 807.5];
set(findall(fig,'-property','FontSize'),'FontSize',14);
set(axs,'LineWidth',1,'XTickLabelRotation',0);
for k=1:numel(axs)
    ax=axs(k);
    if ax.Position(2)>.3
        ax.YTick=[-1 0 1];
        if ax.Position(2)>.65
            p=ax.Position; p(2)=.69; ax.Position=p;
        end
    else
        ax.XTick=[0 .5 1];
        ax.Title.String=char(strrep(strjoin(string(ax.Title.String),' '),newline,' '));
        % The plain line is the saved rate-bin median; ConstantLine objects
        % are the separate zero references and retain their original styling.
        % The panel's condition, from its title (fig_lle_vs_rate titles by name).
        name=grouped_condition_label(ax.Title.String,'name_of_title');
        % The median is fig_lle_vs_rate's, black in every panel and on top of
        % the points (Plan 3, 2026-11-22; it was in the condition's colour,
        % under the points, from 2026-11-21). It has no white halo since
        % 2026-11-23; the filter spares the halo of a figure saved before.
        set(findall(ax,'Type','line','-not','Tag','rate_bin_median_halo'),'Color',[0 0 0],'LineWidth',2.5);
        ax.Title.Color=st.condition_color(name{1});
        % Long titles collide over narrow panels (four conditions, or the
        % product's '(product)' title): those go on two lines. The paper's
        % three titles fit on one, as before.
        if n_rate>3 || numel(ax.Title.String)>30
            lab=grouped_condition_label(name,'two_line'); ax.Title.String=lab{1};
        end
    end
end
lg=findall(fig,'Type','legend');
for j=1:numel(lg)
    handles=lg(j).PlotChildren;
    handles=handles(~arrayfun(@(h)isa(h,'matlab.graphics.chart.decoration.ConstantLine'),handles));
    % The legend's condition entries, in their own order, by name.
    names=grouped_condition_label(arrayfun(@(h)h.DisplayName,handles,'UniformOutput',false),'name_of_title');
    colored=cell(1,numel(names));
    for q=1:numel(names)
        colored{q}=sprintf('\\color[rgb]{%.6f,%.6f,%.6f}%s',st.condition_color(names{q}),st.condition_title(names{q}));
    end
    % Include the lambda_1 = 0 boundary in the shared legend. Reuse a native
    % reference line so its green dashed key matches the sensitivity panels.
    leg_ax=lg(j).Axes;
    refs=findall(leg_ax,'Type','constantline');
    zero_ref=refs(arrayfun(@(h)h.Value==0 && strcmp(h.LineStyle,'--'),refs));
    assert(~isempty(zero_ref),'style_main4_grouped:ZeroReference','Expected a zero-growth reference line.');
    zero_ref=zero_ref(1);
    zero_ref.HandleVisibility='on';
    zero_ref.DisplayName='Zero growth';
    lg(j)=legend(leg_ax,[handles(:);zero_ref],[colored {'Zero growth'}],'Interpreter','tex');
end
set(lg,'Orientation','vertical','NumColumns',1,'Box','off','Units','normalized');
drawnow;
% A shared vertical legend above the upper-right panel, clear of the curves.
for k=1:numel(lg)
    p=lg(k).Position; p(1)=.97-p(3); p(2)=.98-p(4);
    lg(k).Position=p;
    % Reserve space for every key (the conditions and Zero growth) while
    % keeping upper-row x labels in place.
    upper=axs(arrayfun(@(ax)ax.Position(2)>.65,axs));
    for j=1:numel(upper)
        q=upper(j).Position;
        q(4)=min(q(4),p(2)-.015-q(2));
        upper(j).Position=q;
    end
end
cb=findall(fig,'Type','colorbar');
set(cb,'Box','off','FontSize',14);
for k=1:numel(cb)
    cb(k).Label.String='Weights E:I'; cb(k).Label.FontSize=14;
    % The native colorbar leaves room for ticks but its label falls outside
    % the grouped canvas. Reserve a right margin for the full label.
    p=cb(k).Position; p(1)=.90; cb(k).Position=p;
end
rate_axes=axs(arrayfun(@(ax)ax.Position(2)<.3,axs));
[~,last]=max(arrayfun(@(ax)ax.Position(1),rate_axes));
ax=rate_axes(last); p=ax.Position;
p(3)=min(p(3),.88-p(1)); ax.Position=p;
% The title stays centered over its own, narrowed, panel. Until 2026-11-22 it
% was kept at the center of the panel's original width, which put the end of
% the longest title ("Multiple-timescale adaptation") against the
% colorbar's top tick label (polish list).
% Block A spans both sensitivity rows; block B is the rate row.
delete(findall(fig,'Tag','main4_block_A')); delete(findall(fig,'Tag','main4_block_B'));
% (B) sits at a fixed place up and to the left of the first rate panel. (A)
% takes the same offset from ITS first panel (the upper-left sensitivity
% panel), measured from each panel's tight box (the axes plus tick labels,
% y label and title), so the two letters stand off their panels alike.
b_box=[.005 .31 .04 .035];
annotation(fig,'textbox',b_box,'String','B','FontWeight','bold', ...
    'LineStyle','none','FontSize',14,'Margin',0,'Tag','main4_block_B');
drawnow;
upper=axs(arrayfun(@(ax)ax.Position(2)>.65,axs));
[~,first]=min(arrayfun(@(ax)ax.Position(1),upper));
[~,first_rate]=min(arrayfun(@(ax)ax.Position(1),rate_axes));
[a_left,a_top]=tight_corner(upper(first)); [b_left,b_top]=tight_corner(rate_axes(first_rate));
a_box=[a_left-(b_left-b_box(1)), a_top+(b_box(2)-b_top), b_box(3:4)];
annotation(fig,'textbox',a_box,'String','A','FontWeight','bold', ...
    'LineStyle','none','FontSize',14,'Margin',0,'Tag','main4_block_A');

end
function [left,top]=tight_corner(ax)
% Top-left corner of the axes' tight box in normalized figure units: the
% left edge of the y label and tick labels (TightInset), and the top of the
% title, or of the axes when it has none. The top is not taken from
% TightInset, which reserves a title's height (.025 here) above an untitled
% panel and would lift (A) by that much.
u=ax.Units; ax.Units='normalized'; p=ax.Position; t=ax.TightInset; ax.Units=u;
left=p(1)-t(1); top=p(2)+p(4);
if ~isempty(ax.Title.String)
    tu=ax.Title.Units; ax.Title.Units='normalized'; e=ax.Title.Extent; ax.Title.Units=tu;
    top=max(top,p(2)+p(4)*(e(2)+e(4)));
end
end
