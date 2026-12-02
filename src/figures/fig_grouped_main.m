function out = fig_grouped_main(group, cfg)
% FIG_GROUPED_MAIN Compose the agreed main groups without running simulations.
% Groups 3--6 use saved numerical data. Legacy illustrative panels in groups
% 1, 2 and 8 use explicitly supplied archived PNGs; never silently simulate.
% Group 2 prefers the revised saved representative_dynamics stage.
%
% WHICH CONDITIONS ARE DRAWN: cfg.conditions (FD-006), condition names in the
% left-to-right order of the columns; empty (the default) draws every
% condition the stages hold, exactly as before the option existed. It is
% passed to every inner figure a group builds (groups 2-6), so a grouped
% figure is assembled from inner figures drawn for the SAME selection, and
% each inner figure resolves it with select_conditions (an error on a name
% the run lacks). Every title, tick label, legend entry and colour painted
% here or in the style_main<k>_grouped helpers is looked up from the
% condition NAME drawn in that place (grouped_condition_label,
% manuscript_style), never from a positional list. Groups 1, 7 and 8 have no
% network conditions to select (group 1's concept panel takes the preset's
% most-adapted route inside fig_main1_concepts) and ignore the option.
%
% Layout with N conditions: groups 2 and 3 lay out N columns at the
% three-column pitch, so the canvas widens by a column for a fourth; group 4
% has six sensitivity panels and N rate panels; group 5 one margin panel and
% N gain panels in one row; group 6 one timescale panel and one
% leading-vector panel per condition the tau sweep holds, side by side. With
% three conditions every geometry is the one used before FD-006.
%
% WHO CALLS WHICH GROUP (Plan 2, integration, 2026-11-21; one path each):
%   2, 3      fig_main2_grouped, fig_main3_grouped: the paper's Figures 2
%             and 3 (registry entries of the same names)
%   4         nobody since Plan 3 (2026-11-22): the old grouped Figure 4
%             (sweeps over the rate panels, 13 in layout), kept for its
%             tests; the paper's Figure 4 is fig_main4_connectivity, built
%             from the source figures with composite_tools
%   1,5,6,7,8 fig_grouped_main_appendix: the old composites, appendix
%             entries (grouped_figure_registry); the paper's Figures 1, 5,
%             6, 7 and 8 are other functions now
arguments
    group (1,1) double
    cfg.run_dir (1,:) char = ''
    cfg.preset_name (1,:) char = ''
    cfg.source_fig_root (1,:) char = ''
    cfg.intro_native_root (1,:) char = ''
    cfg.pytorch_file (1,:) char = ''
    cfg.human_psd_file (1,:) char = ''
    cfg.out_dir (1,:) char = ''
    cfg.save (1,1) logical = true
    cfg.visible (1,1) logical = false
    cfg.verbose (1,:) char = 'minimal'
    cfg.conditions = {}   % names to draw, in order; empty = all the run holds (select_conditions)
    % Group 3 only. false (the default since 2026-11-17, FD-031 item 7: the
    % paper's layout, approved by Tom) draws fig_main3_stability's rows input,
    % expansion, heat map, with no lambda_1 trace row, saved as
    % Fig_Main3_Grouped. true draws the old four-row layout with the lambda_1
    % row, saved as Fig_Main3_Grouped_withLambda so it never overwrites it.
    cfg.show_lambda_row (1,1) logical = false
    % Group 2 only: fig_main2_dynamics's 'medians' option, the bold E / I
    % population medians over lightened traces in rows (C) and (D). Off by
    % default (Tom, 2026-12-01: "the median makes the no adaptation and STS
    % look better than it is"); a registry entry may turn it on.
    cfg.main2_medians (1,1) logical = false
    % Group 3 only (FD-033): draw the Ritz values of the leading Lyapunov
    % subspace on the eigenvalue density (fig_eig_heatmap's ritz_overlay and
    % its ritz_k, ritz_scaling, ritz_style, ritz_inset). Off by default; saved under the
    % tag with _ritz (and _typesd, _inset) appended, so the registered
    % figure is unchanged. Needs the eig_heatmap stage's Ritz pass.
    cfg.ritz_overlay (1,1) logical = false
    cfg.ritz_k (1,1) double = 0
    cfg.ritz_scaling (1,:) char = 'raw'
    cfg.ritz_inset (1,1) logical = false
    cfg.ritz_style (1,:) char = 'density'
    % Group 3 only (FD-034): 'local_lyapunov' takes the heat map and its
    % Ritz values from the switching run of the local_lyapunov stage
    % (run_local_lyapunov's spectra_n_samples); saved with _switch in the tag.
    cfg.spectra_source (1,:) char {mustBeMember(cfg.spectra_source, {'eig_heatmap', 'local_lyapunov'})} = 'eig_heatmap'
    % Group 3 only (Tom, 2026-11-20): a fourth row, (D), under the heat map:
    % the eigenvalues projected on the real axis against a uniform disk
    % (fig_main3_stability's real_histogram_row; needs show_lambda_row
    % false). Saved with _realhist appended to the tag, with the numbers in
    % <tag>_table.md.
    cfg.real_histogram_row (1,1) logical = false
    % The file name stem, when the registry names it (as fig_main_mc_grouped's
    % fig_tag, FD-031). '' (the default) names the file by its options:
    % Fig_Main<k>_Grouped, and for group 3 _withLambda, _switch, _ritz
    % (_<style>, _typesd, _inset) and _realhist appended, so a variant drawn
    % by hand never overwrites another. The mu7chain bundles' in-paper Figure
    % 3 is the switching four-row composite (FD-046) and passes
    % 'Fig_Main3_Grouped', the name the manuscript's figure_sources.json
    % points at; the baseline composite beside it passes
    % 'Fig_Main3_Grouped_baseline' (with_switch_spectra).
    cfg.fig_tag (1,:) char = ''
    cfg.svg (1,1) logical = false   % also save an SVG beside the PNG and .fig
end
setup_paths();
root = fileparts(which('setup_paths'));
if ~isempty(cfg.source_fig_root) && ~is_absolute(cfg.source_fig_root)
    cfg.source_fig_root = fullfile(root,cfg.source_fig_root);
end
outdir = default_out_dir(cfg.out_dir,mfilename('fullpath'));
fig = figure('Visible',onoff(cfg.visible),'Color','w','Position',[40 40 1300 950]);
sources = {}; notes = {}; table_text = '';
switch group
    case 1
        intro_root=cfg.intro_native_root;
        if isempty(intro_root), intro_root=fullfile(cfg.source_fig_root,'fig_introductory_concepts'); end
        a=fig_main1_concepts(cfg.preset_name,intro_root);
        fig.Position=a.figs.Position;
        native(a.figs,[0 0 1 1]); close(a.figs);
        sources=a.source; notes=a.notes;
    case 2
        a=fig_main2_dynamics(cfg.run_dir,cfg.source_fig_root,cfg.conditions,'medians',cfg.main2_medians);
        % The common canvas (manuscript_style's canvas_w; N columns keep the
        % three-column pitch, so the canvas widens with them). The sheet is
        % drawn at the full canvas and is copied below onto all of it (no
        % 0.95 frame since the second round of 2026-11-22), so its layout in
        % inches and its type in points are kept.
        % A new figure of that size, not the first one resized: an invisible
        % figure resized after its creation was seen to go back to the size
        % it was created with (1300 x 950) on about every other call.
        cst=manuscript_style();
        close(fig);
        fig=figure('Visible',onoff(cfg.visible),'Color','w','Position', ...
            [40 40 round(cst.canvas_w*get(groot,'ScreenPixelsPerInch')*a.width_scale) round(a.figs.Position(4))]);
        native(a.figs,[0 0 1 1]); close(a.figs);
        sources=a.source; notes=a.notes;
        % The protocol and lambda_1 of the illustrative run (Plan 4, FD-059);
        % empty for the archived raster, which then writes no table.
        if isfield(a,'table_text'), table_text=a.table_text; end
    case 3
        a=fig_main3_stability(cfg.run_dir,cfg.conditions,'show_lambda_row',cfg.show_lambda_row, ...
            'ritz_overlay',cfg.ritz_overlay,'ritz_k',cfg.ritz_k,'ritz_scaling',cfg.ritz_scaling,'ritz_inset',cfg.ritz_inset,'ritz_style',cfg.ritz_style, ...
            'spectra_source',cfg.spectra_source,'real_histogram_row',cfg.real_histogram_row);
        % fig_main3_stability's own canvas (manuscript_style's canvas_w for
        % three columns, the height its rows need): the layout is made for
        % it. A NEW figure of that size, not this one resized: an invisible
        % figure resized after creation was seen to go back to the size it
        % was created with when the panels were copied into it (2026-11-22,
        % worker sessions, here and in group 2). The flattened figure below
        % is created at this figure's size, and its size is checked there.
        canvas_px=a.figs.Position(3:4);
        close(fig); fig=figure('Visible',onoff(cfg.visible),'Color','w','Position',[40 40 canvas_px]);
        if cfg.real_histogram_row, table_text=a.table_text; end
        native(a.figs,[0 0 1 1]); close(a.figs);
        sources=a.source; notes=a.notes;
    case 4
        a=fig_sensitivity_medians('run_dir',cfg.run_dir,'preset_name',cfg.preset_name,'save',false,'visible',false, ...
            'conditions',cfg.conditions);
        native(a.figs(1),[0 .34 1 .64]); close(a.figs);
        a=fig_lle_vs_rate('run_dir',cfg.run_dir,'save',false,'visible',false,'conditions',cfg.conditions);
        native(a.figs(1),[0 .025 1 .29]); close(a.figs);
        sources{end+1}=cfg.run_dir;
        notes{end+1}='Medians and IQR are unchanged. Fixed sensitivity LLE display limits clip more negative/positive values; full distributions remain supplementary.';
    case 5
        a=fig_transient_amplification('run_dir',cfg.run_dir,'save',false,'visible',false,'conditions',cfg.conditions);
        sources{end+1}=a.source;
        % The margin panel's boxes are in the order of the selection over the
        % eig_heatmap stage's conditions; its tick labels are rewritten by
        % name in style_main5_grouped (no literal list here: with four
        % conditions a three-label overwrite cycled silently, inventory R5).
        E=load(a.source,'cond_names'); margin_names=select_conditions(E.cond_names,cfg.conditions);
        native(a.figs(2),[0 .52 1 .46]); close(a.figs);
        f=fullfile(cfg.run_dir,'transient_gain','transient_gain_data.mat'); D=load(f); sources{end+1}=f;
        [gain_names,gidx]=select_conditions({D.results.name},cfg.conditions);
        D.results=D.results(gidx);
        n_gain=numel(D.results);
        pan=panel([0 .06 1 .43]); tl=tiledlayout(pan,1,n_gain,'TileSpacing','compact','Padding','compact');
        keys={'G_worst','G_noise','G_ei_diff','G_ei_sum','G_lyap'};
        labels={'Worst case','Noise RMS','Excite E / inhibit I','Excite E / excite I','Lyapunov direction'};
        colors=[0 0 0;0 .45 .7;.85 .33 .1;0 .6 .5;.55 .2 .65]; styles={'-','--','-.',':','--'}; marks={'none','none','o','s','^'};
        ia=find(strcmp(D.settings.variants,'active')); assert(isscalar(ia));
        gain_axes=gobjects(1,numel(D.results));
        for i=1:numel(D.results)
            ax=nexttile(tl); gain_axes(i)=ax; hold(ax,'on'); r=D.results(i); smp=r.samples(strcmp({r.samples.kind},'regular')); t=smp(1).t;
            hh=gobjects(1,5);
            for k=1:5
                Y=cell2mat(arrayfun(@(s)s.(keys{k})(ia,:),smp(:),'UniformOutput',false));
                hh(k)=plot(ax,t,median(Y,1),'Color',colors(k,:),'LineStyle',styles{k},'LineWidth',1.8,'Marker',marks{k},'MarkerIndices',unique(round(linspace(2,numel(t),8))),'MarkerSize',4);
            end
            set(ax,'YScale','log');
            unity=yline(ax,1,'--','Color',[.5 .5 .5],'LineWidth',1.2,'DisplayName','Unity Gain');
            % Titled by NAME, not by the title the stage saved at compute time.
            title(ax,grouped_condition_label(r.name,'title'),'FontWeight','normal'); xlabel(ax,'time after perturbation (s)'); box(ax,'off');
            % Only the first 2 s after the perturbation are shown (TR, 2026-09-15); the saved horizon is longer.
            set(ax,'XLim',[0 2],'XTick',[0 1 2]);
            if i==1, ylabel(ax,'active dendritic gain'); end
            if i==min(2,n_gain), lg=legend(ax,[hh unity],[labels {'Unity Gain'}],'NumColumns',3,'Box','off','FontSize',10); lg.Layout.Tile='south'; end
        end
        linkaxes(gain_axes,'y');
        notes{end+1}=sprintf('Active propagator only, all five directions, regular-state medians. Saved horizon %g s, of which the first 2 s are shown (ticks 0, 1, 2 s); no extrapolation. Margin and gain stages do not sample matched states.',D.settings.horizon_s);
        notes{end+1}='Four panels in one row; 14-point fonts and axes linewidth 1.0. Condition labels/titles use manuscript colors. Margin display limits [0,100] assume the unspecified upper bound; ticks are 0,25,50,75. Gain panels retain shared logarithmic limits.';
    case 6
        a=fig_sfa_EOC_allStd('run_dir',cfg.run_dir,'preset_name',cfg.preset_name,'save',false,'visible',false, ...
            'conditions',cfg.conditions);
        % The tau sweep holds only the fully-adapted conditions; the panels
        % are the selection intersected with them, in the selection's order
        % (fig_sfa_EOC_allStd's own rule). Their names title the panels.
        tau_names=tau_drawn_conditions(a.source,cfg.conditions);
        % Keep both axes linear: setting log on an imagesc axis would distort its bins.
        for j=1:numel(a.figs)
            axs=findall(a.figs(j),'Type','axes'); set(axs,'XScale','linear');
            native(a.figs(j),[(j-1)*.5 .43 .5 .55]);
        end
        close(a.figs);
        % The memory-horizon ticks are relabelled by NAME in style_main6_grouped
        % (a literal three-label overwrite here cycled with four, inventory R5).
        a=fig_memory_capacity('run_dir',cfg.run_dir,'save',false,'visible',false,'conditions',cfg.conditions);
        native(a.figs(1),[0 .10 1 .31]); close(a.figs); sources{end+1}=cfg.run_dir;
        notes{end+1}='Slowest-timescale axes are both linear. LLE distribution display clipping and MC trial/statistics remain those of the source run.';
        notes{end+1}='14-point fonts and axes linewidth 1.0. Row-major groups: (A) timescale LLE, (B) leading-vector fractions, (C) cumulative memory capacity and reconstruction, (D) memory horizon. All five scientific axes are retained; B-D use sparse y ticks.';
        notes{end+1}='Panel (A) display (Tom, 2026-11-17): the lower y limit is -0.2 (upper limit as drawn by fig_sfa_EOC_allStd) and the open-circle mean markers are removed; the median line, the IQR band and the grey binned counts are kept. Anything below -0.2 is clipped from view; the data and statistics are unchanged.';
    case 7
        external(cfg.pytorch_file,[.03 .10 .94 .80],'PyTorch replacement experiment pending');
        banner('Provisional external learning figure');
        notes{end+1}='The intended three-condition learning experiment is deferred. Any provided old image is provisional and does not demonstrate faster MTS learning.';
    case 8
        a=fig_main8_psd(cfg.source_fig_root);
        fig.Position=a.figs.Position;
        native(a.figs,[0 0 1 1]); close(a.figs);
        sources=a.source; notes=a.notes;
    otherwise
        error('fig_grouped_main:BadGroup','Unknown main group.');
end
% Flatten layout containers into ordinary native axes for portable export.
flat=figure('Visible','off','Color','w','Position',fig.Position);
if ismember(group,[1 3])     % Figure 2's sheet is the whole canvas (second round, 2026-11-22)
    copy_axes(fig,flat,[.025 .025 .95 .95]);
else
    copy_axes(fig,flat,[0 0 1 1]);
end
close(fig); fig=flat;
if ismember(group,[1 2 3 8])
    set(findall(fig,'-property','FontSize'),'FontSize',14);
    if group==2
        % Type by role (manuscript_style: axis labels label_fs, titles
        % title_fs, panel letters letter_fs), after the line above.
        canvas_type(fig);
    elseif group==3
        drawnow;
        assert(max(abs(fig.Position(3:4)-canvas_px))<1,'fig_grouped_main:CanvasShrunk', ...
            'Figure 3 is %g x %g px, not the %g x %g px of its layout (larger than the screen?).',fig.Position(3:4),canvas_px);
        canvas_type(fig);   % type by role (manuscript_style), as fig_main3_stability set it
        set(findall(fig,'Tag','ritz_inset'),'FontSize',9); set(findall(fig,'-regexp','Tag','^ritz_(annotation|tick_label)$'),'FontSize',9);
    end
else
    set(findall(fig,'Type','axes'),'FontSize',10);
end
if group==4, style_main4_grouped(fig); end
if group==5, style_main5_grouped(fig,margin_names,gain_names); end
if group==6, style_main6_grouped(fig,tau_names); end
tag=sprintf('Fig_Main%d_Grouped',group);
if group==3 && cfg.show_lambda_row, tag=[tag '_withLambda']; end
if group==3 && strcmp(cfg.spectra_source,'local_lyapunov'), tag=[tag '_switch']; end
if group==3 && cfg.ritz_overlay
    tag=[tag '_ritz'];
    if ~strcmp(cfg.ritz_style,'density'), tag=[tag '_' cfg.ritz_style]; end
    if strcmp(cfg.ritz_scaling,'type_sd'), tag=[tag '_typesd']; end
    if cfg.ritz_inset, tag=[tag '_inset']; end
end
if group==3 && cfg.real_histogram_row, tag=[tag '_realhist']; end
if ~isempty(cfg.fig_tag), tag=cfg.fig_tag; end   % the registry's name wins over the name by options
% The column dividers of groups 2 and 3, placed again on this canvas: the
% panels were copied from a figure of another size, where type in points
% took another share of the width (column_dividers; none in other groups).
drawnow; column_dividers(fig);
out=struct('figs',fig,'files',{{}},'source',{sources});
if cfg.save
    if ~isfolder(outdir), mkdir(outdir); end
    % Remove this tag's previous outputs first, as save_figure_stable does.
    for ext={'.png','.fig','.svg'}
        old=fullfile(outdir,[tag ext{1}]);
        if isfile(old), delete(old); end
    end
    % PNG plus editable MATLAB figure: local-rate traces make SVG needlessly large.
    drawnow;
    true_minus_ticks(fig);   % the true minus on every numeric tick label, last before export
    if ismember(group,[1 2 3 4 5 6 8]), pad={'Padding',20}; else, pad={}; end
    % exportgraphics was seen (2026-11-12, worker session, invisible figures,
    % 3630 x 1222 monitor layout) to resize the figure to 1313 x 1008 during
    % every other export, so every other PNG came out on a mostly blank
    % canvas with small type and the .fig was saved at that size. Not
    % reproduced at the start of the session; the cause was not found. Detect
    % the resize, restore the size and export again.
    % Figures 2 and 3 (groups 2, 3) are exported as the composites are
    % (save_some_figs_to_folder_2's png_resolution): 600 dpi, lowered so the
    % longer side stays within 4000 px, and an SVG beside the PNG (Plan 3 fix
    % X1: they came out at a fixed 200 dpi, about 1800 px wide, and with no
    % SVG, since cfg.svg is off by default). The appendix groups keep 200 dpi.
    res=200; want_svg=cfg.svg;
    if ismember(group,[2 3])
        pad=canvas_export_args();   % Figures 2 and 3: the whole canvas, untrimmed, like the other 16
        px=getpixelposition(fig);
        res=min(600,floor(4000*get(groot,'ScreenPixelsPerInch')/max(px(3:4))));
        want_svg=true;
    end
    pos=fig.Position;
    for attempt=1:3
        exportgraphics(fig,fullfile(outdir,[tag '.png']),'Resolution',res,pad{:});
        if isequal(fig.Position(3:4),pos(3:4)), break; end
        fig.Position=pos; drawnow;
        if attempt==3
            warning('fig_grouped_main:ExportResized', ...
                'exportgraphics resized %s on every attempt; the PNG may be on the wrong canvas.',tag);
        end
    end
    savefig(fig,fullfile(outdir,[tag '.fig']));
    if want_svg
        exportgraphics(fig,fullfile(outdir,[tag '.svg']),'ContentType','vector',pad{:});
        if ~isequal(fig.Position(3:4),pos(3:4)), fig.Position=pos; end
    end
    out.files=existing_outputs(outdir,tag);
    fid=fopen(fullfile(outdir,[tag '_provenance.md']),'w'); guard=onCleanup(@()fclose(fid));
    fprintf(fid,'# Main group %d\n\nRun: `%s`\n\n',group,cfg.run_dir);
    for j=1:numel(sources), fprintf(fid,'- Source: `%s`\n',string(sources{j})); end
    fprintf(fid,'\n'); for j=1:numel(notes), fprintf(fid,'%s\n\n',notes{j}); end
    if (group==3 && cfg.real_histogram_row) || (group==2 && ~isempty(table_text))
        % The numbers of row (D) and its caption sentence.
        tid=fopen(fullfile(outdir,[tag '_table.md']),'w'); tguard=onCleanup(@()fclose(tid));
        fprintf(tid,'%s\n',table_text);
    end
end
    function pan=panel(pos)
        pan=uipanel(fig,'Units','normalized','Position',pos,'BorderType','none','BackgroundColor','w');
    end
    function native(src,pos)
        drawnow; copy_axes(src,fig,pos);
    end
    function external(f,pos,msg)
        if ~isempty(f) && isfile(f)
            ax=axes(panel(pos),'Position',[0 0 1 1]); imshow(imread(f),'Parent',ax); sources{end+1}=f;
        else
            ax=axes(panel(pos)); axis(ax,'off'); text(ax,.5,.5,msg,'Units','normalized','HorizontalAlignment','center','FontSize',15); notes{end+1}=msg;
        end
    end
    function banner(msg)
        ax=axes(fig,'Position',[.02 .955 .96 .04]); axis(ax,'off'); text(ax,.5,.5,msg,'Units','normalized','HorizontalAlignment','center','FontSize',13,'FontWeight','bold');
    end
end
function names=tau_drawn_conditions(tau_dir,requested)
% The conditions fig_sfa_EOC_allStd drew from the tau sweep in tau_dir: every
% condition the sweep holds when nothing is selected, else the selection
% intersected with them in the selection's order (that figure's documented
% rule). Read from the sweep's saved summary, so the panels can be titled by
% NAME even when there is only one (fig_sfa_EOC_allStd leaves a single panel
% untitled).
f=fullfile(tau_dir,'param_space_summary.mat');
if isfile(f)
    S=load(f,'summary_data'); conds=S.summary_data.conditions;
else
    psa=ParamSpaceAnalysis2.from_dir(tau_dir); conds=psa.conditions;
end
held=cellfun(@(c)c.name,conds,'UniformOutput',false);
if isempty(requested) || ((ischar(requested) || isstring(requested)) && all(strlength(requested)==0))
    names=held; return
end
requested=cellstr(requested);
names=requested(ismember(requested,held));
end
function tf=is_absolute(p)
tf=startsWith(p,'/') || ~isempty(regexp(p,'^[A-Za-z]:','once'));
end
function v=onoff(b)
if b, v='on'; else, v='off'; end
end
function copy_axes(src,dst,pos)
% Copy data graphics, legends and colorbars together so associations survive.
drawnow;
h=findall(src,'-isa','matlab.graphics.axis.Axes','-or','Type','legend','-or','Type','colorbar');
if isempty(h), return; end
rect=zeros(numel(h),4);
for k=1:numel(h), rect(k,:)=getpixelposition(h(k),true); end
sz=getpixelposition(src); rect=rect./[sz(3:4) sz(3:4)];
new=copyobj(h,dst);
for k=1:numel(new)
    new(k).Units='normalized';
    new(k).Position=[pos(1:2)+rect(k,1:2).*pos(3:4),rect(k,3:4).*pos(3:4)];
    if isa(new(k),'matlab.graphics.axis.Axes'), new(k).PositionConstraint='innerposition'; end
end
end
