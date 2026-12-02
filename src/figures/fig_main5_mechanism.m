function out = fig_main5_mechanism(cfg)
% FIG_MAIN5_MECHANISM Main Figure 5: what adaptation does to the effective connectivity, and how that holds as the E-to-E imbalance grows.
%
%   out = FIG_MAIN5_MECHANISM('run_dir', d)
%
% The figure plan of 2026-11-21 (manuscript repository,
% docs/Advancing_the_narrative/figures_main_supp_appen.md), registry name
% fig_main5_grouped. Reads the opt-in stage outlier_spectra of ONE run
% directory; simulates nothing; errors (through resolve_data_file, in the
% source figures) when the run does not hold the stage.
%
%   (A)  fig_outlier_plane: reference network (top row) and the E-to-E
%        mean raised by half (bottom row). First column: the LINEAR
%        network of the row's weights (f(x) = x), the eigenvalues of
%        (-I + W)/tau_d, on its own window and scale, with a break in the
%        real axis in the row whose weights make an outlier (Plan 4,
%        FD-059; it replaces the open diamonds the other columns carried).
%        Then one column per condition: the eigenvalues of the frozen-gain
%        effective connectivity W D as rates, the theoretical bulk radius,
%        no break; under each of those panels the neurons on their
%        response curve, E above the curve and I below it, marked E and I.
%        ONE SEED is drawn: the first seed of the stage's index (cfg.seed
%        picks another); the sidecar names it.
%   (B)  fig_outlier_dose, left: detachment of the rightmost frozen-gain
%        eigenvalue over the bulk radius against the structural outlier,
%        with the linear network's detachment Re lambda_1(W)/R_W (open
%        diamonds on a black line).
%   (C)  the same figure, middle: the responsive share of the E neurons.
%   (D)  right: mean E gain over mean I gain.
%
% Both source figures are drawn by their own functions and copied here
% (composite_figure), so the stand-alone appendix versions and this figure
% cannot drift apart. Fig_Main5_Grouped_table.md: a caption paragraph with
% the seed drawn, then the two source figures' own sidecars.
%
% Options: run_dir, out_dir, save, visible, verbose, preset_name (unused),
% conditions (select_conditions), networks (the rows of A), seed, fig_tag.
%
% See also: fig_outlier_plane, fig_outlier_dose, composite_figure,
%           fig_main6_amplification

arguments
    cfg.verbose     (1,:) char    = 'minimal'
    cfg.out_dir     (1,:) char    = ''
    cfg.save        (1,1) logical = true
    cfg.visible     (1,1) logical = false
    cfg.run_dir     (1,:) char    = ''
    cfg.preset_name (1,:) char    = ''    % unused; the preset is recorded in the stage's files
    cfg.conditions                = {}    % names to draw, in order; empty = all the stage ran
    cfg.networks                  = {'reference', 'EEx1p5'}   % the rows of (A)
    cfg.seed double               = []    % the seed drawn in (A); [] = the first of the stage's index
    cfg.fig_tag     (1,:) char    = 'Fig_Main5_Grouped'
end

setup_paths();
out_dir = default_out_dir(cfg.out_dir, mfilename('fullpath'));
% A source figure that is already drawn when a later one fails is closed,
% not left behind.
before = findall(groot, 'Type', 'figure');
try
    out = build(cfg, out_dir);
catch err
    delete(setdiff(findall(groot, 'Type', 'figure'), before));
    rethrow(err);
end
end

function out = build(cfg, out_dir)

% The common canvas (Plan 2, canvas standard; manuscript_style canvas_w).
% Both source figures are DRAWN at the width of their block (fig_w), so
% nothing is scaled when they are copied: the layout is the one made for
% this width, not a larger one shrunk (Plan 3, Figure 5 note 1).
st = manuscript_style();
margin = [0.15 0.1 -0.31 0.1];
width = st.canvas_w - margin(1) - margin(2);
% Tom, 2026-11-22 (second round): the white space under the response-curve
% insets 40 percent smaller, both under the first row of (A) and under its
% second row before (B) to (D); and no dashed radius circles in (A), the
% solid bulk circle kept (the window is still sized from that radius).
% Measured from the lowest inset dot to the top of the next row of axes:
% 0.126 in under row 1 and 0.790 in under row 2 before. The first is set
% by inset_clear (0.08 -> 0.03 in, inset box to the next row), the second
% by the composite's row gap (0.12 -> -0.196 in; the plane figure's own
% bottom margin under its insets and the letters' strip above (B) to (D)
% stay as they were). Tom, 2026-11-23 (third round): the letters E and I
% on the insets about 30 percent closer to the curve (inset_mark_pull).
[f_plane, t_plane, o_plane] = composite_part(@fig_outlier_plane, cfg, 'networks', cfg.networks, 'seed', cfg.seed, ...
    'fig_w', width, 'dashed_circle', false, 'inset_clear', 0.03, 'inset_mark_pull', 0.3);
[f_dose, t_dose] = composite_part(@fig_outlier_dose, cfg, 'fig_w', width);
[fig, B] = composite_figure({struct('fig', f_plane, 'width', width), struct('fig', f_dose, 'width', width)}, ...
    'visible', cfg.visible, 'margin', margin, 'width', st.canvas_w, 'row_gap', 0.12 - 0.316);
% (A) at the height of the condition titles, beside the first panel: the
% plane figure keeps room for its titles above the panels, and a letter in
% the strip above that sat far from the panel (polish list, 2026-11-22). The
% top margin takes the strip back.
composite_letter(fig, B{1}(1), 'A', 'dy', -0.27);
dose_ax = B{2}(1).ax;
letters = 'BCD';
for k = 1:min(3, numel(dose_ax))
    composite_letter(fig, B{2}(1), letters(k), dose_ax(k), 'dy', -0.12);
end
canvas_type(fig, main5_type_exceptions());

caption = sprintf(['Main Figure 5. (A) What adaptation does to the effective connectivity. Rows: the networks %s. ' ...
    'FIRST COLUMN, the linear network of the row''s weights (f(x) = x: no adaptation, no depression, slope 1): the ' ...
    'eigenvalues of its Jacobian (-I + W)/tau_d as rates (s^-1), gray left of the imaginary axis, black right of it, ' ...
    'an outlier clear of the bulk larger and green; gray circle: the theoretical bulk of W. This column has its own ' ...
    'window and scale, and a break in its real axis in the row whose weights make an outlier. OTHER COLUMNS, the ' ...
    'conditions in their colors: eigenvalues of W D (each neuron''s outgoing weights times its gain at a state the ' ...
    'network visits, slow variables held) as rates (s^-1), so the imaginary axis is the stability boundary; solid gray ' ...
    'circle: the theoretical bulk (the dashed calibrated radius of the appendix figure is not drawn here); no break ' ...
    'in the real axis. ONE SEED IS DRAWN in (A): network seed [%d %d], the first of the stage''s index unless another ' ...
    'was asked for. Under each condition panel: the neurons on their response curve, excitatory above the curve (E) ' ...
    'and inhibitory below it (I). (B) to (D), every seed of the stage: against the structural outlier over the bulk ' ...
    'radius, (B) the detachment of the rightmost frozen-gain eigenvalue, and on the black line with open diamonds ' ...
    'that of the linear network, Re lambda_1(W)/R_W, (C) the responsive share of the excitatory neurons, (D) the mean ' ...
    'excitatory gain over the mean inhibitory gain. The sections below are the sidecars of the two source figures, ' ...
    'with every number.'], strjoin(cfg.networks, ', '), o_plane.seed);
out = composite_save(fig, cfg, out_dir, cfg.fig_tag, 'Main Figure 5: mechanism', caption, ...
    {'Panel A (fig_outlier_plane)', t_plane; 'Panels B to D (fig_outlier_dose)', t_dose}, {o_plane.source});
out.seed = o_plane.seed;
out.type_exceptions = main5_type_exceptions();   % for the canvas test (canvas_audit)
end

function ex = main5_type_exceptions()
% The type that may differ from its role's size (canvas_audit), with why.
% None since Plan 3: the insets are large enough for the E and I marks at
% tick_fs (they were 11 pt, the one exception, while the insets were small).
ex = cell(0, 2);
end
