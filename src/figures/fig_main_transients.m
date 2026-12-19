function out = fig_main_transients(cfg)
% FIG_MAIN_TRANSIENTS The merged transients figure: brief expansions when the input changes, the reshaped spectrum, selective amplification.
%
%   out = FIG_MAIN_TRANSIENTS('run_dir', d)
%
% Plan 4 (2026-11-29), section 2.4: the former Figure 3 (fig_main3_grouped)
% and the first row of the former Figure 4 (fig_main6_grouped) in one
% figure, registry name fig_main_transients_grouped, tag
% Fig_Main_Transients_Grouped. Reads saved stages only; simulates nothing;
% errors through resolve_data_file when a stage is missing. One column per
% condition in rows (A) to (D):
%
%   (A)  the input to 12 E and 12 I neurons: a new spatial pattern every
%        step (stage local_lyapunov). When the run was made with
%        'input_directions', the steps that are not random carry a letter
%        (P push-pull, S shared, W worst case) and a key under the row; the
%        letters have the colors of the same inputs' curves in (F).
%   (B)  expansion, the positive local growth summed over the tracked
%        directions (bits/s), with the full-window lambda_1 above each
%        column. 0 to 75 bits/s in every column, larger peaks clipped; with
%        labeled switches one square-root axis that holds every peak, and
%        the letters at the moments of those switches (expansion_scale).
%   (C)  the eigenvalues of the full Jacobian at the sampled states of that
%        run, pooled, as a density, WITH THE PREDICTED EDGE OF THE BULK
%        drawn over it (stage switch_boundary): dashed, the circle of the
%        frozen gains, |1 + tau_d z| = R_frozen; solid in the condition's
%        color, the curve R(z) = |1 + tau_d z| with the slow variables
%        free. Both are medians over the sampled states
%        (run_switch_boundary_stage says why). Without slow variables the
%        two coincide and one solid circle is drawn.
%   (D)  those eigenvalues projected on the real axis, per snapshot, log
%        counts.
%   (E)  the non-normal amplification margin per condition (stage
%        eig_heatmap).
%   (F)  the gain of the active dendritic propagator over time for
%        opposite-signed input to E and I (push-pull) against shared input
%        (stage transient_gain); with labeled switches also the worst case,
%        the three under the letters P, S, W of row (A). Gains are per unit
%        input: every curve starts at 1 (SRNNCellTypePairs.transient_gain
%        normalizes each direction).
%
% Rows (A) to (D) are fig_main3_stability's drawing (spectra_source
% 'local_lyapunov', real_histogram_row true) on a tighter row geometry
% (its option 'geometry'); (E) and (F) are draw_margin_and_gain's, the
% drawing of fig_main6_amplification's first row, with two directions.
% The two are stacked with composite_figure on the common canvas
% (manuscript_style: canvas_w wide, at most canvas_max_h tall).
%
% Fig_Main_Transients_Grouped_table.md: a caption paragraph, the notes and
% numbers of rows (A) to (D), how the boundary of (C) compares with the
% eigenvalues under it, and the numbers of (E) and (F).
% Fig_Main_Transients_Grouped_provenance.md: the run and the files read.
%
% Options: run_dir, out_dir, save, visible, verbose, preset_name (unused),
% conditions (select_conditions), gain_window_s (the stretch of the horizon
% shown in F, 2 s), boundary (true; false leaves the overlay of (C) off and
% does not read the switch_boundary stage), expansion_scale ('auto': the
% square-root axis when the run has labeled switches and a peak above 75
% bits/s, else linear 0 to 75; 'linear'; 'sqrt'), fig_tag.
%
% See also: fig_main3_stability, draw_margin_and_gain, switch_boundary_load,
%           run_switch_boundary_stage, run_local_lyapunov, composite_figure

arguments
    cfg.verbose     (1,:) char    = 'minimal'
    cfg.out_dir     (1,:) char    = ''
    cfg.save        (1,1) logical = true
    cfg.visible     (1,1) logical = false
    cfg.run_dir     (1,:) char    = ''
    cfg.preset_name (1,:) char    = ''    % unused
    cfg.conditions                = {}    % names to draw, in order; empty = all the local_lyapunov stage holds
    cfg.gain_window_s (1,1) double {mustBePositive} = 2
    cfg.boundary    (1,1) logical = true
    cfg.expansion_scale (1,:) char {mustBeMember(cfg.expansion_scale, {'auto', 'linear', 'sqrt'})} = 'auto'
    cfg.fig_tag    (1,:) char    = 'Fig_Main_Transients_Grouped'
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

%% ------------------------------------------------------------------------
function out = build(cfg, out_dir)
st = manuscript_style();
f_ll = resolve_data_file('', cfg.run_dir, {fullfile(cfg.run_dir, 'local_lyapunov')}, 'local_lyapunov_data.mat', ...
    'Run the stage local_lyapunov first');
L = load(f_ll, 'cond_names', 'settings');
names = select_conditions(L.cond_names, cfg.conditions);
directions = {};
if isfield(L.settings, 'input_directions'); directions = L.settings.input_directions; end
labeled = ~isempty(directions) && any(~strcmp(directions, 'random'));
S = switch_styles();

% ROW (B)'S AXIS. The random-switch figure keeps fig_main3_stability's 0 to
% 75 bits/s (Tom, 2026-11-22; its few larger peaks are clipped). With
% labeled switches the peaks ARE the result (364 bits/s after the push-pull
% switch in the single-timescale column, 90 in the multiple-timescale one,
% against a running 20 to 60 without adaptation), so nothing is clipped:
% one shared axis from 0 to the next multiple of 5 in the square root above
% the largest value, drawn on a square-root scale with the ticks labeled in
% bits/s. Linear to 400 would flatten every column but one to a line on
% the floor, and a logarithmic axis cannot hold the zeros.
exp_args = {}; exp_scale = 'linear';
if strcmp(cfg.expansion_scale, 'sqrt') || (strcmp(cfg.expansion_scale, 'auto') && labeled)
    peak = expansion_peak(f_ll, names);
    if peak > 75 || strcmp(cfg.expansion_scale, 'sqrt')
        root_top = 5 * ceil(sqrt(peak) / 5);
        step = 5 * ceil(root_top / 20);              % at most five ticks: 0, 25, 100, 225, 400 for a top of 400
        exp_scale = 'sqrt';
        exp_args = {'expansion_ylim', [0 root_top ^ 2], 'expansion_scale', 'sqrt', 'expansion_ticks', (0:step:root_top) .^ 2};
    end
end

% ROWS (A) TO (D): fig_main3_stability on this figure's row geometry.
% Inches, from the top of the block: the two-line column titles, the input
% row, (with labeled switches) the key's line, the expansion row with its
% time axis, the heat map (as tall as its column is wide: the window is
% square in 1/s, so the predicted circle is drawn round), the histogram row.
% With labeled switches the input and the expansion rows are taller by the
% band that holds the letters (the input row was 0.60 in with the band
% inside it, and its tick labels ran into each other). The page was full
% (11.775 in of canvas_max_h 11.8), so that height and the key's line come
% out of the histogram row and the two gaps around the heat map, and the
% page is 11.775 in again.
COL_W = 0.205;                                   % fig_main3_stability's column width, in canvas widths
h_title = 0.62; h_input = 0.60 + 0.15 * labeled; h_key = 0.28 * labeled; gap_ab = 0.45; h_exp = 1.05;
gap_bc = 0.92 - 0.05 * labeled; h_heat = COL_W * st.canvas_w; gap_cd = 0.86 - 0.05 * labeled;
h_hist = 0.90 - 0.10 * labeled; h_foot = 0.60;
H = h_title + h_input + h_key + gap_ab + h_exp + gap_bc + h_heat + gap_cd + h_hist + h_foot;
y_hist = h_foot; y_heat = y_hist + h_hist + gap_cd; y_exp = y_heat + h_heat + gap_bc;
y_input = y_exp + h_exp + gap_ab + h_key;
geometry = struct('fig_h_in', H, 'input', [y_input h_input] / H, 'exp', [y_exp h_exp] / H, ...
    'heat', [y_heat h_heat] / H, 'hist', [y_hist h_hist] / H, 'cbar', [y_heat + 0.05, h_heat - 0.10] / H, ...
    'div', [0.12, H - 0.12] / H);
if strcmp(exp_scale, 'sqrt')
    % Row (B)'s tick labels have three digits on this axis (400), and its
    % two-line name then began 2 px left of the canvas (moving the name
    % alone put it against the tick labels). The first column starts 0.07
    % in further right and the gaps between the columns give it; the third
    % column and the color bar stay where they were.
    geometry.col_x0 = 0.108; geometry.col_gap = 0.085;
end
a =fig_main3_stability(cfg.run_dir, names, 'spectra_source', 'local_lyapunov', 'real_histogram_row', true, ...
    'geometry', geometry, exp_args{:});

% (E) AND (F): the margin and the gain along the population directions.
% With labeled switches (F) shows the three inputs row (A) names, under the
% same letters and in the colors of the letters (Tom, 2026-12-01: "the
% scenarios in A with P, S, and W, are also shown in F"); without them, the
% two population directions as before.
if labeled
    gain_args = {'directions', {S.gain}, 'labels', arrayfun(@(s) sprintf('%s: %s', s.code, s.short), S, 'UniformOutput', false)};
else
    gain_args = {'directions', {'G_ei_diff', 'G_ei_sum'}};
end
[f_ef, t_ef, src_ef, gain_key] = draw_margin_and_gain(cfg, cfg.run_dir, st.canvas_w, ...
    gain_args{:}, 'fig_h', 3.2, 'bottom', 1.3, 'panel_h', 1.4);

% The first block keeps its own row letters (no strip above it).
[fig, B] = composite_figure({struct('fig', a.figs, 'width', st.canvas_w, 'strip', 0), ...
    struct('fig', f_ef, 'width', st.canvas_w, 'strip', [])}, ...
    'visible', cfg.visible, 'margin', [0 0 0.05 0.05], 'row_gap', 0.08, 'width', st.canvas_w);
ef = B{2}(1).ax;                                 % the margin, then the gain panels, left to right
composite_letter(fig, B{2}(1), 'E', ef(1));
composite_letter(fig, B{2}(1), 'F', ef(2));

% THE PREDICTED EDGE on the heat maps.
boundary_text = ''; sources = [a.source, src_ef];
if cfg.boundary
    Bd = switch_boundary_load(cfg.run_dir, names);
    sources{end + 1} = Bd.file;
    boundary_text = draw_boundary(fig, names, Bd, a.source, st);
end
if labeled
    label_switches(fig, names, directions, L.settings.step_duration_s, [y_input - 0.06, H] / H, st, S, gain_key);
end
% Row (D)'s axis name, "Eigenvalues per snapshot", is longer than the row
% is tall on this page, in two lines too (it ran into the row's letter and
% off the canvas's left edge). It is written once, horizontally, above the
% first panel's top left corner, in the strip that holds the letter.
ax_d = findobj(fig, 'Type', 'axes', 'Tag', 'stability_r4_c1');
ylabel(ax_d, '');
text(ax_d, 0, 1.08, 'Eigenvalues per snapshot', 'Units', 'normalized', 'VerticalAlignment', 'bottom', ...
    'FontSize', st.tick_fs, 'Clipping', 'off', 'Tag', 'histogram_axis_name');
% Row (D)'s ticks are every second decade (0.1, 10, 1000), and its tallest
% bar, the spike at -1/tau_d, ends a little under 1000 (815 on the paper's
% run), so the axis stopped short of its top tick and showed two. The axis
% is carried up to that decade when the data come within a factor two of it.
for c = 1:numel(names)
    ax = findobj(fig, 'Type', 'axes', 'Tag', sprintf('stability_r4_c%d', c));
    next = ax.YTick(end) * 100;
    if strcmp(ax.YScale, 'log') && ax.YLim(2) < next && ax.YLim(2) >= next / 2
        ax.YLim(2) = next; ax.YTick(end + 1) = next;
        ax.YTickLabel = arrayfun(@(v) sprintf('%g', v), ax.YTick, 'UniformOutput', false);
    end
end
canvas_type(fig);
column_dividers(fig);                            % the type is final: the dividers clear of it
if cfg.boundary
    % After the dividers: the key spans the columns and would be measured
    % as part of one of them.
    boundary_key(fig, names, Bd, st);
    place_boundary_key(fig);
end

caption = caption_text(cfg, names, L.settings, directions, labeled, exp_scale);
notes = strjoin(a.notes, [newline newline]);
parts = {'Rows A to D (fig_main3_stability: local_lyapunov, its spectra)', sprintf('%s\n\n%s', notes, a.table_text)};
if cfg.boundary
    parts(end + 1, :) = {'The predicted edge in row C (switch_boundary)', boundary_text};
end
parts(end + 1, :) = {'Panels E and F (eig_heatmap, transient_gain)', ...
    strrep(strrep(t_ef, 'panels A and B', 'panels E and F'), 'Panel A:', 'Panel E:')};
parts{end, 2} = strrep(parts{end, 2}, 'Panel B:', 'Panel F:');
out = composite_save(fig, cfg, out_dir, cfg.fig_tag, ...
    'Main figure: brief transient expansions, reshaped spectra, selective amplification', caption, parts, flat_sources(sources));
out.notes = a.notes;
if cfg.save
    out.files{end + 1} = write_provenance(out_dir, cfg, out.source, a.notes);
end
end

%% ------------------------------------------------------------------------
function txt = draw_boundary(fig, names, Bd, stability_sources, st)
% The frozen circle and the edge with the slow variables free, on each
% heat map (axes stability_r3_c<k>); returns the comparison with the
% eigenvalues drawn under it, as markdown.
f_spec = stability_sources{1};
if iscell(f_spec); f_spec = f_spec{1}; end
E = load(f_spec, 'evals_by_cond', 'cond_names');
[~, e_idx] = select_conditions(E.cond_names, names);
th = linspace(0, 2 * pi, 721);
rows = {'| condition | frozen edge (s^-1) | predicted edge, median boundary (s^-1) | predicted edge per state, min to max (s^-1) | rightmost eigenvalue per state, median (max) (s^-1) | eigenvalues off the real axis: share outside the boundary | their 99.9 % real part (s^-1) | eigenvalues right of zero per state | of them outside the boundary |', ...
    '|---|---|---|---|---|---|---|---|---|'};
for c = 1:numel(names)
    ax = findobj(fig, 'Type', 'axes', 'Tag', sprintf('stability_r3_c%d', c));
    assert(isscalar(ax), 'fig_main_transients:HeatAxes', 'Heat-map panel %d was not found on the composite.', c);
    r = Bd.results(c); col = st.condition_color(names{c});
    xl = ax.XLim; yl = ax.YLim;
    hold(ax, 'on');
    zc = (r.R_frozen_median * exp(1i * th) - 1) / r.tau_d;
    [h, sg, wf] = switch_boundary_height(r, Bd.settings);
    % A dendritic time constant per neuron: the frozen boundary is the
    % contour of the median frozen plane (an almost-circle), not a circle
    % (item 10 of docs/TAU_D_SPREAD_DEFINITIONS.md, FractionalReservoirRust).
    per_neuron = isfield(r, 'R_frozen_plane') && ~isempty(r.R_frozen_plane);
    frozen_edge = (r.R_frozen_median - 1) / r.tau_d;
    if per_neuron
        hf = switch_boundary_height(r, Bd.settings, 'R_frozen_plane');
        zc = contour_points(contourc(sg, wf, hf', [0 0]));
        frozen_edge = r.edge_frozen_median;
    end
    if r.has_slow
        if xl(1) < sg(1) || xl(2) > sg(end) || yl(2) > wf(end)
            warning('fig_main_transients:Grid', ...
                'The switch_boundary grid ([%g, %g] x +-%g) does not cover the heat map''s window of %s ([%g, %g] x +-%g).', ...
                sg(1), sg(end), wf(end), names{c}, xl(1), xl(2), yl(2));
        end
        plot(ax, real(zc), imag(zc), '--', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.2, 'Tag', 'boundary_frozen');
        M = contourc(sg, wf, h', [0 0]);
        k = 1;
        while k < size(M, 2)
            n = M(2, k);
            plot(ax, M(1, k + 1:k + n), M(2, k + 1:k + n), '-', 'Color', col, 'LineWidth', st.line_lw, 'Tag', 'boundary_free');
            k = k + n + 1;
        end
    else
        % No slow variables: the frozen circle (with a time constant per
        % neuron, the frozen plane's contour) is the boundary.
        plot(ax, real(zc), imag(zc), '-', 'Color', col, 'LineWidth', st.line_lw, 'Tag', 'boundary_free');
    end
    ax.XLim = xl; ax.YLim = yl;

    % How the boundary sits on the eigenvalues it is drawn over.
    ev = E.evals_by_cond{e_idx(c)};
    n_states = numel(r.t);
    per_state = reshape(ev, [], n_states);
    absc = max(real(per_state), [], 1);
    in_grid = real(ev) >= sg(1) & real(ev) <= sg(end) & abs(imag(ev)) <= wf(end);
    hv = nan(size(ev));
    hv(in_grid) = interpn(sg, wf, h, real(ev(in_grid)), imag(ev(in_grid)));
    off = abs(imag(ev)) > 0.5 & in_grid;         % complex pairs: network modes, not the single-neuron slow band on the axis
    right = real(ev) > 0;
    rows{end + 1} = sprintf('| %s | %+.2f | %+.2f | %+.2f to %+.2f | %+.2f (%+.2f) | %.2f %% of %d | %+.2f | %.2f | %.2f |', ...
        names{c}, frozen_edge, r.edge_median, min(r.edge_states), max(r.edge_states), ...
        median(absc), max(absc), 100 * mean(hv(off) < 0), nnz(off), quantile(real(ev(off)), 0.999), ...
        nnz(right) / n_states, nnz(right & hv < 0) / n_states); %#ok<AGROW>
end
m = Bd.results(1).match;
txt = sprintf(['# The predicted edge of the bulk on row (C)\n\nStage switch_boundary (`%s`): the switching run of the ' ...
    'local_lyapunov stage made again and its %d sampled states taken (t = %g to %g s); same run as the eigenvalues'': %s. ' ...
    '%s\n\nDashed: |1 + tau_d z| = R_frozen, the median over the states of the frozen radius. Solid, condition color: ' ...
    'R(z) = |1 + tau_d z| for the median over the states of the predicted radius R(z). Edge = the largest real part on ' ...
    'the curve. "Off the real axis" = |Im| > 0.5 s^-1 inside the grid.\n\n%s\n'], ...
    Bd.file, numel(Bd.results(1).t), Bd.results(1).t([1 end]), m.text, Bd.settings.pooling, strjoin(rows, newline));
if isfield(Bd.results, 'R_frozen_plane') && ~isempty(Bd.results(1).R_frozen_plane)
    txt = sprintf(['%s\nA DENDRITIC TIME CONSTANT PER NEURON (tau_d = %.3g s the nominal value): the bulk is where ' ...
        'R~(z) >= 1, R~ the radius of the gains filtered by each neuron''s dendrite, d_j / (1 + z tau_j); the planes ' ...
        'are saved as R~(z) |1 + tau_d z|, so the curves above are exact. Dashed: the contour of the median over the ' ...
        'states of the frozen plane (an almost-circle), and the frozen edge its root on the real axis.\n'], ...
        txt, Bd.results(1).tau_d);
end
end

function z = contour_points(M)
% The points of a contourc matrix as one complex row, its pieces separated
% by NaN (so that plot draws each piece and no segment between them).
z = zeros(1, 0);
k = 1;
while k < size(M, 2)
    n = M(2, k);
    z = [z, complex(M(1, k + 1:k + n), M(2, k + 1:k + n)), complex(NaN, NaN)]; %#ok<AGROW>
    k = k + n + 1;
end
end

function boundary_key(fig, names, Bd, st)
% The key of the two curves, a legend of the first heat map that has both;
% placed by place_boundary_key once the type has its size.
c = find([Bd.results.has_slow], 1);
if isempty(c); return; end
ax = findobj(fig, 'Type', 'axes', 'Tag', sprintf('stability_r3_c%d', c));
h1 = plot(ax, NaN, NaN, '--', 'Color', [0.3 0.3 0.3], 'LineWidth', 1.2);
h2 = plot(ax, NaN, NaN, '-', 'Color', st.condition_color(names{c}), 'LineWidth', st.line_lw);
legend(ax, [h1 h2], {'Predicted edge, adaptation frozen', 'Predicted edge, adaptation active'}, ...
    'Orientation', 'horizontal', 'Box', 'on', 'Color', 'w', 'EdgeColor', 'none', 'FontSize', st.tick_fs, ...
    'Location', 'none', 'Tag', 'boundary_key', 'AutoUpdate', 'off');   % white behind it: it crosses the column dividers
end

function place_boundary_key(fig)
% Centered over the three heat maps, just above them (the strip that
% holds the row's letter at the left margin).
lg = findobj(fig, 'Type', 'legend', 'Tag', 'boundary_key');
if isempty(lg); return; end
ax = findobj(fig, 'Type', 'axes', '-regexp', 'Tag', '^stability_r3_c\d+$');
drawnow;
lg.Units = 'inches';
p = cell2mat(arrayfun(@(h) getpixelposition(h) / get(groot, 'ScreenPixelsPerInch'), ax(:), 'UniformOutput', false));
x_mid = (min(p(:, 1)) + max(p(:, 1) + p(:, 3))) / 2;
top = max(p(:, 2) + p(:, 4));
q = lg.Position;
lg.Position = [x_mid - q(3) / 2, top + 0.03, q(3), q(4)];
end

function S = switch_styles()
% The three named inputs: the step name of the local_lyapunov run, the
% letter, the gain the stage transient_gain saved for it (panel F), and the
% two wordings (the key under row (A), the key of panel (F)). The order is
% the order of the keys.
S = struct('name', {'push_pull', 'shared', 'worst_case'}, 'code', {'P', 'S', 'W'}, ...
    'gain', {'G_ei_diff', 'G_ei_sum', 'G_worst'}, ...
    'long', {'push-pull (excite E / inhibit I)', 'shared (excite E / excite I)', 'worst case'}, ...
    'short', {'excite E / inhibit I', 'excite E / excite I', 'worst case'});
end

function peak = expansion_peak(f_ll, names)
% The largest value of row (B) over the columns drawn: the positive local
% rates summed over the tracked directions, in bits/s (fig_main3_stability's
% expression).
D = load(f_ll, 'results');
[~, idx] = select_conditions({D.results.name}, names);
peak = 0;
for i = idx(:)'
    peak = max(peak, max(sum(max(D.results(i).topk.local_LE_spectrum_t, 0), 2)) / log(2));
end
end

function label_switches(fig, names, directions, step_s, key_span, st, S, gain_key)
% A letter over every step that is not random, in each input panel and
% (at the moment of the switch) in each expansion panel, each in the color
% its curve has in panel (F), and the key in one line under the input row
% (figure-normalized axes of the block). The input panels get one y range
% and ticks at zero and at one round value either side of it.
ppi = get(groot, 'ScreenPixelsPerInch');
[~, where] = ismember(directions, {S.name});         % 0 for 'random'
[~, in_key] = ismember({S.gain}, gain_key.keys);
colors = gain_key.colors(in_key, :);                 % by S's order
ax_in = gobjects(1, numel(names));
for c = 1:numel(names)
    ax_in(c) = findobj(fig, 'Type', 'axes', 'Tag', sprintf('stability_r1_c%d', c));
end
yl = [min(arrayfun(@(a) a.YLim(1), ax_in)), max(arrayfun(@(a) a.YLim(2), ax_in))];
m = 10 ^ floor(log10(max(abs(yl))));                 % the largest of 1, 2, 5 x 10^k inside the range
m = m * max([1 2 5] .* ([1 2 5] * m <= max(abs(yl))));
yt = [-m 0 m]; yt = yt(yt >= yl(1) & yt <= yl(2));
for c = 1:numel(names)
    for row = 1:2
        ax = findobj(fig, 'Type', 'axes', 'Tag', sprintf('stability_r%d_c%d', row, c));
        % The letters get a band of their own above the traces: the axis is
        % extended upward by a letter's height (its ticks stay where they were).
        if row == 1; ax.YLim = yl; ax.YTick = yt; end
        lim = ax.YLim; ticks = ax.YTick; tick_labels = ax.YTickLabel;
        px = getpixelposition(ax);
        band = min(0.6, 1.15 * st.tick_fs / 72 * ppi / px(4));   % share of the axis height
        top = lim(1) + diff(lim) / (1 - band);
        for k = find(where > 0)
            % Over the middle of the step in the input row; at the switch
            % itself in the expansion row, where the response is.
            if row == 1; x = (k - 0.5) * step_s; else; x = (k - 1) * step_s; end
            text(ax, x, top, S(where(k)).code, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
                'FontSize', st.tick_fs, 'FontWeight', 'bold', 'Color', colors(where(k), :), 'Tag', 'switch_label');
        end
        ax.YLim = [lim(1) top]; ax.YTick = ticks;
        if strcmp(ax.YTickLabelMode, 'manual'); ax.YTickLabel = tick_labels; end
    end
end
used = unique(where(where > 0), 'stable');
dark = [0.15 0.15 0.15];
key = strjoin(arrayfun(@(i) sprintf('\\bf\\color[rgb]{%.3f,%.3f,%.3f}%s\\rm\\color[rgb]{%.3f,%.3f,%.3f}: %s', ...
    colors(i, :), S(i).code, dark, S(i).long), used, 'UniformOutput', false), '     ');
sep = findobj(fig, 'Type', 'axes', 'Tag', 'column_dividers');
text(sep(1), 0.5, key_span(1), key, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
    'FontSize', st.tick_fs, 'BackgroundColor', 'w', 'Margin', 1, 'Tag', 'switch_key');   % white behind it: it crosses the dividers
end

function caption = caption_text(cfg, names, s, directions, labeled, exp_scale)
if labeled
    in_a = sprintf(['Steps marked with a letter are not random: P push-pull (excite E / inhibit I), S shared (excite E / ' ...
        'excite I), W worst case (the optimal input direction of the active propagator, per condition); each has the ' ...
        'L2 norm %.3g, the root mean square of the random patterns'' norms. Steps: %s. '], ...
        s.input_direction_norm, strjoin(directions, ', '));
    in_f = ['for the three inputs of row (A), under the same letters and in the letters'' colors: P, opposite-signed input ' ...
        'to E and I (excite E / inhibit I); S, shared input (excite E / excite I); W, the worst case, the largest gain ' ...
        'over all inputs at each time (the W step of (A) applies the one direction that attains it at its peak)'];
    in_b = ' The letters mark the moments of the switches to P, S and W.';
else
    in_a = 'Every step is a new random spatial pattern. ';
    in_f = 'for opposite-signed input to E and I (excite E / inhibit I) and for shared input (excite E / excite I)';
    in_b = '';
end
if strcmp(exp_scale, 'sqrt')
    in_b = [' One axis for the three columns, on a square-root scale (ticks in bits/s); nothing is clipped.' in_b];
else
    in_b = [' One axis for the three columns; larger peaks are clipped.' in_b];
end
caption = sprintf(['Main figure (merged transients). Columns of rows (A) to (D): %s, in their colors. ' ...
    '(A) Input to 12 E and 12 I neurons; it changes every %g s. %s' ...
    '(B) Expansion: the positive local growth rates summed over the %d tracked directions, in bits/s; above each ' ...
    'column the Lyapunov exponent lambda_1 over the whole window, [%g, %g] s.%s ' ...
    '(C) Eigenvalues of the full Jacobian at %d states of that run (one per second), pooled, as a density; dashed ' ...
    'green: zero. Over it the predicted edge of the bulk: dashed gray, with the adaptive variables frozen (a circle about ' ...
    '-1/tau_d); solid in the condition''s color, with them active (the curve R(z) = |1 + tau_d z|). Without adaptation ' ...
    'the two are one circle. Medians over the %d states. ' ...
    '(D) The same eigenvalues by real part, per snapshot, logarithmic counts. ' ...
    '(E) Non-normal amplification margin of the dendritic block of the Jacobian, numerical minus spectral abscissa, ' ...
    'per sampled state: line 5 to 95 %%, box the interquartile range, bar the median. ' ...
    '(F) Gain of the active dendritic propagator against time after a perturbation, medians over the regular states, ' ...
    '%s; the first %g s; dashed gray: unity. Every gain is per unit input: the stage transient_gain divides each ' ...
    'direction by its L2 norm, so every curve starts at 1 and the worst case is at or above the others at every ' ...
    'time. Read from `%s`.'], ...
    strjoin(names, ', '), s.step_duration_s, in_a, s.K, s.lya_T_interval, in_b, s.spectra_n_samples, s.spectra_n_samples, ...
    in_f, cfg.gain_window_s, cfg.run_dir);
% A run with a dendritic time constant per neuron (settings.tau_d_spread of
% the local_lyapunov stage): what row (D) shows at -1/tau_d is a band, the
% neurons' own passive rates (item 12 of docs/TAU_D_SPREAD_DEFINITIONS.md).
% Added after the sentence of (D); nothing for a run with one time constant.
if isfield(s, 'tau_d_spread')
    caption = strrep(caption, 'logarithmic counts. ', sprintf(['logarithmic counts; each neuron has its own ' ...
        'dendritic time constant (log-normal spread %s about the nominal tau_d), so the silenced or saturated ' ...
        'neurons, whose eigenvalues are their passive leak rates -1/tau_d,i, form a narrow band around -1/tau_d ' ...
        'rather than a spike. '], strjoin(arrayfun(@(v) sprintf('%g', v), s.tau_d_spread, 'UniformOutput', false), ', ')));
end
end

function s = flat_sources(sources)
% A flat cellstr of the files read (a source figure may return a cell).
s = {};
for k = 1:numel(sources)
    if iscell(sources{k}); s = [s, reshape(sources{k}, 1, [])]; else; s{end + 1} = sources{k}; end %#ok<AGROW>
end
s = unique(s, 'stable');
end

function name = write_provenance(out_dir, cfg, sources, notes)
% <tag>_provenance.md, as fig_grouped_main writes for its groups: the run,
% the files read, the source figure's notes.
name = [cfg.fig_tag '_provenance.md'];
fid = fopen(fullfile(out_dir, name), 'w');
if fid < 0; return; end
guard = onCleanup(@() fclose(fid));
fprintf(fid, '# Merged transients figure\n\nRun: `%s`\n\n', cfg.run_dir);
for k = 1:numel(sources); fprintf(fid, '- Source: `%s`\n', sources{k}); end
fprintf(fid, '\n');
for k = 1:numel(notes); fprintf(fid, '%s\n\n', notes{k}); end
end
