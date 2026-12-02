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
%        (P push-pull, S shared, W worst case) and a key under the row.
%   (B)  expansion, the positive local growth summed over the tracked
%        directions (bits/s), with the full-window lambda_1 above each
%        column.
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
%        (stage transient_gain).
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
% does not read the switch_boundary stage), fig_tag.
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
    cfg.fig_tag     (1,:) char    = 'Fig_Main_Transients_Grouped'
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

% ROWS (A) TO (D): fig_main3_stability on this figure's row geometry.
% Inches, from the top of the block: the two-line column titles, the input
% row, (with labeled switches) the key's line, the expansion row with its
% time axis, the heat map (as tall as its column is wide: the window is
% square in 1/s, so the predicted circle is drawn round), the histogram row.
COL_W = 0.205;                                   % fig_main3_stability's column width, in canvas widths
h_title = 0.62; h_input = 0.60; h_key = 0.28 * labeled; gap_ab = 0.45; h_exp = 1.05 - 0.05 * labeled;   % with the key's line the page is full: the expansion row gives 0.05 in
gap_bc = 0.92; h_heat = COL_W * st.canvas_w; gap_cd = 0.86; h_hist = 0.90; h_foot = 0.60;
H = h_title + h_input + h_key + gap_ab + h_exp + gap_bc + h_heat + gap_cd + h_hist + h_foot;
y_hist = h_foot; y_heat = y_hist + h_hist + gap_cd; y_exp = y_heat + h_heat + gap_bc;
y_input = y_exp + h_exp + gap_ab + h_key;
geometry = struct('fig_h_in', H, 'input', [y_input h_input] / H, 'exp', [y_exp h_exp] / H, ...
    'heat', [y_heat h_heat] / H, 'hist', [y_hist h_hist] / H, 'cbar', [y_heat + 0.05, h_heat - 0.10] / H, ...
    'div', [0.12, H - 0.12] / H);
a = fig_main3_stability(cfg.run_dir, names, 'spectra_source', 'local_lyapunov', 'real_histogram_row', true, ...
    'geometry', geometry);

% (E) AND (F): the margin and the gain along the two population directions.
[f_ef, t_ef, src_ef] = draw_margin_and_gain(cfg, cfg.run_dir, st.canvas_w, ...
    'directions', {'G_ei_diff', 'G_ei_sum'}, 'fig_h', 3.2, 'bottom', 1.3, 'panel_h', 1.4);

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
    label_switches(fig, names, directions, L.settings.step_duration_s, [y_input - 0.06, H] / H, st);
end
% Row (D)'s axis name, "Eigenvalues per snapshot", is longer than the row
% is tall on this page, in two lines too (it ran into the row's letter and
% off the canvas's left edge). It is written once, horizontally, above the
% first panel's top left corner, in the strip that holds the letter.
ax_d = findobj(fig, 'Type', 'axes', 'Tag', 'stability_r4_c1');
ylabel(ax_d, '');
text(ax_d, 0, 1.05, 'Eigenvalues per snapshot', 'Units', 'normalized', 'VerticalAlignment', 'bottom', ...
    'FontSize', st.tick_fs, 'Clipping', 'off', 'Tag', 'histogram_axis_name');
canvas_type(fig);
column_dividers(fig);                            % the type is final: the dividers clear of it
if cfg.boundary
    % After the dividers: the key spans the columns and would be measured
    % as part of one of them.
    boundary_key(fig, names, Bd, st);
    place_boundary_key(fig);
end

caption = caption_text(cfg, names, L.settings, directions, labeled);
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
    if r.has_slow
        if xl(1) < sg(1) || xl(2) > sg(end) || yl(2) > wf(end)
            warning('fig_main_transients:Grid', ...
                'The switch_boundary grid ([%g, %g] x +-%g) does not cover the heat map''s window of %s ([%g, %g] x +-%g).', ...
                sg(1), sg(end), wf(end), names{c}, xl, yl(2));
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
        % No slow variables: the frozen circle is the boundary.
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
        names{c}, (r.R_frozen_median - 1) / r.tau_d, r.edge_median, min(r.edge_states), max(r.edge_states), ...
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

function label_switches(fig, names, directions, step_s, key_span, st)
% A letter over every step that is not random, in each input panel, and
% the key in one line under the row (figure-normalized axes of the block).
CODE = struct('push_pull', 'P', 'shared', 'S', 'worst_case', 'W');
TEXT = struct('push_pull', 'push-pull (excite E / inhibit I)', 'shared', 'shared (excite E / excite I)', ...
    'worst_case', 'worst case');
for c = 1:numel(names)
    ax = findobj(fig, 'Type', 'axes', 'Tag', sprintf('stability_r1_c%d', c));
    % The letters get a band of their own above the traces: the axis is
    % extended upward by a letter's height (its ticks stay where they were).
    yl = ax.YLim; yt = ax.YTick;
    px = getpixelposition(ax);
    band = min(0.6, 1.15 * st.tick_fs / 72 * get(groot, 'ScreenPixelsPerInch') / px(4));   % share of the axis height
    top = yl(1) + diff(yl) / (1 - band);
    for k = find(~strcmp(directions, 'random'))
        text(ax, (k - 0.5) * step_s, top, CODE.(directions{k}), 'HorizontalAlignment', 'center', ...
            'VerticalAlignment', 'top', 'FontSize', st.tick_fs, 'Color', [0.15 0.15 0.15], 'Tag', 'switch_label');
    end
    ax.YLim = [yl(1) top]; ax.YTick = yt;
end
used = unique(directions(~strcmp(directions, 'random')), 'stable');
key = strjoin(cellfun(@(d) sprintf('%s: %s', CODE.(d), TEXT.(d)), used, 'UniformOutput', false), '     ');
sep = findobj(fig, 'Type', 'axes', 'Tag', 'column_dividers');
text(sep(1), 0.5, key_span(1), key, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', ...
    'FontSize', st.tick_fs, 'BackgroundColor', 'w', 'Margin', 1, 'Tag', 'switch_key');   % white behind it: it crosses the dividers
end

function caption = caption_text(cfg, names, s, directions, labeled)
if labeled
    in_a = sprintf(['Steps marked with a letter are not random: P push-pull (excite E / inhibit I), S shared (excite E / ' ...
        'excite I), W worst case (the optimal input direction of the active propagator, per condition); each has the ' ...
        'L2 norm %.3g, the root mean square of the random patterns'' norms. Steps: %s. '], ...
        s.input_direction_norm, strjoin(directions, ', '));
else
    in_a = 'Every step is a new random spatial pattern. ';
end
caption = sprintf(['Main figure (merged transients). Columns of rows (A) to (D): %s, in their colors. ' ...
    '(A) Input to 12 E and 12 I neurons; it changes every %g s. %s' ...
    '(B) Expansion: the positive local growth rates summed over the %d tracked directions, in bits/s; above each ' ...
    'column the Lyapunov exponent lambda_1 over the whole window, [%g, %g] s. ' ...
    '(C) Eigenvalues of the full Jacobian at %d states of that run (one per second), pooled, as a density; dashed ' ...
    'green: zero. Over it the predicted edge of the bulk: dashed gray, with the adaptive variables frozen (a circle about ' ...
    '-1/tau_d); solid in the condition''s color, with them active (the curve R(z) = |1 + tau_d z|). Without adaptation ' ...
    'the two are one circle. Medians over the %d states. ' ...
    '(D) The same eigenvalues by real part, per snapshot, logarithmic counts. ' ...
    '(E) Non-normal amplification margin of the dendritic block of the Jacobian, numerical minus spectral abscissa, ' ...
    'per sampled state: line 5 to 95 %%, box the interquartile range, bar the median. ' ...
    '(F) Gain of the active dendritic propagator against time after a perturbation, medians over the regular states, ' ...
    'for opposite-signed input to E and I (excite E / inhibit I) and for shared input (excite E / excite I); the ' ...
    'first %g s; dashed gray: unity. As saved by the stage transient_gain, the push-pull direction has L2 norm ' ...
    'sqrt(2) and the shared one norm 1, and the gain is not divided by it, so the push-pull curve starts at 1.41 ' ...
    '(ei_direction_vectors). Read from `%s`.'], ...
    strjoin(names, ', '), s.step_duration_s, in_a, s.K, s.lya_T_interval, s.spectra_n_samples, s.spectra_n_samples, ...
    cfg.gain_window_s, cfg.run_dir);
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
