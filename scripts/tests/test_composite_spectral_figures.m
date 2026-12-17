%% test_composite_spectral_figures.m
% The composite figures of the figure plan of 2026-11-21 that are built
% from the spectral stages (Plan 2, package D): fig_main5_mechanism,
% fig_main6_amplification, fig_supp6_grouped, fig_supp7_grouped,
% fig_supp8_grouped, their helpers (composite_figure, composite_letter,
% composite_part, composite_save), the options added to the source figures
% for them, and the export of a figure taller than the screen.
%
% Checks:
%   1. A FIGURE LARGER THAN THE SCREEN IS SAVED WHOLE, twice in a row
%      (save_figure_stable): the PNG has the figure's own proportions, the
%      mark drawn at its very top and the one at its very bottom are both
%      in it, the second save equals the first in size, and the figure
%      keeps the size it was laid out for.
%   2. ONE tiny run directory with the real stages: outlier_spectra (60
%      neurons, 2 seeds, reference, E-to-E x 1.25 and x 1.5, three
%      conditions), eigenvalue_density and frequency_response on its
%      output, outlier_structures (80 neurons, five structures), and, for
%      panels A and B of Figure 6, MADE-UP eig_heatmap and transient_gain
%      files with the fields the figure reads (those stages have their own
%      tests; here only the drawing is exercised).
%   3. Each composite draws from it: one figure, invisible, its PNG and its
%      _table.md written (the caption, the data files, one section per
%      source figure), the panel letters the plan names, and nothing left
%      open but the figure returned. With save false nothing is written.
%   4. What the plan asks of the panels: Figure 5 has the E and I marks on
%      every inset and names the drawn seed (the stage's first) in its
%      sidecar; Figure 6's frequency panels are the reference network only,
%      carry their own frequency-axis labels, and leave out the middle
%      panel; S6 draws one cumulative panel per network, titled; S7 has
%      panel C, the dwell time of the reference, with its key (FD-057).
%   5. The source figures' new options: fig_freqresp_network networks and
%      panels (the table still has every network's row it was asked for),
%      fig_freqresp_plane networks and sentence-case titles, a network the
%      stage lacks is an error; fig_eigdens_radial panels; `images` false
%      writes the sidecar and no image; fig_ostruct_summary keeps negative
%      detachments on its axis.
%   6. Each composite errors on an empty run directory (resolve_data_file).
%
% Asserts; prints one PASS line. A few minutes (the stages). Assumes
% setup_paths has run and a pool allocation is set (pool_set(0) will do).
%
% NOT TESTED HERE: how the pictures look at 500 neurons (looked at by eye
% on data/narrative_essential_spectral, 2026-11-21), the composites through
% make_all_paper_figures (wired by package A), and panels A and B of
% Figure 6 on real stage output (drawn by eye from data/mu7chain_AC_fastmedium).
%
% See also: composite_figure, fig_main5_mechanism, fig_main6_amplification,
%           test_outlier_figures, test_frequency_response_stage

%% 1. A figure larger than the screen is saved whole
scr = get(groot, 'ScreenSize'); ppi = get(groot, 'ScreenPixelsPerInch');
tall = [8, max(16, 1.4 * scr(4) / ppi)];                   % inches; well above the screen's height
big_dir = tempname; cleanup_big = onCleanup(@() rmdir_if(big_dir));
fig = figure('Color', 'w', 'Units', 'inches', 'Position', [0.5 0.5 tall], 'Visible', 'off');
ax = axes(fig, 'Units', 'inches', 'Position', [0 0 tall], 'Visible', 'off', 'XLim', [0 1], 'YLim', [0 tall(2)]);
hold(ax, 'on');
plot(ax, [0.1 0.9], tall(2) - [0.1 0.1], 'k-', 'LineWidth', 4);    % a tenth of an inch from the top
plot(ax, [0.1 0.9], [0.1 0.1], 'k-', 'LineWidth', 4);              % and from the bottom
sizes = zeros(2, 2);
for pass = 1:2
    save_figure_stable(big_dir, 'Tall', fig);
    A = imread(fullfile(big_dir, 'Tall.png'));
    sizes(pass, :) = [size(A, 1), size(A, 2)];
    ink = find(any(any(A < 128, 3), 2));
    per_in = size(A, 1) / tall(2);
    assert(abs(size(A, 1) / size(A, 2) - tall(2) / tall(1)) < 0.01, 'pass %d: the PNG has the figure''s proportions', pass);
    assert(~isempty(ink) && ink(1) < 0.25 * per_in && ink(end) > size(A, 1) - 0.25 * per_in, ...
        'pass %d: the marks at the top and at the bottom are both in the PNG (ink rows %d to %d of %d)', pass, ink(1), ink(end), size(A, 1));
    assert(max(abs(fig.Position(3:4) - tall)) < 1e-6, 'pass %d: the figure keeps its size', pass);
    svg = fileread(fullfile(big_dir, 'Tall.svg'));
    hgt = regexp(svg, 'height="([\d.]+)mm"', 'tokens', 'once');
    assert(~isempty(hgt) && abs(str2double(hgt{1}) / 25.4 - tall(2)) < 0.05, 'pass %d: the SVG is the figure''s height', pass);
    assert(numel(strfind(svg, '<polyline')) == 2, 'pass %d: the SVG has the top mark and the bottom mark', pass);
    assert(~contains(svg, '#010203') && ~contains(svg, '#030201') && isempty(findall(fig, 'Tag', 'print_whole_check')) && ...
        isscalar(findall(fig, 'Type', 'axes')), 'pass %d: the check squares are gone from the file and from the figure', pass);
    corner = A(1:20, 1:20, :);
    assert(all(corner(:) == 255), 'pass %d: the check square is painted out of the PNG', pass);
end
assert(isequal(sizes(1, :), sizes(2, :)), 'the second save is the size of the first');
close(fig);

%% 2. One tiny run directory
tmp = tempname; empty_run = tempname; fig_dir = tempname;
cleanup = onCleanup(@() cellfun(@rmdir_if, {tmp, empty_run, fig_dir}));
mkdir(empty_run);
conditions = {'no_adaptation', 'sfa1_std1', 'sfa3_stdc2'};
t0 = tic;
c = mu7chain_config('essential');
c.verbose = 'near-none';
c.outlier_spectra_n_override = 60;
c.outlier_spectra_networks = {'reference', 'EEx1p25', 'EEx1p5'};
c.outlier_spectra_full_networks = {'reference', 'EEx1p5'};
c.outlier_spectra_conditions = conditions;
c.outlier_spectra_seeds = [1 2; 2 3];
c.outlier_spectra_n_seeds = 2;
c.outlier_spectra_T_settle = 2;
c.outlier_spectra_window_s = 2;
c.outlier_spectra_full_window_s = 2;
c.outlier_spectra_lya_window_s = 1.5;
c.outlier_spectra_n_cal = 3;
c.outlier_spectra_n_null = 4;
c.outlier_spectra_n_shuffle = 3;
c.outlier_spectra_chunk_s = 1;
run_outlier_spectra_stage(c, tmp, outlier_spectra_stage_plan(c));

ce = struct('run_mode', 'essential', 'stages', {{'outlier_spectra', 'eigenvalue_density'}}, 'verbose', 'near-none');
run_eigenvalue_density_stage(ce, tmp, eigenvalue_density_stage_plan(ce));

cf = struct('run_mode', 'essential', 'verbose', 'near-none');
cf.frequency_response = struct('f', logspace(-3, 2, 21), 'f_single', logspace(-3, 2, 41), ...
    'sigma', -12:0.5:8, 'w', 0:1:30, 'n_sample', 60);
run_frequency_response_stage(cf, tmp, frequency_response_stage_plan(cf));

cs = mu7chain_config('essential');
cs.verbose = 'near-none';
cs.outlier_structures_n_override = 80;
cs.outlier_structures_conditions = conditions;
cs.outlier_structures_T_settle = 2;
cs.outlier_structures_window_s = 2;
cs.outlier_structures_lya_window_s = 1.5;
cs.outlier_structures_n_cal = 3;
cs.outlier_structures_n_null = 4;
cs.outlier_structures_n_shuffle = 3;
cs.outlier_structures_chunk_s = 0.7;
cs.outlier_structures_networks = {'lrA1p5W0p0', [], []; 'lrA1p4W0p6', [], []; 'EEx2p0', [], []; 'IIx1p25', [], []};
evalc('run_outlier_structures_stage(cs, tmp, outlier_structures_stage_plan(cs));');

made_up_transient(tmp, [conditions, {'sfa3_std2'}]);     % a fourth condition the selection must leave out
t_stage = toc(t0);

common = {'run_dir', tmp, 'verbose', 'near-none', 'conditions', conditions};
open_before = findall(groot, 'Type', 'figure');

%% 3, 4. The composites
% Figure 5
o = draw(@fig_main5_mechanism, common, fullfile(fig_dir, 'main5'), 'Fig_Main5_Grouped', 'ABCD', ...
    {'Panel A (fig_outlier_plane)', 'Panels B to D (fig_outlier_dose)'});
insets = findall(o.figs, 'Tag', 'fig_outlier_plane_inset');
marks = findall(o.figs, 'Tag', 'fig_outlier_plane_inset_mark');
assert(numel(insets) == 6 && numel(marks) == 12, 'six insets, each with an E and an I');
% Plan 4 (FD-059): A's first column is the linear network; the only
% diamonds left in the figure are B's curve of the linear network; nothing
% written names the rms-gain reference.
assert(numel(findall(o.figs, 'Tag', 'fig_outlier_plane_linear')) == 2, 'Figure 5 (A): a linear panel per row');
dm = findall(o.figs, 'Type', 'line', 'Marker', 'diamond');
assert(isscalar(dm) && strcmp(dm.Tag, 'linear_network_ratio'), 'Figure 5: the one diamond curve is the linear network of (B)');
txt5 = fileread(fullfile(fig_dir, 'main5', 'Fig_Main5_Grouped_table.md'));
assert(~contains(txt5, 'd_rms') && ~contains(lower(txt5), 'uniform-gain') && ~contains(lower(txt5), 'equal-gain') && ...
    ~contains(lower(txt5), 'grey'), 'Figure 5: the sidecar names no rms-gain quantity');
assert(isequal(sort(get(marks, 'String')), sort(repmat({'E'; 'I'}, 6, 1))));
st_ei = manuscript_style();
ei = [st_ei.E_color; st_ei.I_color];
% Tom, 2026-11-23 (G2): the first anchors of the many-neuron color maps
% (inhibitory_colormap rounds MATLAB's default blue to two places); until
% then the model's type colors, SRNNCellTypePairs.type_colors.
e_map = excitatory_colormap(8); i_map = inhibitory_colormap(8);
assert(isequal(ei(1, :), e_map(1, :)) && max(abs(ei(2, :) - i_map(1, :))) < 0.005, ...
    'the manuscript''s one E and one I color are the first anchors of excitatory_colormap and inhibitory_colormap');
for k = 1:numel(marks)
    assert(isequal(marks(k).Color, ei(1 + strcmp(marks(k).String, 'I'), :)), 'the marks are in the manuscript_style E and I colors');
end
for k = 1:numel(insets)
    sc = findall(insets(k), 'Type', 'scatter');
    assert(all(ismember(sc.CData, ei, 'rows')), 'the inset dots are in the manuscript_style E and I colors');
end
la = findall(o.figs, 'Tag', 'panel_letter_A');
assert(isscalar(la), 'one letter (A)');
fig_px = getpixelposition(o.figs);
top_px = max(arrayfun(@(a) sum(subsref(getpixelposition(a, true), substruct('()', {[2 4]}))), findall(o.figs, 'Type', 'axes')));
gap_in = (la.Position(2) * fig_px(4) - top_px) / get(groot, 'ScreenPixelsPerInch');
assert(gap_in < 0.45, '(A) sits %.2f in above the top of its panels: within half an inch', gap_in);
runs = ospec_read_index(tmp);
first_seed = [runs.seed1(1), runs.seed2(1)];
txt = fileread(fullfile(fig_dir, 'main5', 'Fig_Main5_Grouped_table.md'));
assert(isequal(o.seed, first_seed) && contains(txt, sprintf('network seed [%d %d], the first of the stage', first_seed)), ...
    'the seed drawn in A is the stage''s first and the sidecar says so');
titles = arrayfun(@(a) string(strjoin(cellstr(a.Title.String), ' ')), findall(o.figs, 'Type', 'axes'));   % two-line titles (Plan 3 fix X8)
assert(all(ismember(["No adaptation", "Single-timescale adaptation", "Multiple-timescale adaptation"], titles)), 'sentence-case titles');
close(o.figs);
o = fig_main5_mechanism(common{:}, 'seed', [2 3], 'networks', {'EEx1p5'}, 'save', false);
assert(isequal(o.seed, [2 3]) && isempty(o.files) && numel(findall(o.figs, 'Tag', 'fig_outlier_plane_inset')) == 3, 'seed and networks are passed on');
close(o.figs);

% Figure 6
o = draw(@fig_main6_amplification, common, fullfile(fig_dir, 'main6'), 'Fig_Main6_Grouped', 'ABCDE', ...
    {'Panels A and B', 'Panels C and D', 'Panel E'});
net_ax = findall(o.figs, '-regexp', 'Tag', '^freqresp_network_');
assert(isequal(sort(get(net_ax, 'Tag')), {'freqresp_network_reference_c1'; 'freqresp_network_reference_c3'}), ...
    'C and D: the reference network, bulk radius and loop gain; no middle panel');
for k = 1:2
    assert(strcmp(net_ax(k).XLabel.String, 'Frequency (Hz)') && ~isempty(net_ax(k).XTickLabel), 'C and D carry their own frequency axis');
end
% Polish of 2026-11-22 (9 in canvas: 0.8 of the width, the rest is the y axis name and tick labels left of C): C and D fill the width; no bars at the foot of D; one unit on both axes of E.
o.figs.Units = 'inches'; set(net_ax, 'Units', 'inches');
span = max(arrayfun(@(a) sum(a.Position([1 3])), net_ax)) - min(arrayfun(@(a) a.Position(1), net_ax));
assert(span > 0.8 * o.figs.Position(3), 'C and D together take the width of the figure (%.2f of %.2f in)', span, o.figs.Position(3));
assert(isempty(findall(net_ax, 'Type', 'line', 'LineWidth', 3)), 'no bulk-rotation bars on D in the main figure');
mk = findall(net_ax, 'Tag', 'leftover_mode_mark');
assert(~isempty(mk) && numel(unique(round([mk.YData], 9))) == numel(mk), 'D: the leftover-mode triangles one above the other (Plan 3 fix X10)');
labels = get(findall(o.figs, 'Type', 'text', 'Tag', 'complex_plane_axes'), 'String');   % a cell for a name of two lines
labels = string(strtrim(cellfun(@(s) strjoin(cellstr(s), ' '), labels, 'UniformOutput', false)));
assert(any(labels == "Im (s^{-1})") && any(labels == "Re (s^{-1})") && ~any(contains(labels, "rad")), 'E: s^-1 on both axes');
plane_ax = findall(o.figs, '-regexp', 'Tag', '^freqresp_plane_');
assert(numel(plane_ax) == 3 && all(startsWith(get(plane_ax, 'Tag'), 'freqresp_plane_reference_')), 'E: the reference network, one panel per condition');
gain_ax = findall(o.figs, '-regexp', 'Tag', '^main6_gain_');
assert(numel(gain_ax) == 3 && isscalar(findall(o.figs, 'Tag', 'main6_margin')) && isscalar(findall(o.figs, 'Type', 'legend')), ...
    'A and B: one margin panel, a gain panel per selected condition, one legend');
txt = fileread(fullfile(fig_dir, 'main6', 'Fig_Main6_Grouped_table.md'));
assert(contains(txt, '| no_adaptation | Worst case |') && ~contains(txt, 'sfa3_std2'), 'the numbers of A and B, the selected conditions only');
assert(contains(txt, 'radius of the effective connectivity as a perturbation at that frequency sees it') && ...
    contains(txt, 'because the dendrite filters fast input'), 'the caption answers Tom''s question on panel C (notes of 2026-11-22)');
st = manuscript_style(); o.figs.Units = 'inches';
assert(abs(o.figs.Position(3) - st.canvas_w) < 1e-6 && o.figs.Position(4) <= st.canvas_max_h, ...
    'Figure 6 is on the common canvas (%.2f x %.2f in)', o.figs.Position(3:4));
close(o.figs);
assert(throws(@() fig_main6_amplification(common{:}, 'network', 'EEx9p9', 'save', false), 'fresp_pick_networks:NoSuchNetwork'));

% S6
o = draw(@fig_supp6_grouped, common, fullfile(fig_dir, 'supp6'), 'Fig_Supp6_Grouped', 'ABCDEFG', ...
    {'Panel A (fig_eigdens_gains, reference)', 'Panel B, panel 1', 'Panel B, panel 2', 'Panel C (fig_eigdens_measures, reference)', ...
    'Panels D and E (fig_freqresp_single_neuron, neuron 1', 'Panels F and G (fig_freqresp_network, reference, panels 1 and 3)'});
titles = arrayfun(@(a) string(strjoin(cellstr(a.Title.String), ' ')), findall(o.figs, 'Type', 'axes'));
assert(nnz(titles == "Reference") == 1 && nnz(contains(titles, "E-to-E")) == 1, 'B: one cumulative panel per network, titled by it');
assert(numel(findall(o.figs, 'Type', 'axes')) == 2 + 2 + 4 + 2 + 2, 'A two panels, B two, C four, D to G one each');
assert(isscalar(findall(o.figs, 'Tag', 'freqresp_single_gain_1')) && isscalar(findall(o.figs, 'Tag', 'freqresp_single_phase_1')), ...
    'D and E: the gain and the phase of neuron 1 (the E neuron of median rate)');
% F and G (Plan 4): old Main Figure 4 C and D, the reference network, bulk
% radius and loop gain, without the leftover-mode triangles or the bars.
net_ax = findall(o.figs, '-regexp', 'Tag', '^freqresp_network_');
assert(isequal(sort(get(net_ax, 'Tag')), {'freqresp_network_reference_c1'; 'freqresp_network_reference_c3'}), ...
    'F and G: the reference network, bulk radius and loop gain');
g_ax = findall(o.figs, 'Tag', 'freqresp_network_reference_c3');
assert(strcmp(g_ax.YLabel.String, 'Loop gain') && isempty(findall(net_ax, 'Tag', 'leftover_mode_mark')) && ...
    isempty(findall(net_ax, 'Type', 'line', 'LineWidth', 3)), 'G: "Loop gain", no triangles, no bars');
txt = fileread(fullfile(fig_dir, 'supp6', 'Fig_Supp6_Grouped_table.md'));
assert(contains(txt, '(G) Loop gain') && ~contains(lower(txt), 'closed-loop') && contains(txt, 'No triangles are drawn here'), ...
    'S6: the caption says loop gain, never closed-loop gain; the network sidecar says the triangles are left out');
% C (Tom's notes, S6 note 3; Plan 4): a box per condition and panel, and
% in panels 1 to 3 a gray outline box of the reference values beside it,
% right of the measured box, never on it.
gray = [0.45 0.45 0.45];
for q = 1:4
    ax = findall(o.figs, 'Tag', sprintf('eigdens_measures_%d', q));
    boxes = findall(ax, 'Tag', 'eigdens_box');
    assert(isscalar(ax) && numel(boxes) == numel(conditions), 'C panel %d: one box per condition', q);
    refs = findall(ax, 'Tag', 'eigdens_reference_box');
    assert(isempty(findall(ax, 'Tag', 'eigdens_reference')), 'C panel %d: no reference diamonds any more', q);
    assert(numel(refs) == (q < 4) * numel(conditions), 'C panel %d: a reference box per condition in panels 1 to 3 only', q);
    for r = reshape(refs, 1, [])
        c = round(mean(r.XData));
        assert(isequal(r.EdgeColor, gray) && isequal(r.FaceColor, [1 1 1]), 'C panel %d: the reference box is a gray outline', q);
        meds = findall(ax, 'Tag', 'eigdens_reference_median');
        assert(nnz(arrayfun(@(h) abs(mean(h.XData) - mean(r.XData)) < 1e-9, meds)) == 1, ...
            'C panel %d, condition %d: the reference box has its median bar', q, c);
        bx = boxes(arrayfun(@(b) abs(mean(b.XData) - (c - 0.15)) < 1e-9, boxes));
        assert(isscalar(bx) && min(r.XData) > max(bx.XData), 'C panel %d, condition %d: the reference box is right of the measured box', q, c);
    end
end
lg = findall(o.figs, 'Type', 'legend');
assert(isscalar(lg) && all(ismember({'Spike-frequency adaptation and depression', 'Spike-frequency adaptation alone', 'Depression alone'}, lg.String)), ...
    'S6 (D, E): the key names spike-frequency adaptation as such');
st = manuscript_style(); o.figs.Units = 'inches';
assert(abs(o.figs.Position(3) - st.canvas_w) < 1e-6 && o.figs.Position(4) <= st.canvas_max_h, ...
    'S6 is on the common canvas (%.2f x %.2f in)', o.figs.Position(3:4));
close(o.figs);
% A box over the networks, whatever their number (ten in the larger run).
o = fig_eigdens_measures('run_dir', tmp, 'visible', false, 'save', false);
assert(numel(findall(o.figs, 'Tag', 'eigdens_box')) == 4 * numel(conditions), 'fig_eigdens_measures: a box per condition and panel');
close(o.figs);

% S7
o = draw(@fig_supp7_grouped, common, fullfile(fig_dir, 'supp7'), 'Fig_Supp7_Grouped', 'ABC', ...
    {'Panel A (fig_outlier_slow_variables)', 'Panel B (fig_ostruct_summary)', 'Panel C (fig_outlier_dwell)'});
% Panel C (Tom, 2026-11-23, FD-057): the dwell time of the reference, with its key of the two line styles.
lg = findall(o.figs, 'Type', 'legend');
assert(any(arrayfun(@(l) isequal(l.String, {'Gains frozen', 'Full Jacobian'}), lg)), 'S7 (C): the key of the line styles');
assert(contains(fileread(fullfile(fig_dir, 'supp7', 'Fig_Supp7_Grouped_table.md')), '(C) How long the rightmost eigenvalue'), ...
    'S7: the caption paragraph of panel C');
% Without a gallery in the run, B draws every network of the stage under the stage's names.
assert(isempty(o.gallery_keys) && isempty(findall(o.figs, 'Tag', 'slow_variables_filtered')) && ...
    numel(findall(o.figs, 'Tag', 'slow_variables_spectrum')) == 6, ...
    'S7: no gallery, the stage''s own list; A draws every eigenvalue as one cloud per panel, no gray layer');
% Plan 4 (FD-059): B's diamonds are the linear network (the structural
% eigenvalue over the bulk radius of W); the sidecar says how many seeds
% are behind the DRAWN networks and names no rms-gain quantity.
dm = findall(o.figs, 'Type', 'line', 'Marker', 'diamond');
assert(~isempty(dm) && all(strcmp(get(dm, 'Tag'), 'linear_network_ratio')), 'S7 (B): the diamonds are the linear network');
txt7 = fileread(fullfile(fig_dir, 'supp7', 'Fig_Supp7_Grouped_table.md'));
assert(~contains(txt7, 'd_rms') && ~contains(lower(txt7), 'uniform-gain') && ~contains(lower(txt7), 'rms gain') && ...
    ~contains(lower(txt7), 'grey') && ~contains(txt7, 'mode_rho_uniform') && contains(txt7, 'network realization'), ...
    'S7: the sidecar names no rms-gain quantity and says how many realizations the bars span');
% The common canvas (Plan 2, 2026-11-22) replaces the polish's "under 0.9
% of the screen": canvas_w wide, at most canvas_max_h tall.
st = manuscript_style(); o.figs.Units = 'inches';
assert(abs(o.figs.Position(3) - st.canvas_w) < 1e-6 && o.figs.Position(4) <= st.canvas_max_h, ...
    'S7 is on the common canvas (%.1f x %.1f in)', o.figs.Position(3), o.figs.Position(4));
close(o.figs);
% With a gallery (the concept_examples stage, tiny), B draws the gallery's
% structures that the outlier_structures stage ran, in the gallery's order
% and under S3's titles, and names the others.
cg = mu7chain_AC_config('fast');
cg.verbose = 'near-none';
cg.concept_examples_n_override = 80; cg.concept_examples_T = 2; cg.concept_examples_lya_from = 1;
cg.concept_examples_n_trace = 3; cg.concept_examples_n_image = 20;
cg.concept_examples_examples = {'decay', 'reference', 0.15, []};
cg.concept_examples_gallery = {'lowrank_real', 'lrA1p5W0p0', 1, []; 'balanced', 'reference', 1, []; ...
    'II_up', 'IIx1p25', 1, []; 'local_outlier', 'reference', 1, [27 28]};
evalc('run_concept_examples_stage(cg, tmp, concept_examples_stage_plan(cg));');
o = fig_supp7_grouped(common{:}, 'out_dir', fullfile(fig_dir, 'supp7g'));
Fs = ostruct_figure_data(struct('data_file', '', 'run_dir', tmp, 'conditions', {{}}), 'test');
g_keys = {'lrA1p5W0p0', 'reference', 'IIx1p25', 'reference_w27'};            % the gallery, as keys of the outlier_structures stage
g_titles = {'Real low-rank mode', 'Reference', 'I-to-I up', 'Local outlier'};
in = ismember(g_keys, Fs.keys);
assert(any(in) && ~all(in), 'the tiny stage holds some of the gallery''s structures (%s of %s)', strjoin(g_keys(in), ', '), strjoin(Fs.keys(:)', ', '));
assert(isequal(o.gallery_keys, g_keys(in)) && isequal(o.gallery_labels, g_titles(in)) && isequal(o.gallery_missing, g_titles(~in)), ...
    'S7 (B): the gallery''s structures that the stage ran, in the gallery''s order, under its titles (drawn: %s)', strjoin(o.gallery_keys, ', '));
ax = findall(o.figs, 'Type', 'axes');
named = ax(arrayfun(@(a) isequal(reshape(cellstr(a.XTickLabel), 1, []), g_titles(in)), ax));
assert(isscalar(named) && isequal(named.XLim, [0.4, nnz(in) + 0.6]), 'S7 (B): those networks drawn, named under the bottom row');
txt = fileread(fullfile(fig_dir, 'supp7g', 'Fig_Supp7_Grouped_table.md'));
assert(contains(txt, 'NOT IN PANEL B') && contains(txt, strjoin(g_titles(~in), ', ')) && ...
    contains(txt, sprintf('DRAWN HERE: %d of the stage''s %d networks', nnz(in), numel(Fs.keys))), ...
    'S7: the sidecar says which structures B draws and which it cannot');
close(o.figs);
o = fig_supp7_grouped(common{:}, 'save', false, 'gallery', false);
assert(isempty(o.gallery_keys), 'gallery false: the stage''s own list');
close(o.figs);
rmdir(fullfile(tmp, 'concept_examples'), 's');
% The default gallery is made of networks the outlier_structures stage runs by default.
pg = concept_examples_stage_plan(mu7chain_AC_config('fast'));
[~, okeys] = cx_gallery_names(pg.gallery, pg.seed);
po = outlier_structures_stage_plan(mu7chain_AC_config('fast'));
assert(numel(okeys) == 8 && all(ismember(okeys, {po.networks.key})) && numel(unique({po.networks(ismember({po.networks.key}, okeys)).group})) == 3, ...
    'every structure of the default gallery is tested by the outlier_structures stage, across its three groups');

% S8
o = draw(@fig_supp8_grouped, common, fullfile(fig_dir, 'supp8'), 'Fig_Supp8_Grouped', 'AB', ...
    {'Panels A and B (fig_freqresp_single_neuron, neuron 1'});
ax = findall(o.figs, 'Type', 'axes');
assert(numel(ax) == 2 && isscalar(findall(o.figs, 'Tag', 'freqresp_single_gain_1')) && isscalar(findall(o.figs, 'Tag', 'freqresp_single_phase_1')), ...
    'S8 (Tom''s notes of 2026-11-22): one gain panel and one phase panel, the E neuron of median rate');
lg = findall(o.figs, 'Type', 'legend');
assert(isscalar(lg) && all(ismember({'Spike-frequency adaptation and depression', 'Spike-frequency adaptation alone', 'Depression alone'}, lg.String)), ...
    'S8: one key that names the three line styles, spike-frequency adaptation as such');
hA = findall(o.figs, 'Tag', 'panel_letter_A'); hB = findall(o.figs, 'Tag', 'panel_letter_B');
assert(hB.Position(1) > hA.Position(1) + 0.2, 'S8: (B) at the phase panel, right of (A)');
txt = fileread(fullfile(fig_dir, 'supp8', 'Fig_Supp8_Grouped_table.md'));
assert(contains(txt, '| E median |') && contains(txt, '| I median |') && contains(txt, '| E driven |'), ...
    'S8: the neurons not drawn are in the table');
close(o.figs);
% The stand-alone figure keeps its three columns by default.
o = fig_freqresp_single_neuron('run_dir', tmp, 'visible', false, 'save', false);
assert(numel(findall(o.figs, 'Type', 'axes')) == 6, 'fig_freqresp_single_neuron: three neurons by default');
close(o.figs);

%% 5. The source figures' new options
o = fig_freqresp_network('run_dir', tmp, 'visible', false, 'out_dir', fullfile(fig_dir, 'net'), 'networks', {'EEx1p5'}, 'panels', 3);
assert(isscalar(findall(o.figs, 'Type', 'axes')) && strcmp(o.figs.Children.Children.Tag, 'freqresp_network_EEx1p5_c3'));
txt = fileread(fullfile(fig_dir, 'net', 'Fig_Freqresp_Network_table.md'));
assert(contains(txt, '| EEx1p5 | sfa3_stdc2 |') && ~contains(txt, '| reference | sfa3_stdc2 |'), 'the table has the networks drawn');
close(o.figs);
o = fig_freqresp_network('run_dir', tmp, 'visible', false, 'save', false);
assert(numel(findall(o.figs, 'Type', 'axes')) == 6, 'the default is unchanged: every network, three panels');
n_marks = numel(findall(o.figs, 'Tag', 'leftover_mode_mark'));
assert(n_marks > 0, 'the default draws the leftover-mode triangles');
close(o.figs);
o = fig_freqresp_network('run_dir', tmp, 'visible', false, 'out_dir', fullfile(fig_dir, 'net_nomarks'), 'leftover_marks', false);
assert(isempty(findall(o.figs, 'Tag', 'leftover_mode_mark')), 'leftover_marks false: no triangles');
txt = fileread(fullfile(fig_dir, 'net_nomarks', 'Fig_Freqresp_Network_table.md'));
assert(contains(txt, 'No triangles are drawn here') && ~contains(txt, 'Triangles: the frequency'), 'leftover_marks false: the caption says so');
close(o.figs);
assert(throws(@() fig_freqresp_network('run_dir', tmp, 'save', false, 'visible', false, 'networks', {'nope'}), 'fresp_pick_networks:NoSuchNetwork'));
o = fig_freqresp_plane('run_dir', tmp, 'visible', false, 'save', false, 'networks', {'reference'});
ax = findall(o.figs, 'Type', 'axes');
assert(numel(ax) == 3 && any(arrayfun(@(a) strcmp(a.Title.String, 'Single-timescale adaptation'), ax)), 'one row, sentence-case titles');
close(o.figs);
o = fig_eigdens_radial('run_dir', tmp, 'visible', false, 'save', false, 'panels', {'density'});
ax = findall(o.figs, 'Type', 'axes');
assert(isscalar(ax) && strcmp(ax.YScale, 'log'), 'the density panel alone');
close(o.figs);
assert(throws(@() fig_eigdens_radial('run_dir', tmp, 'visible', false, 'save', false, 'panels', {'nope'}), 'fig_eigdens_radial:Panels'));
o = fig_outlier_dose('run_dir', tmp, 'visible', false, 'images', false, 'out_dir', fullfile(fig_dir, 'table_only'));
assert(isequal(o.files, {'Fig_Outlier_Dose_table.md'}) && isempty(dir(fullfile(fig_dir, 'table_only', '*.png'))), ...
    'images false: the sidecar alone');
close(o.figs);
% The summary's detachment panel holds every value, negative ones included.
o = fig_ostruct_summary('run_dir', tmp, 'visible', false, 'save', false);
F = ostruct_figure_data(struct('data_file', '', 'run_dir', tmp, 'conditions', {{}}), 'test');
ax = findall(o.figs, 'Type', 'axes');
top = ax(arrayfun(@(a) contains(strjoin(cellstr(a.YLabel.String), ' '), 'bulk radius'), ax));
lo = min([F.lo.mode_rho(:); -1], [], 'omitnan'); hi = max([F.hi.lam0_re_R(:); F.hi.mode_rho(:); 1], [], 'omitnan');
dm = findall(o.figs, 'Tag', 'linear_network_ratio');
assert(numel(dm) == nnz(F.n_seed > 0) && all(ismember(round([dm.YData], 9), round(F.med.lam0_re_R(:)', 9))), ...
    'the diamonds are the structural eigenvalue over the bulk radius of W, one per network and condition');
assert(isscalar(top) && strcmp(top.YScale, 'linear') && top.YLim(1) < lo && top.YLim(2) > hi, ...
    'every detachment is inside the axis (%.3g to %.3g in [%.3g, %.3g])', lo, hi, top.YLim);
assert(isequal(top.XLim, [0.4, numel(F.keys) + 0.6]), 'the default draws every network of the stage');
close(o.figs);
% Some networks, in the order given, under the labels given.
o = fig_ostruct_summary('run_dir', tmp, 'visible', false, 'save', false, 'networks', F.keys([3 1]), 'labels', {'third', 'first'}, ...
    'fig_size', [6 7], 'compact', true);
ax = findall(o.figs, 'Type', 'axes');
assert(all(arrayfun(@(a) isequal(a.XLim, [0.4 2.6]), ax)) && any(arrayfun(@(a) isequal(cellstr(a.XTickLabel)', {'third', 'first'}), ax)) && ...
    max(abs(o.figs.Position(3:4) - [6 7])) < 0.05, 'networks, labels and fig_size are taken');
close(o.figs);
assert(throws(@() fig_ostruct_summary('run_dir', tmp, 'visible', false, 'save', false, 'networks', {'nope'}), 'fig_ostruct_summary:NoNetwork'));
assert(throws(@() fig_ostruct_summary('run_dir', tmp, 'visible', false, 'save', false, 'networks', F.keys(1), 'labels', {'a', 'b'}), ...
    'fig_ostruct_summary:Labels'));

%% 6. Errors, never a fallback; nothing left open
fns = {@fig_main5_mechanism, @fig_main6_amplification, @fig_supp6_grouped, @fig_supp7_grouped, @fig_supp8_grouped};
for k = 1:numel(fns)
    assert(throws(@() fns{k}('run_dir', empty_run, 'save', false), 'resolve_data_file:NotFound'), 'composite %d on an empty run', k);
    assert(throws(@() fns{k}('save', false), 'resolve_data_file:NoRunDir'), 'composite %d without a run', k);
end
left = setdiff(findall(groot, 'Type', 'figure'), open_before);
assert(isempty(left), '%d figure(s) left open', numel(left));

fprintf('PASS test_composite_spectral_figures (stages %.0f s)\n', t_stage);

%% ------------------------------------------------------------------------
function o = draw(fn, args, out_dir, tag, letters, sections)
% Draw and save one composite; assert its files, its letters and its sidecar's sections.
before = findall(groot, 'Type', 'figure');
o = fn(args{:}, 'out_dir', out_dir);
assert(isscalar(o.figs) && isgraphics(o.figs, 'figure') && strcmp(o.figs.Visible, 'off'), '%s: the figure', tag);
assert(isequal(setdiff(findall(groot, 'Type', 'figure'), before), o.figs), '%s: the source figures are closed', tag);
assert(any(strcmp(o.files, [tag '.png'])) && any(strcmp(o.files, [tag '_table.md'])), '%s: the files', tag);
info = imfinfo(fullfile(out_dir, [tag '.png']));
pos = o.figs.Position;                                   % inches
assert(abs(info.Height / info.Width - pos(4) / pos(3)) < 0.25 * pos(4) / pos(3), '%s: the PNG is about the figure''s shape', tag);
for k = 1:numel(letters)
    h = findall(o.figs, 'Tag', ['panel_letter_' letters(k)]);
    assert(isscalar(h) && strcmp(h.String, letters(k)) && strcmp(h.FontWeight, 'bold'), '%s: letter %s (bold, bare: Neuron style)', tag, letters(k));
end
assert(isempty(findall(o.figs, 'Tag', ['panel_letter_' char(letters(end) + 1)])), '%s: no further letter', tag);
txt = fileread(fullfile(out_dir, [tag '_table.md']));
assert(startsWith(txt, '# ') && contains(txt, 'Data read:') && contains(txt, '|---|'), '%s: the sidecar', tag);
for k = 1:numel(sections)
    assert(contains(txt, ['## ' sections{k}]), '%s: the sidecar''s section "%s"', tag, sections{k});
end
end

function made_up_transient(run_dir, names)
% Files with the fields panels A and B of Figure 6 read, filled with
% made-up numbers: the eig_heatmap stage's abscissas and the transient_gain
% stage's gains. Not a stand-in for those stages' tests.
rs = RandStream('mt19937ar', 'Seed', 3);
n = numel(names);
cond_names = names;
num_abscissa_by_cond = cell(1, n); spec_abscissa_by_cond = cell(1, n);
for i = 1:n
    spec_abscissa_by_cond{i} = -1 + rs.rand(1, 20);
    num_abscissa_by_cond{i} = spec_abscissa_by_cond{i} + 40 + 10 * i + 5 * rs.rand(1, 20);
end
mkdir(fullfile(run_dir, 'eig_heatmap'));
save(fullfile(run_dir, 'eig_heatmap', 'eig_heatmap_data.mat'), 'cond_names', 'num_abscissa_by_cond', 'spec_abscissa_by_cond');
t = linspace(0, 3, 31);
settings = struct('variants', {{'frozen_x', 'frozen_full', 'active'}}, 'horizon_s', 3);
keys = {'G_worst', 'G_noise', 'G_ei_diff', 'G_ei_sum', 'G_lyap'};
results = struct('name', names, 'samples', []);
for i = 1:n
    smp = struct('kind', repmat({'regular'}, 1, 4), 't', t);
    for s = 1:4
        for k = 1:5
            smp(s).(keys{k}) = exp((6 - k) * 0.3 * t / i) .* (1 + 0.1 * rs.rand(3, numel(t)));
        end
    end
    smp(end + 1) = smp(1); smp(end).kind = 'other'; %#ok<AGROW>
    results(i).samples = smp;
end
mkdir(fullfile(run_dir, 'transient_gain'));
save(fullfile(run_dir, 'transient_gain', 'transient_gain_data.mat'), 'results', 'settings');
end

function tf = throws(fn, id)
try
    fn();
    tf = false;
catch err
    tf = strcmp(err.identifier, id);
    if ~tf; fprintf(2, 'expected %s, got %s: %s\n', id, err.identifier, err.message); end
end
end

function rmdir_if(d)
if isfolder(d); rmdir(d, 's'); end
end
