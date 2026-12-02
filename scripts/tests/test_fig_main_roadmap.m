% TEST_FIG_MAIN_ROADMAP The conceptual Figure 1 (fig_main_roadmap) and its schematic helpers, from a tiny run of the concept_examples stage.
%
% Plan 4, package F1 (FD-059). Asserts and is silent until it throws; ends
% with one PASS line. About 20 s: the stage at 80 neurons for 2 s.
%
%   1. The stage's test-size output (three examples: decay, irregular,
%      runaway) is drawn: the image and the _table.md are written.
%   2. Four panel letters, A to D; the figure is canvas_w wide and no taller
%      than canvas_max_h; every piece of type has its role's size
%      (canvas_audit).
%   3. NO SPECTRUM: no axes or object tagged as eigenvalues or discs, and no
%      axis name 'Re' or 'Im'.
%   4. Panel A's traces are the stage's saved samples, to the bit: nothing
%      is drawn by hand or simulated in the figure function.
%   5. A stage file without one of the regimes is an error, and so is a run
%      directory without the stage.
%   6. draw_adaptation_concepts: the default still draws the four axes with
%      the discs; discs false draws the two response curves only.
%   7. The schematic helpers: schematic_arrow's curve ends where it is told
%      and its heads exist; draw_network_schematic draws n neurons and
%      n x numel(offsets) connections with the widths asked for.

setup_paths();
st = manuscript_style();
tmp = tempname; mkdir(tmp);
cleanup = onCleanup(@() rmdir(tmp, 's'));
closer = onCleanup(@() close(findall(0, 'Type', 'figure', 'Tag', 'test_fig_main_roadmap')));

%% The stage, tiny
cfg = mu7chain_AC_config('essential');
c = struct('preset_name', cfg.preset_name, 'verbose', 'near-none');
if isfield(cfg, 'fs'); c.fs = cfg.fs; end
if isfield(cfg, 'ode_solver'); c.ode_solver = cfg.ode_solver; end
c.concept_examples_n_override = 80;
c.concept_examples_T = 2;
c.concept_examples_lya_from = 1;
c.concept_examples_n_trace = 3;
c.concept_examples_n_image = 20;
c.concept_examples_examples = {'decay', 'reference', 0.15, []; 'irregular', 'reference', 1, []; 'runaway', 'EEx1p5', 1, []};
c.concept_examples_gallery = {};
run_concept_examples_stage(c, tmp, concept_examples_stage_plan(c));
C = cx_load(tmp);

%% 1. Drawn and written
fd = fullfile(tmp, 'figs');
out = fig_main_roadmap('run_dir', tmp, 'out_dir', fd, 'visible', false, 't_window', [0 2], 'n_E', 3, 'n_I', 3);
fig = out.figs;
assert(any(strcmp(out.files, 'Fig_Main_Roadmap.png')) && any(strcmp(out.files, 'Fig_Main_Roadmap_table.md')), 'files written');
tab = fileread(fullfile(fd, 'Fig_Main_Roadmap_table.md'));
for w = {'Panel A', 'Panel B', 'Panel C', 'Panel D', 'concept_examples', 'EEx1p5', 'lambda_1'}
    assert(contains(tab, w{1}), 'the table names %s', w{1});
end

%% 2. Letters, canvas, type
for L = 'ABCD'
    assert(isscalar(findall(fig, 'Type', 'text', 'Tag', ['panel_letter_' L])), 'one letter %s', L);
end
assert(isempty(findall(fig, 'Type', 'text', 'Tag', 'panel_letter_E')), 'four panels, not five');
fig.Units = 'inches';
assert(abs(fig.Position(3) - st.canvas_w) < 1e-6, 'canvas width %.3f in', fig.Position(3));
assert(fig.Position(4) <= st.canvas_max_h, 'canvas height %.2f in', fig.Position(4));
A = canvas_audit(fig);
assert(all(A.ok), '%d piece(s) of type off their role''s size, first: %s', nnz(~A.ok), strjoin(string(A.name(find(~A.ok, 1))), ''));
info = imfinfo(fullfile(fd, 'Fig_Main_Roadmap.png'));
assert(abs(info.Width / info.Height - fig.Position(3) / fig.Position(4)) < 0.01, 'the image is the whole canvas, untrimmed');

%% 3. No spectrum
tags = string(get(findall(fig), 'Tag'));
assert(~any(contains(tags, {'discs', 'spectrum'}) | startsWith(tags, 'eig')), 'nothing tagged as a spectrum');
strs = get(findall(fig, 'Type', 'text'), 'String');
strs = strs(cellfun(@ischar, strs));
assert(~any(startsWith(strs, 'Re') | startsWith(strs, 'Im ') | strcmp(strs, 'Im')), 'no Re or Im axis');
assert(numel(out.axes.concepts) == 2 && isequal(get(out.axes.concepts, 'Tag'), {'sfa_sigmoid'; 'std_sigmoid'}), 'two response curves');

%% 4. The traces are the stage's
keys = {'decay', 'irregular', 'runaway'};
for k = 1:3
    x = C.examples(strcmp({C.examples.key}, keys{k}));
    ax = out.axes.traces(k);
    assert(strcmp(ax.Tag, ['A_trace_' keys{k}]), 'row %d is %s', k, keys{k});
    hE = findobj(ax, 'Tag', 'trace_E'); hI = findobj(ax, 'Tag', 'trace_I');
    assert(numel(hE) == 3 && numel(hI) == 3, 'three E and three I traces');
    in_w = x.t >= 0 & x.t <= 2;
    drawn = sortrows(cell2mat(get([hE; hI], 'YData')));
    assert(isequal(drawn, sortrows(x.x_trace(:, in_w))), 'row %d: the saved samples, to the bit', k);
    assert(isequal(hE(1).XData, x.t(in_w)), 'row %d: the saved times', k);
end
assert(isequal(out.y_lim(1, :), out.y_lim(2, :)), 'the weak and the strong row share a y range');
assert(numel(findall(fig, 'Tag', 'A_x_bar')) == 3 && isscalar(findall(fig, 'Tag', 'A_time_bar')), 'a bar per row, one time bar');
close(fig);

%% 5. Missing data is an error
assert(throws(@() fig_main_roadmap('run_dir', tmp, 'save', false, 'visible', false, ...
    'regimes', {'decay', 'irregular', 'oscillation'}), 'fig_main_roadmap:NoRegime'), 'a regime the stage did not run');
empty_run = fullfile(tmp, 'empty'); mkdir(empty_run);
assert(throws(@() fig_main_roadmap('run_dir', empty_run, 'save', false, 'visible', false), 'resolve_data_file:NotFound'), ...
    'a run without the stage');

%% 6. draw_adaptation_concepts: the default is what it was
f = figure('Visible', 'off', 'Tag', 'test_fig_main_roadmap');
D4 = draw_adaptation_concepts(f, c.preset_name);
assert(numel(D4.axes) == 4 && isequal(get(D4.axes, 'Tag'), {'sfa_sigmoid'; 'sfa_discs'; 'std_sigmoid'; 'std_discs'}), 'default: four axes');
assert(numel(findobj(D4.axes(2), '-regexp', 'Tag', '^level_')) == 5 && numel(findobj(D4.axes(4), '-regexp', 'Tag', '^level_')) == 5, 'default: the discs');
clf(f);
D4a = draw_adaptation_concepts(f, c.preset_name, [.065 .10 .18 .235; .295 .10 .19 .235; .555 .10 .18 .235; .77 .10 .18 .235], 'arrows', true);
assert(numel(D4a.arrows) == 8, 'default with arrows: eight');
clf(f);
D2 = draw_adaptation_concepts(f, c.preset_name, [.1 .2 .3 .5; 0 0 0 0; .6 .2 .3 .5; 0 0 0 0], 'arrows', true, 'discs', false);
assert(numel(D2.axes) == 2 && numel(findall(f, 'Type', 'axes')) == 2 && numel(D2.arrows) == 4, 'discs false: two axes, four arrows');
assert(isequal(D2.b_levels, D4.b_levels) && isequal(D2.std_colors, D4.std_colors), 'the same levels');

%% 7. The schematic helpers
clf(f);
ax = axes(f, 'XLim', [0 4], 'YLim', [0 4], 'DataAspectRatio', [1 1 1]); hold(ax, 'on');
P = [0.5 0.5; 2 3; 3.5 0.5];
for head = {'arrow', 'bar', 'dot', 'none'}
    H = schematic_arrow(ax, P, 'head', head{1}, 'head_size', 0.2, 'tag', 't');
    assert(norm(H.xy(1, :) - P(1, :)) < 1e-12, '%s: starts at the first point', head{1});
    assert(strcmp(head{1}, 'none') == isempty(H.head), '%s: head', head{1});
    if strcmp(head{1}, 'arrow')
        assert(abs(norm(H.xy(end, :) - P(end, :)) - 0.2) < 1e-9, 'arrow: the line stops at the triangle''s base');
        assert(min(vecnorm([H.head.XData, H.head.YData] - P(end, :), 2, 2)) < 1e-12, 'arrow: the tip is the end');
    else
        assert(norm(H.xy(end, :) - P(end, :)) < 1e-12, '%s: ends at the last point', head{1});
    end
end
N = draw_network_schematic(ax, [2 2], 1, 'n_E', 5, 'n_I', 2, 'e_width', 3, 'i_width', 0.5, 'offsets', [1 3]);
assert(numel(N.nodes) == 7 && nnz(N.type == 2) == 2 && size(N.pairs, 1) == 14 && numel(N.edges) == 14, 'seven neurons, fourteen connections');
assert(all(abs(vecnorm(N.xy - [2 2], 2, 2) - 1) < 1e-12), 'on the ring');
wE = get(findobj(ax, 'Tag', 'net_edge_E'), 'LineWidth'); wI = get(findobj(ax, 'Tag', 'net_edge_I'), 'LineWidth');
assert(numel(wE) == 10 && all([wE{:}] == 3) && numel(wI) == 4 && all([wI{:}] == 0.5), 'widths by presynaptic type');
S = draw_neuron_adaptation_schematic(ax, [0 0], 1, 'effective', 0.25, 'band_width', 12);
assert(numel(S.bands) == 3 && numel(S.cores) == 3 && all([S.bands.LineWidth] == 12) && all([S.cores.LineWidth] == 3), ...
    'three connections: the band, and the core at the effective fraction');
assert(isequal(S.bands(1).XData, S.cores(1).XData), 'the core runs inside its band');
close(f);

fprintf('test_fig_main_roadmap: PASS\n');

%% ------------------------------------------------------------------------
function tf = throws(fn, id)
tf = false;
try
    fn();
catch err
    tf = strcmp(err.identifier, id);
    if ~tf; fprintf(2, 'expected %s, got %s: %s\n', id, err.identifier, err.message); end
end
end
