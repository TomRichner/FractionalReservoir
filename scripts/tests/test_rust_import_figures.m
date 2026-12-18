%% test_rust_import_figures.m
% T5 of the Rust crate's docs/Rust_Analyses_Plan.md, as far as the
% importer reaches: the paper's figures drawn from an IMPORTED tiny Rust
% run, through make_all_paper_figures, each on the common canvas.
%
% THE CHAIN, as a full run goes through it:
%   1. a tiny Rust run folder. Where the fracres binary is found
%      (rust_repo_dir): fracres bundle --plan <the fixtures' plan files>,
%      so the folder has the crate's bundle.json. Elsewhere: the stored
%      copies of the crate's files (fixtures/rust_import/<stage>/tiny/rust)
%      put into one folder. The test says which.
%   2. import_rust_run on it.
%   3. make_all_paper_figures on the paper's config with run_dir and
%      fig_root set and cfg.figures FILTERED to the entries below (a
%      filtered registry is a full pass of a smaller set; cfg.only would
%      need the manifest of an earlier full pass). Every entry must end ok
%      with its files on disk.
%   4. each figure against the canvas standard of test_canvas_standard,
%      from what the pass saved: the PNG canvas_w wide (within canvas_tol)
%      and at most canvas_max_h tall; every piece of type at its role's
%      size and the panel letters bare capitals (canvas_audit on the saved
%      .fig, reopened invisibly); the axis lines axis_lw.
%      (test_canvas_standard itself reads data/mu7chain_AC_fast and takes
%      no run folder; its two checks on the live figure, the width as
%      drawn and nothing past the canvas, are local to it and are not
%      repeated here. When it takes a run_dir this step becomes a call.)
%
% THE FIGURES (FIGURES below): a row per registry entry with the stages it
% reads. A figure is ADDED by adding its row once every stage it reads has
% an importer and a tiny fixture; rows whose stages are not all in the
% registry yet are listed as waiting, not failed.
%
% Asserts; prints a line per figure and one PASS line. Drawing only, no
% simulation, no pool (pool_set(0) is the allocation the driver asks for);
% about 30 s for the two figures of concept_examples and 35 s for the four
% of the sweeps (Figure 3 and S5 rebuild every network of the joint sample
% for its weight balance). Assumes setup_paths has run.
%
% See also: import_rust_run, make_all_paper_figures, test_canvas_standard,
%           canvas_audit, test_rust_import_concept_examples

FIGURES = { ...
    'fig_main_roadmap_grouped', {'concept_examples'}; ...      % Figure 1
    'fig_supp3_grouped',        {'concept_examples'}; ...      % S1
    'fig_main4_grouped',        {'sweeps'}; ...                % Figure 3
    'fig_supp4_grouped',        {'sweeps'}; ...                % S4
    'fig_supp5_grouped',        {'sweeps'}; ...                % S5
    'fig_supp_leading_grouped', {'sweeps', 'uncoupled_reference'}; ...     % S6
    ... % The outlier group. S8 reads two stages that read outlier_spectra's file, so the run needs that stage too.
    'fig_main5_grouped',        {'outlier_spectra'}; ...                                               % Figure 4
    'fig_supp7_grouped',        {'outlier_spectra', 'outlier_structures', 'concept_examples'}; ...     % S7
    'fig_supp6_grouped',        {'outlier_spectra', 'eigenvalue_density', 'frequency_response'}; ...   % S8
    ... % The memory figures; registered by mu7chain_AC_config at fastmedium whatever the run holds (the tau
    ... % sweep is a condition of the registration, not a file either figure reads).
    'fig_main7_grouped',        {'memory_capacity', 'mc_example', 'mc_gain_sweep'}; ...   % Figure 6
    'fig_supp9_grouped',        {'mc_example', 'mc_gain_sweep'}; ...                         % S9
    ... % The transient group. Figure 5 draws its labeled layout only when local_lyapunov has input directions: checked below.
    'fig_main_transients_grouped', {'eig_heatmap', 'transient_gain', 'local_lyapunov', 'switch_boundary'}; ...   % Figure 5
    ... % The illustrations and numerics. S2's panel B reads no file (the preset's route models).
    'fig_main2_grouped',        {'paper_illustrations'}; ...   % Figure 2
    'fig_supp1_grouped',        {'paper_illustrations'}; ...   % S2
    'fig_supp2_grouped',        {'numerics'}};                 % S3
PLAN = 'tiny';
MODE = 'fastmedium';
t_start = tic;
root = fileparts(which('setup_paths'));
fixtures = fullfile(root, 'scripts', 'tests', 'fixtures', 'rust_import');
registry = rust_import_stages();
have = {registry.name};
have = have(cellfun(@(s) isfolder(fullfile(fixtures, s, PLAN, 'rust')), have));
ready = cellfun(@(need) all(ismember(need, have)), FIGURES(:, 2));
names = FIGURES(ready, 1)';
assert(~isempty(names), 'No figure has all its stages among the fixtures of %s.', fixtures);
stages = unique([FIGURES{ready, 2}], 'stable');

work = tempname; mkdir(work);
cleanup = onCleanup(@() rmdir(work, 's'));
run_dir = fullfile(work, 'run');
fig_root = fullfile(work, 'figs');
figs_before = findall(groot, 'Type', 'figure');

%% 1. The tiny Rust run
[~, bin] = rust_repo_dir();
source = 'the stored copies of the crate''s files';
if ~isempty(bin)
    plans = fullfile(work, 'plans'); mkdir(plans);
    for k = 1:numel(stages)
        copyfile(fullfile(fixtures, stages{k}, PLAN, 'plan.json'), fullfile(plans, [stages{k} '.json']));
    end
    cmd = sprintf('"%s" bundle --plan "%s" --mode %s --stages %s --out "%s"', bin, plans, MODE, strjoin(stages, ','), run_dir);
    [status, text] = system(cmd);
    if status ~= 0 && contains(text, '--plan') && contains(text, 'unexpected argument')
        fprintf('  note: %s does not know --plan (built before the option): the stored copies are used\n', bin);
    else
        assert(status == 0, 'fracres failed (%d):\n  %s\n%s', status, cmd, text);
        source = ['fracres bundle run now (' bin ')'];
    end
end
if ~isfolder(run_dir)
    mkdir(run_dir);
    for k = 1:numel(stages)
        copyfile(fullfile(fixtures, stages{k}, PLAN, 'rust'), run_dir);
    end
end

%% 2. The import
report = import_rust_run(run_dir, 'verbose', 'near-none');
assert(all(ismember(stages, report.stages.name)), 'every stage of the figures is imported');

%% 3. The figure pass, on the registry filtered to these figures
cfg = mu7chain_AC_config(MODE, '3cond');
cfg.run_dir = run_dir;
cfg.fig_root = fig_root;
cfg.verbose = 'near-none';
reg = cellfun(@(e) e.name, cfg.figures, 'UniformOutput', false);
assert(all(ismember(names, reg)), 'the figures are entries of the bundle''s registry');
cfg.figures = cfg.figures(ismember(reg, names));
% Figure 2 falls back to an archived raster under source_fig_root when the
% run has no representative_dynamics_data.mat (fig_main2_dynamics): pointed
% at a folder that does not exist, a missing import fails it instead.
for k = 1:numel(cfg.figures)
    args = cfg.figures{k}.args;
    at = find(strcmp(args(1:2:end), 'source_fig_root'));
    args(2 * at) = {fullfile(work, 'no_source_figures')};
    cfg.figures{k}.args = args;
end
results = make_all_paper_figures(cfg);
assert(numel(results) == numel(names) && all([results.ok]), 'test_rust_import_figures:NotDrawn', ...
    'Not drawn from the imported run: %s', strjoin({results(~[results.ok]).name}, ', '));

%% 4. The canvas standard, from what the pass saved
st = manuscript_style();
for k = 1:numel(names)
    out_dir = fullfile(fig_root, names{k});
    png = dir(fullfile(out_dir, '*.png'));
    png = png(~contains({png.name}, '_panel'));
    figf = dir(fullfile(out_dir, '*.fig'));
    assert(isscalar(png) && isscalar(figf), '%s: one PNG and one .fig expected in %s', names{k}, out_dir);
    fig = openfig(fullfile(figf.folder, figf.name), 'invisible');
    info = imfinfo(fullfile(png.folder, png.name));
    px = getpixelposition(fig);
    dpi = min(600, floor(4000 * get(groot, 'ScreenPixelsPerInch') / max(px(3:4))));   % save_some_figs_to_folder_2's rule
    if isfield(info, 'XResolution') && ~isempty(info.XResolution) && info.XResolution >= 10
        dpi = info.XResolution;
        if strcmpi(info.ResolutionUnit, 'meter'); dpi = dpi * 0.0254; end
    end
    w = info.Width / dpi; h = info.Height / dpi;
    assert(w >= st.canvas_w - st.canvas_tol - 0.01 && w <= st.canvas_w + 0.01, '%s: the PNG is %.2f in wide (canvas_w %g)', ...
        names{k}, w, st.canvas_w);
    assert(h <= st.canvas_max_h + 0.01, '%s: the PNG is %.2f in tall (canvas_max_h %g)', names{k}, h, st.canvas_max_h);
    A = canvas_audit(fig);
    bad = A(~A.ok, :);
    if ~isempty(bad)
        error('test_rust_import_figures:Type', '%s: %d piece(s) of type off their role''s size, the first: %s "%s" %g pt (%s %g)', ...
            names{k}, height(bad), first(bad.kind), first(bad.name), first(bad.size), first(bad.role), first(bad.want));
    end
    letters = regexprep(A.name(strcmp(A.role, 'letter')), ' \| .*$', '');
    assert(all(~cellfun(@isempty, regexp(letters, '^[A-Z]+$', 'once'))), '%s: panel letters not bare capitals', names{k});
    ax = findall(fig, '-isa', 'matlab.graphics.axis.Axes', 'Visible', 'on');
    ax = ax(~strcmp(get(ax, {'Tag'}), 'print_whole_check'));
    lw = arrayfun(@(a) a.LineWidth, ax);
    assert(all(abs(lw - st.axis_lw) < 1e-9), '%s: axis lines of %s pt (axis_lw %g)', names{k}, num2str(unique(lw(:))'), st.axis_lw);
    if strcmp(names{k}, 'fig_main_transients_grouped')
        % Without settings.input_directions the figure silently draws the unlabeled layout.
        assert(~isempty(findall(fig, 'Tag', 'switch_label')), '%s: the labeled layout (P, S, W) was not drawn', names{k});
    end
    fprintf('  %-26s PNG %5.2f x %5.2f in, %d pieces of type at their role''s size\n', names{k}, w, h, height(A));
    close(fig);
end
close(setdiff(findall(groot, 'Type', 'figure'), figs_before));

%% 5. The stimulation bundle: its own tiny run folder, drawn by its own driver
% MATLAB's ied_stim bundle is a second run folder (the crate: fracres bundle --stages ied_stim_blocks,burst_mode),
% drawn by ied_stim_figures on the config rust_ied_stim_cfg builds (the crate's mode and plans laid over
% ied_stim_config, fig_root passed as its override, so that Figure 7 would read the .fig drawn here). Figure 7
% (Fig_Main8_Stim) is composed from that .fig and the clinical panels of another machine, which this one has
% not: it must fail on their absence and on nothing else. S10 is held to the canvas standard; fig_ied_stim_blocks
% (Figure 7's model panels) and fig_burst_mode (its bursting panels, on their own) are appendix entries and are
% only required to draw. fig_ied_network_mode (the stage network_mode, not ported) is never named.
STIM = {'fig_ied_stim_blocks', 'Fig_Main8_Stim', 'fig_supp10_grouped', 'fig_burst_mode'};
stim_stages = {'ied_stim_blocks', 'burst_mode'};
if all(cellfun(@(s) isfolder(fullfile(fixtures, s, PLAN, 'rust')), stim_stages))
    stim_dir = fullfile(work, 'stim_run');
    if ~isempty(bin)
        plans = fullfile(work, 'stim_plans'); mkdir(plans);
        for k = 1:numel(stim_stages)
            copyfile(fullfile(fixtures, stim_stages{k}, PLAN, 'plan.json'), fullfile(plans, [stim_stages{k} '.json']));
        end
        stim_plan = rust_plan_read(fullfile(plans, 'ied_stim_blocks.json'));
        cmd = sprintf('"%s" bundle --plan "%s" --mode %s --stages %s --out "%s"', bin, plans, stim_plan.mode, ...
            strjoin(stim_stages, ','), stim_dir);
        [status, text] = system(cmd);
        assert(status == 0, 'fracres failed (%d):\n  %s\n%s', status, cmd, text);
    else
        mkdir(stim_dir);
        for k = 1:numel(stim_stages)
            copyfile(fullfile(fixtures, stim_stages{k}, PLAN, 'rust'), stim_dir);
        end
    end
    import_rust_run(stim_dir, 'verbose', 'near-none');
    stim_cfg = rust_ied_stim_cfg(stim_dir, fullfile(work, 'stim_figs'));
    res = ied_stim_figures(stim_cfg, STIM);
    for k = 1:numel(res)
        if strcmp(res(k).name, 'Fig_Main8_Stim')
            assert(~res(k).ok && contains(res(k).message, 'No clinical panels folder'), ['Fig_Main8_Stim: expected to ' ...
                'fail on the clinical panels this machine has not, and it %s'], ternary(res(k).ok, 'was drawn', ...
                ['failed with: ' res(k).message]));
            continue
        end
        assert(res(k).ok, 'test_rust_import_figures:NotDrawn', '%s not drawn from the imported stimulation run: %s', ...
            res(k).name, res(k).message);
    end
    assert(isfile(fullfile(stim_cfg.fig_root, 'fig_ied_stim_blocks', 'fig_ied_stim_blocks.fig')), ...
        'the .fig Figure 7 reads is where its entry looks for it');
    png = dir(fullfile(stim_cfg.fig_root, 'fig_supp10_grouped', '*.png'));
    info = imfinfo(fullfile(png(1).folder, png(1).name));
    dpi = info.XResolution;
    if strcmpi(info.ResolutionUnit, 'meter'); dpi = dpi * 0.0254; end
    assert(abs(info.Width / dpi - st.canvas_w) <= st.canvas_tol + 0.01 && info.Height / dpi <= st.canvas_max_h + 0.01, ...
        'fig_supp10_grouped: the PNG is %.2f x %.2f in', info.Width / dpi, info.Height / dpi);
    fprintf('  stimulation bundle: %s drawn; Fig_Main8_Stim needs the clinical panels (not on this machine)\n', ...
        strjoin(setdiff(STIM, {'Fig_Main8_Stim'}, 'stable'), ', '));
    names = [names, setdiff(STIM, {'Fig_Main8_Stim'}, 'stable')];
    close(setdiff(findall(groot, 'Type', 'figure'), figs_before));
end

waiting = FIGURES(~ready, 1)';
if ~isempty(waiting)
    fprintf('  waiting for an importer or a tiny fixture: %s\n', strjoin(waiting, ', '));
end
fprintf('PASS test_rust_import_figures: %d figure(s) (%s) drawn from an imported Rust run, %s (%.0f s)\n', numel(names), ...
    strjoin(names, ', '), source, toc(t_start));

function v = first(c)
% The first element of a table column, whatever it holds.
if iscell(c); v = c{1}; else; v = c(1); end
if isstring(v); v = char(v); end
end

function v = ternary(c, a, b)
if c; v = a; else; v = b; end
end
