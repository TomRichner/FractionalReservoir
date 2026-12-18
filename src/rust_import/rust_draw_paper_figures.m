function results = rust_draw_paper_figures(run_dir, fig_root, opts)
%RUST_DRAW_PAPER_FIGURES The paper's figures from an imported Rust run folder: one call per run folder.
%
%   pool_set(0);                                   % the figure pass asks for an allocation
%   results = rust_draw_paper_figures(run_dir, fig_root)
%   results = rust_draw_paper_figures(run_dir, fig_root, 'import', true)
%   results = rust_draw_paper_figures(run_dir, fig_root, 'clinical_dir', d)
%
% run_dir is a Rust run folder that import_rust_run has imported (its
% rust_import.json; 'import', true runs import_rust_run first, which skips
% the stages whose HDF5 file is unchanged). fig_root is where the figures
% go, one folder per registry entry as make_all_paper_figures writes them;
% both are always named, never the configuration's defaults (data/,
% figs/). A folder that is not an imported Rust run is refused.
%
% WHICH FIGURES: the rows of rust_paper_figures (the 17 of the paper) of
% the folder's bundle. A crate run folder is of one bundle (fracres bundle
% --plan leaves out the plans of another mode): the main bundle
% (mu7chain_AC_config at the run's mode, drawn by make_all_paper_figures
% with cfg.figures filtered to these entries) or the stimulation bundle
% (rust_ied_stim_cfg, drawn by ied_stim_figures with names). A figure
% whose stages are not all in the folder is not drawn and says which it
% lacks; one that needs what no run holds (Figure 7's clinical panels) is
% not drawn and says what, and the entries it is composed from are drawn
% in its place (fig_ied_stim_blocks, its model panels, and fig_burst_mode,
% its bursting panels). Given 'clinical_dir' with a panels/ folder, Figure
% 7 is drawn.
%
% Figure 2 falls back to an archived raster (source_fig_root) when the run
% has no representative_dynamics_data.mat; that argument is pointed at a
% folder that does not exist, so that a missing import fails the figure
% instead of drawing the archive.
%
% results: one row per figure and per entry drawn with one: label ('' for
% an entry drawn with a figure), name, bundle, drawn (logical), message
% (why not, or the error), out_dir, png (the full-figure PNG, '' if none).
% A line per row is printed. An entry that was tried and failed is
% drawn = false with its error; nothing is thrown for it.
%
% See also: rust_paper_figures, import_rust_run, make_all_paper_figures,
%           ied_stim_figures, rust_ied_stim_cfg, test_rust_import_figures

arguments
    run_dir (1,:) char {mustBeNonempty}
    fig_root (1,:) char {mustBeNonempty}
    opts.import (1,1) logical = false
    opts.clinical_dir (1,:) char = ''
    opts.verbose (1,:) char = 'near-none'
end
run_dir = char(java.io.File(run_dir).getAbsolutePath());
if opts.import
    import_rust_run(run_dir, 'verbose', opts.verbose);
end
record_file = fullfile(run_dir, 'rust_import.json');
if ~isfile(record_file)
    error('rust_draw_paper_figures:NotImported', ['%s is not an imported Rust run folder (no rust_import.json): ' ...
        'run import_rust_run on it, or pass ''import'', true.'], run_dir);
end
rec = jsondecode(fileread(record_file));
if ~isfield(rec, 'format') || ~strcmp(rec.format, 'fractional_reservoir/rust_import/v1')
    error('rust_draw_paper_figures:NotImported', '%s: rust_import.json is not the import record this function reads.', ...
        record_file);
end
stages = rec.stages;
if isstruct(stages); stages = num2cell(stages); end
have = cellfun(@(s) s.name, stages, 'UniformOutput', false);
have = have(cellfun(@(s) ismember(s.status, {'imported', 'unchanged'}), stages));

F = rust_paper_figures();
stim_stages = unique([F(strcmp({F.bundle}, 'stim')).stages]);
main_stages = unique([F(strcmp({F.bundle}, 'main')).stages]);
is_stim = any(ismember(have, stim_stages));
if is_stim && any(ismember(have, main_stages))
    error('rust_draw_paper_figures:MixedRun', ['%s holds stages of both bundles (%s): a run folder is of one ' ...
        '(fracres bundle --plan <folder> --mode production for the stimulation run).'], run_dir, strjoin(have, ', '));
end
bundle = 'main';
if is_stim; bundle = 'stim'; end
F = F(strcmp({F.bundle}, bundle));

% What is drawn: the figures whose stages are all here, and the entries drawn with them.
rows = struct('label', {}, 'name', {}, 'bundle', {}, 'drawn', {}, 'message', {}, 'out_dir', {}, 'png', {});
draw = {};
for k = 1:numel(F)
    missing = setdiff(F(k).stages, have, 'stable');
    msg = '';
    if ~isempty(missing)
        msg = sprintf('not drawn: it reads %s, which this run folder does not hold', strjoin(missing, ', '));
    elseif ~isempty(F(k).outside) && ~clinical_here(opts.clinical_dir)
        msg = sprintf('not drawn: it needs %s; this machine has not (give ''clinical_dir''). Drawn instead: %s', ...
            F(k).outside, strjoin(F(k).with, ', '));
    end
    if isempty(missing)
        draw = [draw, setdiff(F(k).with, draw, 'stable')]; %#ok<AGROW>
    end
    if isempty(msg); draw{end + 1} = F(k).name; end %#ok<AGROW>
    rows(end + 1) = struct('label', F(k).label, 'name', F(k).name, 'bundle', bundle, 'drawn', false, ...
        'message', msg, 'out_dir', fullfile(fig_root, F(k).name), 'png', ''); %#ok<AGROW>
end
with = setdiff(draw, {F.name}, 'stable');
for k = 1:numel(with)
    rows(end + 1) = struct('label', '', 'name', with{k}, 'bundle', bundle, 'drawn', false, 'message', '', ...
        'out_dir', fullfile(fig_root, with{k}), 'png', ''); %#ok<AGROW>
end

% Draw.
if ~isempty(draw)
    if ~isfolder(fig_root); mkdir(fig_root); end
    if strcmp(bundle, 'main')
        cfg = mu7chain_AC_config(rec.crate.mode, '3cond');
        cfg.run_dir = run_dir;
        cfg.fig_root = fig_root;
        cfg.verbose = opts.verbose;
        reg = cellfun(@(e) e.name, cfg.figures, 'UniformOutput', false);
        unknown = setdiff(draw, reg);
        assert(isempty(unknown), 'rust_draw_paper_figures:Registry', 'Not entries of the %s registry: %s', ...
            rec.crate.mode, strjoin(unknown, ', '));
        cfg.figures = cfg.figures(ismember(reg, draw));
        for k = 1:numel(cfg.figures)
            args = cfg.figures{k}.args;
            at = find(strcmp(args(1:2:end), 'source_fig_root'));
            args(2 * at) = {fullfile(fig_root, 'no_source_figures')};
            cfg.figures{k}.args = args;
        end
        res = make_all_paper_figures(cfg);
        got = arrayfun(@(r) {r.name, r.ok, result_message(r)}, res, 'UniformOutput', false);
    else
        overrides = {};
        if ~isempty(opts.clinical_dir); overrides = {'clinical_dir', opts.clinical_dir}; end
        cfg = rust_ied_stim_cfg(run_dir, fig_root, overrides{:});
        res = ied_stim_figures(cfg, draw);
        got = arrayfun(@(r) {r.name, r.ok, r.message}, res, 'UniformOutput', false);
    end
    for k = 1:numel(got)
        at = find(strcmp({rows.name}, got{k}{1}), 1);
        rows(at).drawn = logical(got{k}{2});
        if ~rows(at).drawn
            rows(at).message = ['failed: ' got{k}{3}];
        end
        png = dir(fullfile(rows(at).out_dir, '*.png'));
        png = png(~contains({png.name}, '_panel'));
        if isscalar(png); rows(at).png = fullfile(png.folder, png.name); end
    end
end

for k = 1:numel(rows)
    label = rows(k).label;
    if isempty(label); label = '(with)'; end
    if rows(k).drawn
        fprintf('  %-9s %-28s drawn  %s\n', label, rows(k).name, rows(k).png);
    else
        fprintf('  %-9s %-28s %s\n', label, rows(k).name, rows(k).message);
    end
end
results = rows;
end

function tf = clinical_here(d)
tf = ~isempty(d) && isfolder(fullfile(d, 'panels'));
end

function m = result_message(r)
m = '';
for f = {'message', 'error', 'err'}
    if isfield(r, f{1}) && ~isempty(r.(f{1}))
        m = r.(f{1});
        if isa(m, 'MException'); m = m.message; end
        return
    end
end
end
