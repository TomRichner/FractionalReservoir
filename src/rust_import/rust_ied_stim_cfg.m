function cfg = rust_ied_stim_cfg(run_dir, fig_root, overrides)
%RUST_IED_STIM_CFG The stimulation bundle's config for drawing an imported Rust run: ied_stim_config with the crate's mode and plans.
%
%   cfg = rust_ied_stim_cfg(run_dir, fig_root)
%   cfg = rust_ied_stim_cfg(run_dir, fig_root, 'clinical_dir', c)
%   results = ied_stim_figures(cfg, {'fig_ied_stim_blocks', 'fig_supp10_grouped'})
%
% A Rust run of the stimulation bundle is its own run folder (fracres
% bundle --stages ied_stim_blocks,burst_mode), imported by import_rust_run
% like any other. Its figures are drawn by the stimulation driver,
% ied_stim_figures, which (1) asserts that summary.mat's opts equal
% cfg.sim and (2) reads Figure 7's model panels from a .fig whose path the
% registry fixes when the config is built. So the config is built here:
%
%   - ied_stim_config(mode, 'run_dir', run_dir, 'fig_root', fig_root, ...)
%     with fig_root passed AS THE OVERRIDE, never set on cfg afterwards:
%     the entries Fig_Stim_Combined and Fig_Main8_Stim take
%     <fig_root>/fig_ied_stim_blocks/fig_ied_stim_blocks.fig at this call.
%   - mode: the run mode the crate stamped its stage file with
%     (fracres_mode). ied_stim_config knows essential, fast and production;
%     the crate's modes between (fastmedium, medium, medium2) run the
%     production sizes of both stages (Settings::for_mode), so they are
%     production here.
%   - the plans: a stage file made on a plan carries it
%     (fracres_plan_json); it is laid over cfg.sim and cfg.burst_mode_stage
%     by the registry's plan_cfg (rust_plan_cfg_ied_stim_blocks,
%     rust_plan_cfg_burst_mode), and the 'sim' argument the two composite
%     entries were given is replaced by the laid one (it only names the
%     run in their notes).
%
% overrides: further name-value overrides of ied_stim_config
% (clinical_dir, clinical_psd_fig, visible_figures). run_dir and fig_root
% are this function's.
%
% THE NETWORK-MODE STAGE is not ported (Tom, 2026-12-17): never pass
% 'fig_ied_network_mode' in ied_stim_figures' names, and pass names always
% (with none, every entry is drawn, that one included).
%
% See also: import_rust_run, ied_stim_config, ied_stim_figures, rust_plan_cfg

arguments
    run_dir (1,:) char
    fig_root (1,:) char
end
arguments (Repeating)
    overrides
end
FILES = {'ied_stim_blocks', 'ied_stim_blocks/ied_stim_blocks.h5'; 'burst_mode', 'burst_mode/burst_mode.h5'};
mode = '';
plans = {};
for k = 1:size(FILES, 1)
    f = fullfile(run_dir, FILES{k, 2});
    if ~isfile(f); continue; end
    A = h5_group_attrs(f, '/');
    if isfield(A, 'fracres_mode') && isempty(mode); mode = A.fracres_mode; end
    if isfield(A, 'fracres_plan_json') && ~isempty(A.fracres_plan_json)
        plan = jsondecode(A.fracres_plan_json);
        if ~strcmp(plan.stage, FILES{k, 1})
            error('rust_ied_stim_cfg:Plan', 'The file of %s carries a plan of the stage %s.', FILES{k, 1}, plan.stage);
        end
        plans{end + 1} = plan; %#ok<AGROW>
    end
end
if isempty(mode)
    error('rust_ied_stim_cfg:NoRun', 'No stage file of the stimulation bundle (%s) in %s.', ...
        strjoin(FILES(:, 2)', ', '), run_dir);
end
if ~ismember(mode, {'essential', 'fast', 'production'}); mode = 'production'; end
cfg = ied_stim_config(mode, overrides{:}, 'run_dir', run_dir, 'fig_root', fig_root);
for k = 1:numel(plans)
    entry = rust_import_stages(plans{k}.stage);
    cfg = entry.plan_cfg(cfg, plans{k}.settings);
end
for k = 1:numel(cfg.figures)
    args = cfg.figures{k}.args;
    at = find(strcmp(args(1:2:end), 'sim'));
    if ~isempty(at); args{2 * at} = cfg.sim; cfg.figures{k}.args = args; end
end
end
