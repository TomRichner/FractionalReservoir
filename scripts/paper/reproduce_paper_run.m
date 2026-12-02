function reproduce_paper_run(run_tag)
% REPRODUCE_PAPER_RUN Rerun the manuscript's two bundles end to end: all compute, then every figure.
%
%   Set a pool allocation, then open this file and press Run:
%
%     setup_paths(); pool_set(12);       % the workstation's whole budget; see below
%     reproduce_paper_run                % RUN_TAG '': the bundles' own directories
%     reproduce_paper_run('final')       % RUN_TAG 'final': tagged directories
%
% RUN_TAG (the one setting; the argument run_tag, default ''). Empty: both
% bundles write to their own default directories, named below. A tag
% (letters and digits) sends both run directories and both figure roots
% to tagged names, so a rerun sits beside runs that are kept and never
% touches them:
%   data/mu7chain_AC_fastmedium_<tag>          figs/mu7chain_AC_fastmedium_<tag>_3cond
%   data/IED_model/ied_stim_production_<tag>   figs/IED_model/ied_stim_production_<tag>
% The tag reaches every derived path through the configs (mu7chain_AC_config's
% run_tag, set before its registry is pointed at the figure root, so the
% grouped entries' source_fig_root follow; ied_stim_config's run_dir and
% fig_root, from which its burst_mode_dir and the Figure 8 model panel
% follow). Plan 4's final run (FD-059) used 'final'.
%
% WHICH RUNS (Plan 4, FD-059, 2026-12-01). The manuscript's figures come from
% two bundles, and this script runs both, each with its own entry function:
%   1. mu7chain_AC_run('fastmedium')  blocks A and C (mu7chain_AC_config):
%      every main figure but the stimulation figure and the supplement
%      S1 to S9, from one run directory, data/mu7chain_AC_fastmedium, drawn
%      into figs/mu7chain_AC_fastmedium_3cond (the three conditions the
%      paper shows; that mode simulates only those).
%   2. ied_stim_run('production')     the stimulation bundle
%      (ied_stim_config): the IED block run, the network_mode and burst_mode
%      stages, the stimulation figure (Fig_Main8_Stim) and S10, from
%      data/IED_model/ied_stim_production into figs/IED_model/ied_stim_production.
% Every setting is in those two config functions (presets, run mode, stage
% list, figure registry and groups: paper_figure_groups). The main figures
% are seven: the roadmap, Figures 2, 4 and 5 (fig_main2/4/5_grouped), the
% merged transients figure, the memory figure (fig_main7_grouped) and
% Fig_Main8_Stim; the supplement has ten. Each bundle writes manifest.md
% and figure_groups.md at its figure root.
%
% Until 2026-12-01 this script ran mu7revisedMedium_config, the bundle of
% Manuscript5 (one network, no chained depression, no block C, no
% stimulation bundle); that bundle is superseded.
%
% COST. About 19 h on 12 pool workers for mu7chain_AC at 'fastmedium'
% (block A about 4 h 15, block C, the spectral stages and the noise-switch
% rollouts the rest; each stage's own table gives its estimate), then the
% stimulation bundle at 'production' (12 networks, 4 + 4 five-minute
% blocks, and its two stages; several hours more). The figures add
% about half an hour. The pool size is the session's allocation (pool_set);
% the budget is shared with every other MATLAB on the machine (pool_status).
%
% WHAT IS NOT REPRODUCED FROM THIS REPOSITORY ALONE. Panels A to C of the
% stimulation figure are patient recordings (iEEG, the IED rate and the
% spectrum of the seizure onset zone). They are computed by the clinical
% pipeline cscs_stim_stability (manuscript_stim/, ms_fig8_patient_panels)
% and read, never written, from the folder ied_stim_config names
% (cfg.clinical_dir); that pipeline and its data must be on this machine
% (they are not on GitHub), and the composed figure must not be committed
% anywhere public. Everything else is simulated here.
%
% WHAT "REPRODUCES" MEANS. Every stage seeds its networks; the joint
% parameter sample is seeded too (cfg.param_space_seed in mu7chain_config).
% A pool worker's arithmetic differs from the client's at round-off, and
% the unadapted network is chaotic, so trajectories agree only to that
% level; summary numbers agree to within their spread over seeds.
%
% IT REFUSES TO START ON A RUN DIRECTORY THAT ALREADY HOLDS A RUN, for both
% bundles, before anything is computed. run_all_paper_analyses refuses a
% non-empty run directory itself, but only when block A starts, and
% ied_stim_run RESUMES a run directory (finished blocks are skipped), which
% would redraw an old stimulation run, not reproduce it, after 19 hours of
% the other bundle. So both are checked here first. Move them aside, or
% give a RUN_TAG, to recompute. To redraw the figures of runs already there, without
% computing:
%
%   setup_paths(); pool_set(0);
%   make_all_paper_figures(mu7chain_AC_config('fastmedium', '3cond'));
%   ied_stim_figures(ied_stim_config('production'));
%
% ERROR ISOLATION. Each stage is wrapped, so one failure is reported and the
% rest continue; the figures count success as files on disk. Read the
% summary lines at the end, and the transcripts (<run_dir>/command_window.log,
% <fig_root>/command_window.log); "it finished" does not mean "everything
% worked".
%
% See also: mu7chain_AC_run, mu7chain_AC_config, ied_stim_run,
%           ied_stim_config, run_all_paper_analyses, make_all_paper_figures,
%           paper_figure_groups, pool_set
arguments
    run_tag char = ''        % RUN_TAG: '' = the bundles' default directories
end
assert(isempty(run_tag) || ~isempty(regexp(run_tag, '^[A-Za-z0-9]+$', 'once')), ...
    'reproduce_paper_run:BadRunTag', 'RUN_TAG must be letters and digits only; got ''%s''.', run_tag);

setup_paths();
project_root = fileparts(which('setup_paths'));
cd(project_root);                                  % the bundles' run_dir and fig_root are relative to it

%% Before anything runs: the pool allocation and two empty run directories
pc = pool_config();
if ~pc.is_set
    error('reproduce_paper_run:NoPoolAllocation', ...
        'No parallel-pool allocation is set for this MATLAB session. Run first, for example:\n  pool_set(12)\n%s', ...
        pc.how_to_set);
end
AC_MODE = 'fastmedium';
STIM_MODE = 'production';
cfg_AC = mu7chain_AC_config(AC_MODE, '3cond', 'run_tag', run_tag);
stim_args = {};
if ~isempty(run_tag)
    stim_name = ['ied_stim_' STIM_MODE '_' run_tag];
    stim_args = {'run_dir', fullfile(project_root, 'data', 'IED_model', stim_name), ...
                 'fig_root', fullfile(project_root, 'figs', 'IED_model', stim_name)};
end
cfg_stim = ied_stim_config(STIM_MODE, stim_args{:});
run_dirs = {fullfile(project_root, cfg_AC.run_dir), cfg_stim.run_dir};
for k = 1:numel(run_dirs)
    d = dir(run_dirs{k});
    if isfolder(run_dirs{k}) && any(~ismember({d.name}, {'.', '..'}))
        error('reproduce_paper_run:TargetNotEmpty', ...
            '%s already holds a run. Move it aside to recompute (see the header for redrawing it instead).', ...
            run_dirs{k});
    end
end

%% 1. Blocks A and C: one run, then its figure set
t0 = tic;
[run_dir_AC, fig_AC] = mu7chain_AC_run(AC_MODE, 'run_tag', run_tag);
hours_AC = toc(t0) / 3600;

%% 2. The stimulation bundle: its runs, its two stages, its figures
t1 = tic;
[run_dir_stim, fig_stim] = ied_stim_run(STIM_MODE, stim_args{:});
hours_stim = toc(t1) / 3600;

%% Summary
fig_AC = [fig_AC{:}];
fprintf('\n========================================================\n');
fprintf('REPRODUCE PAPER RUN COMPLETE\n');
fprintf('  blocks A + C   : %s (%s), %.1f h\n', cfg_AC.preset_name, AC_MODE, hours_AC);
fprintf('    run_dir      : %s\n', run_dir_AC);
fprintf('    figures      : %d of %d succeeded  (%s)\n', sum([fig_AC.ok]), numel(fig_AC), cfg_AC.fig_root);
fprintf('  stimulation    : %s, %.1f h\n', STIM_MODE, hours_stim);
fprintf('    run_dir      : %s\n', run_dir_stim);
fprintf('    figures      : %d of %d succeeded  (%s)\n', sum([fig_stim.ok]), numel(fig_stim), cfg_stim.fig_root);
fprintf('    clinical     : %s (read only)\n', cfg_stim.clinical_dir);
fprintf('========================================================\n');
end
