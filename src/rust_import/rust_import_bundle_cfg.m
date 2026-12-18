function cfg = rust_import_bundle_cfg(R, stage)
%RUST_IMPORT_BUNDLE_CFG The bundle's config a stage of the Rust crate ran on: the run mode's, with the stage's plan laid over it.
%
%   cfg = rust_import_bundle_cfg(R, stage)
%
%   R       the root of the stage's file (h5_tree_read): run_mode,
%           preset_name and, for a run on a plan, fracres_plan_json
%   stage   the stage's name (its entry of rust_import_stages gives the
%           function that lays a plan's settings over a config)
%   cfg     mu7chain_AC_config(run_mode) with the plan's settings laid over
%           it, verbose 'near-none'
%
% For the importers that set up MATLAB's own objects for a stage (the
% sweeps: rust_sweeps_setup), which need the config MATLAB's stage would
% have run on. The crate implements one bundle, mu7chain: a file of another
% preset is an error.
%
% See also: rust_plan_cfg, rust_sweeps_setup, rust_import_sweeps

arguments
    R (1,1) struct
    stage (1,:) char
end
for f = {'run_mode', 'preset_name'}
    if ~isfield(R, f{1})
        error('rust_import_bundle_cfg:Missing', ['The crate''s file of %s lacks the root attribute %s: it was ' ...
            'written by a crate older than this importer.'], stage, f{1});
    end
end
cfg = mu7chain_AC_config(R.run_mode);
if ~strcmp(cfg.preset_name, R.preset_name)
    error('rust_import_bundle_cfg:Preset', 'The crate''s file is of the preset %s; the bundle here is %s.', ...
        R.preset_name, cfg.preset_name);
end
cfg.verbose = 'near-none';
if isfield(R, 'fracres_plan_json') && ~isempty(R.fracres_plan_json)
    plan = jsondecode(R.fracres_plan_json);
    if ~strcmp(plan.stage, stage)
        error('rust_import_bundle_cfg:Plan', 'The file of %s carries a plan of the stage %s.', stage, plan.stage);
    end
    entry = rust_import_stages(stage);
    cfg = entry.plan_cfg(cfg, plan.settings);
end
end
