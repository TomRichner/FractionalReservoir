function cfg = rust_plan_cfg_ied_stim_blocks(cfg, settings)
%RUST_PLAN_CFG_IED_STIM_BLOCKS A plan's settings as the arguments of ied_stim_blocks (cfg.sim of the stimulation bundle).
%
%   cfg = rust_plan_cfg_ied_stim_blocks(cfg, settings)
%
% The stage is the simulation step of the stimulation bundle
% (ied_stim_config, ied_stim_run), which passes every field of cfg.sim to
% ied_stim_blocks as a name-value argument. Every setting of the plan is
% the field of cfg.sim of the same name: seeds (a row), amplitude, n_no,
% n_stim, block_len, settle, fs. Any other name is an error, as it would
% be in ied_stim_blocks' arguments block.
%
% cfg is ied_stim_config(mode, ...). A config without the field sim (the
% main bundle's, which make_rust_import_reference and rust_plan_cfg start
% from) is given the stimulation bundle's sim of the same run mode first.
%
% See also: rust_plan_cfg, ied_stim_config, ied_stim_blocks, rust_ied_stim_cfg
arguments
    cfg (1,1) struct
    settings (1,1) struct
end
KNOBS = {'seeds', 'amplitude', 'n_no', 'n_stim', 'block_len', 'settle', 'fs'};
if ~isfield(cfg, 'sim')
    stim = ied_stim_config(cfg.run_mode);
    cfg.sim = stim.sim;
end
names = fieldnames(settings);
unknown = setdiff(names, KNOBS);
if ~isempty(unknown)
    error('rust_plan_cfg_ied_stim_blocks:Unknown', 'Unknown setting(s) %s; ied_stim_blocks takes %s.', ...
        strjoin(unknown', ', '), strjoin(KNOBS, ', '));
end
for k = 1:numel(names)
    v = double(settings.(names{k}));
    if strcmp(names{k}, 'seeds'); v = reshape(v, 1, []); end
    cfg.sim.(names{k}) = v;
end
end
