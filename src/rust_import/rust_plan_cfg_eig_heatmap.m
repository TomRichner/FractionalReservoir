function cfg = rust_plan_cfg_eig_heatmap(cfg, settings)
%RUST_PLAN_CFG_EIG_HEATMAP A plan's settings as the knobs of run_eig_heatmap.
%
%   cfg = rust_plan_cfg_eig_heatmap(cfg, settings)
%
% Every setting is the field cfg.eig_heatmap_<name> of the same name: the
% size arguments of run_eig_heatmap (n_override, n_samples,
% n_samples_examples) and conditions, a row cell of names (absent = the
% bundle's run_conditions). The reference maker passes them to the stage
% (make_rust_import_reference, run_eig_heatmap). The run's length is the
% mode's: the stage takes none.
%
% See also: rust_plan_cfg, run_eig_heatmap, make_rust_import_reference

arguments
    cfg (1,1) struct
    settings (1,1) struct
end
KNOWN = {'n_override', 'n_samples', 'n_samples_examples', 'conditions'};
names = fieldnames(settings);
unknown = setdiff(names, KNOWN);
if ~isempty(unknown)
    error('rust_plan_cfg_eig_heatmap:Unknown', 'Unknown setting(s) %s of eig_heatmap (it has %s).', ...
        strjoin(unknown', ', '), strjoin(KNOWN, ', '));
end
for k = 1:numel(names)
    v = settings.(names{k});
    if strcmp(names{k}, 'conditions'); v = reshape(cellstr(v), 1, []); end
    cfg.(['eig_heatmap_' names{k}]) = v;
end
end
