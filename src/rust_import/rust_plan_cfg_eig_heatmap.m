function cfg = rust_plan_cfg_eig_heatmap(cfg, settings)
%RUST_PLAN_CFG_EIG_HEATMAP A plan's settings as the knobs of run_eig_heatmap.
%
%   cfg = rust_plan_cfg_eig_heatmap(cfg, settings)
%
% Every setting is the field cfg.eig_heatmap_<name> of the same name: the
% size arguments of run_eig_heatmap (n_override, n_samples,
% n_samples_examples), conditions, a row cell of names (absent = the
% bundle's run_conditions), and examples, the bundle's own
% cfg.eig_heatmap_examples: a 1 x m struct array with the fields label and
% overrides (an object, {} for none), as mu7chain_config sets it at
% 'essential'. The reference maker passes them to the stage
% (make_rust_import_reference, run_eig_heatmap). The run's length is the
% mode's: the stage takes none.
%
% See also: rust_plan_cfg, run_eig_heatmap, make_rust_import_reference

arguments
    cfg (1,1) struct
    settings (1,1) struct
end
KNOWN = {'n_override', 'n_samples', 'n_samples_examples', 'conditions', 'examples', 'tau_d_spread'};
names = fieldnames(settings);
unknown = setdiff(names, KNOWN);
if ~isempty(unknown)
    error('rust_plan_cfg_eig_heatmap:Unknown', 'Unknown setting(s) %s of eig_heatmap (it has %s).', ...
        strjoin(unknown', ', '), strjoin(KNOWN, ', '));
end
for k = 1:numel(names)
    v = settings.(names{k});
    switch names{k}
        case 'tau_d_spread'
            % The bundle's own setting (bundle_tau_d_spread), not a knob of the stage.
            cfg.tau_d_spread = reshape(double(v), 1, []);
            continue
        case 'conditions'
            v = reshape(cellstr(v), 1, []);
        case 'examples'
            if iscell(v); v = [v{:}]; end                  % objects of different fields
            if ~(isstruct(v) && all(isfield(v, {'label', 'overrides'})) && numel(fieldnames(v)) == 2)
                error('rust_plan_cfg_eig_heatmap:Examples', 'settings.examples is a list of {"label": ..., "overrides": {...}}.');
            end
            v = reshape(v, 1, []);
    end
    cfg.(['eig_heatmap_' names{k}]) = v;
end
end
