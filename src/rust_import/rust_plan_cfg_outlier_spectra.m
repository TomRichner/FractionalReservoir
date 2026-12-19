function cfg = rust_plan_cfg_outlier_spectra(cfg, settings)
%RUST_PLAN_CFG_OUTLIER_SPECTRA A plan's settings as the knobs of outlier_spectra_stage_plan.
%
%   cfg = rust_plan_cfg_outlier_spectra(cfg, settings)
%
% Every setting is the knob cfg.outlier_spectra_<name> of the same name
% (outlier_spectra_stage_plan lists them, and refuses an unknown one). What
% jsondecode returns is put in the shape the knob has: the lists of names
% (networks, full_networks, long_networks, conditions) are row cells of
% char, a single name included; seeds is an m x 2 matrix, one pair
% included.
%
% A plan's tau_d_spread is the bundle's cfg.tau_d_spread (a dendritic time
% constant per neuron), not a knob of the stage.
%
% See also: rust_plan_cfg, outlier_spectra_stage_plan

arguments
    cfg (1,1) struct
    settings (1,1) struct
end
names = fieldnames(settings);
for k = 1:numel(names)
    v = settings.(names{k});
    switch names{k}
        case 'tau_d_spread'
            % The bundle's own setting (bundle_tau_d_spread), not a knob of the stage.
            cfg.tau_d_spread = reshape(double(v), 1, []);
            continue
        case {'networks', 'full_networks', 'long_networks', 'conditions'}
            v = reshape(cellstr(v), 1, []);
        case 'seeds'
            v = reshape(double(v), [], 2);
    end
    cfg.(['outlier_spectra_' names{k}]) = v;
end
end
