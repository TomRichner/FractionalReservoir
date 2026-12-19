function [ws, tau_d] = ospec_with_tau(ws, params, tau_nominal)
%OSPEC_WITH_TAU The dendritic time constants of a run, put where the outlier functions read them.
%
%   [ws, tau_d] = ospec_with_tau(ws, params, tau_nominal)
%
%   ws           ospec_weight_stats(params) (or fresp_weight_stats)
%   params       model.get_params(): params.tau_d is the scalar, or n x 1
%                with a dendritic time constant per neuron (tau_d_spread,
%                tau_d_values)
%   tau_nominal  the model's nominal tau_d (model.tau_d, the scalar
%                property; the median of a spread's draw)
%
%   ws     unchanged with one time constant. With one per neuron, two
%          fields more: tau (n x 1, params.tau_d) and tau_d0 (the nominal
%          value), which ospec_effective_matrix (the rate matrix
%          M_tau = I + tau_d0 J_xx), ospec_snapshot, ospec_null and
%          ospec_dense_spectrum read. Their presence is what says "one per
%          neuron".
%   tau_d  the scalar every saved rate is (lambda - 1) / tau_d with: the one
%          time constant, or the nominal value. A saved tau_d is always that
%          scalar; the n values are saved as tau_d_vector (item 16 of
%          docs/TAU_D_SPREAD_DEFINITIONS.md, FractionalReservoirRust).
%
% See also: ospec_effective_matrix, ospec_run, taud_real_edge
if isscalar(params.tau_d)
    tau_d = params.tau_d;
    return;
end
if ~(isscalar(tau_nominal) && isfinite(tau_nominal) && tau_nominal > 0)
    error('ospec_with_tau:Nominal', 'The nominal tau_d must be one positive number.');
end
tau_d = tau_nominal;
ws.tau = params.tau_d(:);
ws.tau_d0 = tau_nominal;
end
