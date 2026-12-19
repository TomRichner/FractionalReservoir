function [h, sigma, w_full, R_full] = switch_boundary_height(r, settings, field)
% SWITCH_BOUNDARY_HEIGHT The pooled boundary of a condition as a surface on both half planes: its zero contour is the predicted edge of the bulk.
%
%   [h, sigma, w_full, R_full] = SWITCH_BOUNDARY_HEIGHT(r, settings)
%   [...] = SWITCH_BOUNDARY_HEIGHT(r, settings, 'R_frozen_plane')   the frozen boundary
%
% r is one element of switch_boundary_load's results, settings its
% settings. The stage saves the median radius R_median on sigma + i w with
% w >= 0; the radius at conj(z) equals the radius at z (the gains there
% are complex conjugates and the radius depends on their moduli only), so
% the lower half plane is the mirror image.
%
%   h       n_sigma x n_w_full: R_median(z) - |1 + tau_d z|; h >= 0 is the
%           region where at least half of the sampled states are predicted
%           to hold bulk eigenvalues; contour(sigma, w_full, h', [0 0])
%           draws its edge
%   sigma   1 x n_sigma (1/s)
%   w_full  1 x n_w_full: -w(end) ... 0 ... w(end) (rad/s)
%   R_full  n_sigma x n_w_full: the mirrored median radius
%
% field names the plane (default 'R_median'). A run with a dendritic time
% constant per neuron saves its planes threshold-referred, R~(z) |1 + tau_d z|
% with tau_d the nominal value (run_switch_boundary_stage, item 10 of
% docs/TAU_D_SPREAD_DEFINITIONS.md, FractionalReservoirRust), so h is read
% the same way, and has R_frozen_plane, the frozen boundary's plane.
%
% See also: switch_boundary_load, run_switch_boundary_stage, fig_main_transients

if nargin < 3 || isempty(field); field = 'R_median'; end
sigma = settings.sigma(:)';
w = settings.w(:)';
assert(w(1) == 0, 'switch_boundary_height:Grid', 'The saved grid must start at the real axis (w(1) = 0).');
w_full = [-fliplr(w(2:end)), w];
P = r.(field);
R_full = [fliplr(P(:, 2:end)), P];
[SG, WW] = ndgrid(sigma, w_full);
h = R_full - abs(1 + r.tau_d * complex(SG, WW));
end
