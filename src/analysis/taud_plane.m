function Rp = taud_plane(S, params, ws, sigma, w, free, tau_d)
% TAUD_PLANE The threshold-referred bulk radius R~(z) |1 + tau_d z| on a grid of complex rates, with a dendritic time constant per neuron.
%
%   Rp = TAUD_PLANE(S, params, ws, sigma, w, free, tau_d)
%
%   S        N x 1 state
%   params   model.get_params(); params.tau_d n x 1
%   ws       fresp_weight_stats(params) with ws.tau (ospec_with_tau)
%   sigma, w the grid z = sigma(a) + i w(b) (1/s, rad/s)
%   free     true: the gains with the slow variables free, d(z)
%            (fresp_gain at z); false: the frozen gains, d(infinity)
%   tau_d    the nominal tau_d (s)
%   Rp       n_sigma x n_w single: R~(z) |1 + tau_d z|, R~ the radius of the
%            dendrite-filtered gains d_j / (1 + z tau_j) (fresp_radius of
%            taud_filtered_gains)
%
% WHY THRESHOLD-REFERRED (item 10 of docs/TAU_D_SPREAD_DEFINITIONS.md,
% FractionalReservoirRust, accepted by Tom 2026-12-18). With a time
% constant per neuron the bulk is {z : R~(z) >= 1} and there is no scalar
% threshold; but multiplying by |1 + tau_d z|, which vanishes only at
% -1/tau_d, the region is {z : Rp(z) >= |1 + tau_d z|}, today's test. So
% fresp_plane_edge, switch_boundary_height, the median over states (the
% median of R~ times the one factor at z) and the figures read Rp exactly as
% they read R(z) of a network with one tau_d, and with one tau_d Rp is R(z)
% (to rounding).
%
% Chunks of 2000 grid points, as fresp_run_one's plane.
%
% See also: taud_filtered_gains, fresp_radius, fresp_plane_edge, run_switch_boundary_stage
n_sigma = numel(sigma); n_w = numel(w);
[SG, WW] = ndgrid(sigma, w);
zz = complex(SG(:), WW(:)).';
Rp = zeros(1, numel(zz), 'single');
if ~free
    [~, d_inf] = fresp_gain(S, params, 0);
end
chunk = 2000;
for c0 = 1:chunk:numel(zz)
    sel = c0:min(c0 + chunk - 1, numel(zz));
    if free
        g = fresp_gain(S, params, zz(sel));
    else
        g = d_inf;
    end
    Rt = fresp_radius(taud_filtered_gains(g, zz(sel), ws.tau), ws);
    Rp(sel) = single(Rt .* abs(1 + tau_d * zz(sel)));
end
Rp = reshape(Rp, n_sigma, n_w);
end
