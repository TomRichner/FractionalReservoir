function dt = taud_filtered_gains(d, z, tau)
% TAUD_FILTERED_GAINS The dendrite-filtered gains d_j(z) / (1 + z tau_j) of a network with a dendritic time constant per neuron.
%
%   dt = TAUD_FILTERED_GAINS(d, z, tau)
%
%   d     C x n x nz gains of the presynaptic neurons at the complex rates z
%         (fresp_gain), or C x n (one set of gains, every z)
%   z     1 x nz complex rates (1/s)
%   tau   n x 1 dendritic time constants (s), network order
%   dt    C x n x nz: dt(a, j, q) = d(a, j, q) / (1 + z(q) tau(j))
%
% WHY (docs/TAU_D_SPREAD_DEFINITIONS.md of FractionalReservoirRust,
% section 2.4; Tom accepted the proposals on 2026-12-18). Linearized, the
% network is (I + z T) dx = W D(z) dx with T = diag(tau). Divided on the
% right by the diagonal I + z T, z is an eigenvalue of the Jacobian exactly
% when 1 is an eigenvalue of W D(z) (I + z T)^(-1): the matrix W with
% column j scaled by dt(:, j). The dendrite of neuron j is one more factor
% of neuron j's own frequency response. With one tau for every neuron this
% is d / (1 + tau z), and "1 is an eigenvalue of W dt" is today's
% "1 + tau z is an eigenvalue of W d".
%
% The bulk radius of W dt (fresp_radius(dt, ws)) is the dendrite-filtered
% radius R~(z): the bulk of the rate spectrum is where R~(z) >= 1 (item 3,
% 9, 10), and the mean part of W dt carries the outlier condition (item 11).
%
% See also: taud_real_edge, fresp_radius, fresp_gain
arguments
    d {mustBeNumeric}
    z {mustBeNumeric}
    tau (:,1) double
end
n = size(d, 2);
if numel(tau) ~= n
    error('taud_filtered_gains:Size', 'tau has %d values and the gains have %d neurons.', numel(tau), n);
end
z = reshape(z, 1, 1, []);
if size(d, 3) == 1 && numel(z) > 1
    d = repmat(d, 1, 1, numel(z));
elseif size(d, 3) ~= numel(z)
    error('taud_filtered_gains:Size', 'The gains are given at %d rates and z has %d.', size(d, 3), numel(z));
end
dt = d ./ (1 + z .* reshape(tau, 1, []));
end
