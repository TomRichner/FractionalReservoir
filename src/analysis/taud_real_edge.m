function x = taud_real_edge(d, ws, tau, scale)
% TAUD_REAL_EDGE The right edge of the bulk of the rate spectrum on the real axis, with a dendritic time constant per neuron: the root of scale R~(x) = 1.
%
%   x = TAUD_REAL_EDGE(d, ws, tau)          the theoretical edge (scale 1)
%   x = TAUD_REAL_EDGE(d, ws, tau, scale)   the edge with a calibration factor on the radius (kappa)
%
%   d      C x n gains (d(a, j): presynaptic neuron j on its route to
%          type a; 0 where it has none), frozen or at z = 0: real values
%          (a complex array with zero imaginary parts is read as its moduli)
%   ws     the weight statistics (ospec_weight_stats, fresp_weight_stats):
%          ws.ti (the neurons of each type) and ws.s2 (C x C block variances)
%   tau    n x 1 dendritic time constants (s), network order
%   scale  the factor on the radius (default 1)
%   x      the edge, 1/s
%
% THE DEFINITION (docs/TAU_D_SPREAD_DEFINITIONS.md of
% FractionalReservoirRust, items 4 and 10; accepted by Tom, 2026-12-18).
% With a time constant per neuron the bulk of the frozen-gain rate spectrum,
% the eigenvalues of T^(-1) (W D - I), is where R~(z) >= 1, R~ the radius of
% the gains filtered by the dendrites (taud_filtered_gains):
%
%   R~(x)^2 = max Re eig V~(x),   V~(a, b) = s2(a, b) sum_{j in b} d(a, j)^2 / (1 + x tau_j)^2 .
%
% On the real axis to the right of every pole -1/tau_j of a neuron with a
% nonzero gain, R~ falls strictly as x grows, from +Inf to 0, so
% scale R~(x) = 1 has one root: the edge. With one tau it is
% (scale R_eff - 1) / tau, today's rate_edge, to rounding.
%
% BY BISECTION, on [x_lo, x_hi]: x_lo = -1 / max{tau_j : neuron j has a
% nonzero gain} (scale R~ is +Inf there and never evaluated), x_hi =
% max(0, (scale R~(0) - 1) / min tau_j), where scale R~ <= 1 (for x >= 0,
% 1 + x tau_j >= 1 + x min tau). Halved until the midpoint is one of the two
% ends (about 60 halvings); x is the midpoint of the last bracket. The
% radius is computed as fresp_radius and ospec_effective_matrix compute it,
% sqrt(max(0, max(real(eig(V))))). The crate's port (src/stages/taud.rs)
% does the same halvings.
%
% A network in which every gain is zero has no bulk: its rate spectrum is
% the set of -1/tau_j, and x is the rightmost, -1/max(tau) (with one tau,
% (0 - 1)/tau, today's value).
%
% See also: taud_filtered_gains, ospec_run, run_switch_boundary_stage
arguments
    d (:,:) double
    ws (1,1) struct
    tau (:,1) double
    scale (1,1) double = 1
end
[C, n] = size(d);
if numel(tau) ~= n
    error('taud_real_edge:Size', 'tau has %d values and the gains have %d neurons.', numel(tau), n);
end
tau = reshape(tau, 1, n);
on = any(d ~= 0, 1);
if ~any(on)
    x = -1 / max(tau);
    return;
end
x_lo = -1 / max(tau(on));
x_hi = max(0, (scale * radius_at(0) - 1) / min(tau(on)));
a = x_lo; b = x_hi;
for it = 1:400
    m = a + (b - a) / 2;
    if m <= a || m >= b; break; end
    if scale * radius_at(m) >= 1
        a = m;
    else
        b = m;
    end
end
x = a + (b - a) / 2;

    function R = radius_at(xq)
        V = zeros(C);
        f = 1 + xq .* tau;
        for p = 1:C
            for q = 1:C
                g = d(p, ws.ti{q}) ./ f(ws.ti{q});
                V(p, q) = ws.s2(p, q) * sum(abs(g).^2);
            end
        end
        R = sqrt(max(0, max(real(eig(V)))));
    end
end
