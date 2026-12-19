function [Mf, d, J, pred, pop, Mt] = ospec_effective_matrix(S, params, ws)
%OSPEC_EFFECTIVE_MATRIX The frozen-gain effective connectivity at one state, its gains, and what theory predicts from them.
%
%   [Mf, d, J, pred, pop] = ospec_effective_matrix(S, params, ws)
%   [Mf, d, J, pred, pop, Mt] = ospec_effective_matrix(S, params, ws)   also the rate matrix
%
% THE OBJECT. The dendritic block of the Jacobian is J_xx = (-I + M)/tau_d
% with M = W .* (gain of the presynaptic neuron on that route): the weights
% each neuron sends, scaled by the slope of its nonlinearity times its
% route's output factor (the available vesicle fraction), with the
% adaptation and depression variables held where they are. M is read off
% the class's own Jacobian, M = I + tau_d J_xx, so it is right for every
% route model.
%
% Outputs
%   Mf    n x n full, the effective connectivity (units of W: an eigenvalue
%         lambda of M is a rate (lambda - 1)/tau_d in 1/s)
%   d     C x n: d(a, j) is the gain of neuron j on its route to
%         postsynaptic type a, recovered exactly from M and W
%         (M(i, j) = W(i, j) d(a, j) for i of type a; least squares over
%         the column, which is exact). 0 where the neuron has no synapse
%         onto that type.
%   J     the sparse full Jacobian, for callers that want it
%   pred  struct, the predictions of the note's section 2 from these gains:
%           K_eff   C x C (post, pre): mu(a, b) sum_{j in b} d(a, j), the
%                   mean part of M
%           K_eig   its eigenvalues: where an outlier sits if it is outside
%                   the bulk
%           R_eff   bulk radius: sqrt of the Perron root of
%                   V(a, b) = s2(a, b) sum_{j in b} d(a, j)^2 (realized s2)
%   pop   struct of population descriptors at this state:
%           dbar    C x C (post, pre) mean gain, drms likewise (rms)
%           rate    1 x C mean rate by type
%           frac_on 1 x C fraction of each type with nonzero slope
%         and per neuron (n x 1; added for the stage, FD-040, so that the
%         operating points are saved and nothing downstream recovers them):
%           x_eff   the argument of the nonlinearity, x - (c/K) sum_k a_k
%           r       the rate, rp its slope (the class's own handles, which
%                   carry the per-neuron setpoints)
%
%   Mt    n x n full, THE RATE MATRIX M_tau = I + tau_0 J_xx: its
%         eigenvalues lambda give the rates of the frozen-gain Jacobian
%         exactly as (lambda - 1) / tau_0. With one dendritic time constant
%         it IS Mf (the same array). With one per neuron (params.tau_d n x 1;
%         ws.tau_d0 the nominal value, ospec_with_tau) J_xx = T^(-1) (M - I)
%         is not (M - I) / tau for any one tau, and Mt is formed from the
%         Jacobian in today's order, J_xx .* tau_0 + I, so that with every
%         tau_i equal to tau_0 it is the scalar run's Mf to the bit (item 2 of
%         docs/TAU_D_SPREAD_DEFINITIONS.md, FractionalReservoirRust,
%         accepted 2026-12-18). Mf stays M = W D, in units of W, for
%         everything measured in units of W (item 5).
%
% Ported from scripts/explorations/outliers/outlier_effective_matrix.m
% (FD-040); the numbers are the same, pop has three more fields.
%
% See also: ospec_weight_stats, ospec_snapshot, ospec_null

S  = S(:);
C  = params.n_cellTypes;
n  = params.n;
ti = ws.ti;
L  = params.state_layout;

J  = SRNNCellTypePairs.compute_Jacobian_fast(S, params);
Jxx = full(J(L.x, L.x));
Mf = Jxx .* params.tau_d;
Mf(1:n + 1:end) = Mf(1:n + 1:end) + 1;
if ~isscalar(params.tau_d)
    % One tau_d per neuron: a neuron with zero gain onto its own type has
    % J_jj = -1/tau_j exactly, and J_jj tau_j + 1 is then rounding unless
    % tau_j is 0.1 (-1/tau_j times tau_j is not -1 for every tau_j). M = W D
    % has a zero there (a zero column for a neuron with no gain at all). The
    % rounding (a) was read back by the gains' fit below as a gain of 1e-18
    % wherever W has a diagonal (the low-rank networks), which the
    % snapshot's "responsive" (d > 0) counted, and (b) split the degenerate
    % zero of M along its Jordan chains by up to 0.4i, differently on the
    % two sides of the crate's tests. Found with the case taud. With every
    % tau_j at 0.1 the entry is already +0, so equal values are the scalar
    % run's to the bit.
    pinned = diag(Jxx) == -1 ./ params.tau_d(:);
    Mf(sub2ind([n n], find(pinned), find(pinned))) = 0;
end
if nargout >= 6
    if isscalar(params.tau_d)
        Mt = Mf;
    else
        Mt = Jxx .* ws.tau_d0;
        Mt(1:n + 1:end) = Mt(1:n + 1:end) + 1;
    end
end
clear Jxx

d = zeros(C, n);
for a = 1:C
    num = sum(Mf(ti{a}, :) .* ws.Wf(ti{a}, :), 1);
    den = ws.col_sq(a, :);
    ok = den > 0;
    d(a, ok) = num(ok) ./ den(ok);
end

K_eff = zeros(C); V = zeros(C); dbar = zeros(C); drms = zeros(C);
for a = 1:C
    for b = 1:C
        g = d(a, ti{b});
        K_eff(a, b) = ws.mu(a, b) * sum(g);
        V(a, b)     = ws.s2(a, b) * sum(g.^2);
        dbar(a, b)  = mean(g);
        drms(a, b)  = sqrt(mean(g.^2));
    end
end
pred = struct('K_eff', K_eff, 'K_eig', eig(K_eff), ...
    'R_eff', sqrt(max(0, max(real(eig(V))))));

if nargout >= 5
    % The rate and the slope, as compute_Jacobian_fast forms them.
    x_eff = S(L.x);
    for q = 1:C
        if params.n_a(q) > 0
            a_q = reshape(S(L.a{q}), params.n_per_type(q), params.n_a(q));
            x_eff(ti{q}) = x_eff(ti{q}) - params.c_eff(q) .* sum(a_q, 2);
        end
    end
    r  = params.activation_function(x_eff);
    rp = params.activation_function_derivative(x_eff);
    rate = zeros(1, C); frac_on = zeros(1, C);
    for q = 1:C
        rate(q) = mean(r(ti{q}));
        frac_on(q) = mean(rp(ti{q}) > 0);
    end
    pop = struct('dbar', dbar, 'drms', drms, 'rate', rate, 'frac_on', frac_on, ...
        'x_eff', x_eff(:), 'r', r(:), 'rp', rp(:));
end
end
