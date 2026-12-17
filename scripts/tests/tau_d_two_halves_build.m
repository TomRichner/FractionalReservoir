function [A, B, Wh, maps] = tau_d_two_halves_build(kind, n_half, tau_A, tau_B, args, mode)
% TAU_D_TWO_HALVES_BUILD Two networks with a scalar tau_d and the block-diagonal whole made of them.
%
%   [A, B, Wh, maps] = tau_d_two_halves_build(kind, n_half, tau_A, tau_B, args)
%   [~, ~, Wrong] = tau_d_two_halves_build(kind, n_half, tau_A, tau_B, args, 'uniform')
%
% For test_tau_d_two_halves and make_tau_d_reference (the header of the
% test says what the construction is for). A and B are ordinary models of
% N_HALF neurons with tau_d = TAU_A and TAU_B, on the scalar path. WH has
% 2 N_HALF neurons, tau_d_values equal to TAU_A on A's neurons and TAU_B
% on B's, and is given the halves' W (block-diagonal), S0 and input. All
% three are built, none is run. ARGS are further constructor arguments
% for all three (the integrator, the run length, the Lyapunov method).
%
%   kind   'rich'     SFA on both cell types, product and chain
%                     depression, facilitation, the class's default
%                     weights at gain 2.5 (stable at 12 neurons)
%          'chaotic'  the paper's mu8p25 network without adaptation, as
%                     test_lyapunov_topk uses it (seeds chosen so that
%                     half A is chaotic at 40 neurons and tau_d = 0.05)
%   mode   'uniform' gives the whole TAU_A for every neuron: a wrong
%          whole, for showing that a comparison can fail.
%
% MAPS: pA, pB (the halves' neurons in the whole, which orders neurons by
% cell type: [E_A; E_B; I_A; I_B]) and state_A, state_B (the halves'
% states in the whole's state vector; a half's states keep their order).
% Per-neuron setpoints and the other per-neuron spreads are off, because
% their draws are indexed by position in the network.
%
% See also: tau_d_two_halves_noise, test_tau_d_two_halves, SRNNPairsTestAccess
if nargin < 6; mode = 'halves'; end
A = half(kind, n_half, [65 66], 'tau_d', tau_A, args{:});
B = half(kind, n_half, [61 62], 'tau_d', tau_B, args{:});
A.build(); B.build();
n = 2 * n_half;
% Neurons of the whole are ordered by type: [E_A; E_B; I_A; I_B].
C = A.n_cellTypes;
pA = zeros(n_half, 1); pB = zeros(n_half, 1);
whole_probe = half(kind, n, [71 72], args{:});
rows_A = cell(1, C); rows_B = cell(1, C);          % a half's rows within each type of the whole
for q = 1:C
    nq = numel(A.type_indices{q});
    rows_A{q} = 1:nq;
    rows_B{q} = nq + (1:numel(B.type_indices{q}));
    whole_q = whole_probe.type_indices{q};
    pA(A.type_indices{q}) = whole_q(rows_A{q});
    pB(B.type_indices{q}) = whole_q(rows_B{q});
end
tau = zeros(n, 1);
tau(pA) = tau_A; tau(pB) = tau_B;
if strcmp(mode, 'uniform'); tau(:) = tau_A; end
Wh = half(kind, n, [71 72], 'tau_d_values', tau, args{:});
Wh.build();

W = sparse(n, n);
W(pA, pA) = A.W;
W(pB, pB) = B.W;
Wh.set_W_for_test(W);

LA = A.cached_params.state_layout; LB = B.cached_params.state_layout; LW = Wh.cached_params.state_layout;
state_A = state_map(LA, LW, pA, rows_A, A.cached_params, Wh.cached_params);
state_B = state_map(LB, LW, pB, rows_B, B.cached_params, Wh.cached_params);
assert(isequal(sort([state_A; state_B]), (1:LW.N)'), 'the two halves'' states must tile the whole''s');
assert(issorted(state_A) && issorted(state_B), 'a half''s states must keep their order in the whole');

S0 = zeros(LW.N, 1);
S0(state_A) = A.S0; S0(state_B) = B.S0;
Wh.set_S0_for_test(S0);
u = zeros(n, numel(Wh.t_ex));
u(pA, :) = A.u_ex; u(pB, :) = B.u_ex;
Wh.set_input_for_test(u);
maps = struct('pA', pA, 'pB', pB, 'state_A', state_A, 'state_B', state_B);
end

function m = half(kind, n, seeds, varargin)
% One network of the given kind (see the header). No per-neuron draws
% other than tau_d, and the default stimulus.
common = {'n', n, 'rng_seeds', seeds, 'fs', 400, 'store_full_state', true, 'verbose', 'near-none'};
switch kind
    case 'rich'
        sc = struct();
        sc.E.E.std = struct('tau_rec', [0.5 2], 'tau_rel', [0.3 0.6]);
        sc.E.I.std = struct('model', 'chain', 'tau_rec', [2 5], 'tau_rel', 0.25, 'n2', 2);
        sc.I.E.stf = struct('tau_dec', 0.5, 'tau_fac', 0.25, 'G', 2);
        m = SRNNPairsTestAccess('indegree', 5, 'n_cellTypes', 2, 'cell_type_names', {'E', 'I'}, ...
            'f', [0.5 0.5], 'mu_tilde_relative', [3 -4], 'sigma_tilde_relative', [1 1], ...
            'level_of_chaos', 2.5, 'tau_a', {[0.25 2], 1}, 'c', [0.15 0.1], 'synapse_config', sc, ...
            common{:}, varargin{:});
    case 'chaotic'
        [d, ~, conditions] = srnn_param_preset('celltype_pairs_sfaEI_Sc0p2sig0p1_noise0p025_dualStd_3cond_mu8p25');
        preset = [struct2namevalue(d), struct2namevalue(rmfield(conditions{1}, 'name'))];   % 'no_adaptation'
        noise_off = {'sigma_u_noise', 0, 'sigma_S_c', 0};
        m = SRNNPairsTestAccess(preset{:}, noise_off{:}, 'indegree', 8, 'F_tracks_network', true, ...
            common{:}, varargin{:});
end
end

function map = state_map(Lh, Lw, p, rows, params_h, params_w)
% Where each state of a half sits in the whole's state vector.
map = zeros(Lh.N, 1);
map(Lh.x) = Lw.x(p);
C = params_h.n_cellTypes;
for q = 1:C
    na = params_h.n_a(q);
    if na > 0
        whole_block = reshape(Lw.a{q}, params_w.n_per_type(q), na);
        map(Lh.a{q}) = reshape(whole_block(rows{q}, :), [], 1);
    end
end
for pre = 1:C
    for post = 1:C
        for kind = {'b', 'g'}
            idx_h = Lh.(kind{1}){pre, post};
            if isempty(idx_h); continue; end
            idx_w = Lw.(kind{1}){pre, post};
            ns = numel(idx_h) / params_h.n_per_type(pre);
            whole_block = reshape(idx_w, params_w.n_per_type(pre), ns);
            map(idx_h) = reshape(whole_block(rows{pre}, :), [], 1);
        end
    end
end
assert(all(map > 0), 'every state of the half must be placed');
end
