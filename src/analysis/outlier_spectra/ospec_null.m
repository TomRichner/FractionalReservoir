function c = ospec_null(S, params, ws, n_null, n_shuffle)
%OSPEC_NULL Where the bulk ends at one state: null draws with the observed gains, and the gain controls.
%
%   c = ospec_null(S, params, ws, n_null, n_shuffle)
%
% THE NULL FOR THE BULK. The bulk is what a matrix with no mean structure
% and these gains would have. Each draw takes the realized W, removes the
% realized block means (after sparsity, so the variance the mask makes from
% the block means stays in: 95% of the bulk variance at the reference
% network), permutes the entries within each block (same entry
% distribution, same number of synapses, no relation left between a
% neuron's weights and its gain, no low-rank part), and applies the
% observed gains to the columns. The rightmost real part and the largest
% modulus of each draw's spectrum are kept; their 95th percentiles are the
% calibrated right edge and radius at this state, to set beside the
% predicted R_eff.
%
% THE GAIN CONTROLS, on the actual W (the note's controls, and the sibling
% report's shuffle):
%   shuffle   gains permuted among the neurons of each type (keeps the mean
%             and the spread of the gains by type, breaks which neuron has
%             which gain)
%   typemean  every neuron given its type's mean gain (no spread)
%   uniform   every neuron given the rms of all gains (no E-I difference,
%             same bulk size: the mean structure back at its structural
%             ratio to the bulk). uniform_mean_re uses the grand mean.
%
% Fields
%   R_eff            predicted radius at this state
%   null_re, null_abs    n_null x 1: rightmost real part, largest modulus
%   q95_re, q95_abs, med_re, med_abs    their summaries
%   obs_re           rightmost real part of the actual M
%   shuf_re          n_shuffle x 1: rightmost real part under the shuffle
%   obs_pct_in_shuffle   fraction of shuffles whose rightmost is BELOW the
%                    observed one (near 0: the actual assignment of gains
%                    to neurons keeps the edge further in than chance)
%   typemean_re, uniform_re, uniform_mean_re   rightmost real part under
%                    those controls
%   ev_M             n x 1: the whole spectrum of the actual M (for the
%                    complex-plane figure)
%   ev_null          n x 3: the whole spectrum of the first three null draws
%   ev_uniform       n x 1: the whole spectrum under the uniform control
%
% WITH A DENDRITIC TIME CONSTANT PER NEURON (ws.tau_d0, ospec_with_tau;
% item 2 of docs/TAU_D_SPREAD_DEFINITIONS.md, FractionalReservoirRust,
% accepted 2026-12-18) everything above stays in units of W (item 5: kappa
% and the controls are statements about M), and two fields are added for
% the rate plane, the eigenvalues of the rate matrix I + tau_d0 T^(-1) (X - I)
% of each X, whose eigenvalue mu is the rate (mu - 1) / tau_d0:
%   ev_M_tau     n x 1: of the actual M (M_tau of ospec_effective_matrix)
%   ev_null_tau  n x 3: of the first three null draws, with the same tau_i
% No random number is drawn for them.
%
% RANDOM NUMBERS. The permutations come from the global stream. ospec_run
% seeds it before each state (from the run's seed and the state's number),
% so a run's null is the same in the client and on any pool worker; the
% exploration left the stream where it was.
%
% Ported from scripts/explorations/outliers/outlier_null.m (FD-040),
% unchanged otherwise.
%
% See also: ospec_effective_matrix, ospec_measures, ospec_run

if nargin < 4 || isempty(n_null);    n_null = 40;    end
if nargin < 5 || isempty(n_shuffle); n_shuffle = 20; end

per_neuron = isfield(ws, 'tau_d0');
if per_neuron
    [Mf, d, ~, pred, ~, Mt] = ospec_effective_matrix(S, params, ws);
    rate_of = ws.tau_d0 ./ ws.tau;                % row scaling of the rate matrix of a null draw
else
    [Mf, d, ~, pred] = ospec_effective_matrix(S, params, ws);
end
C  = params.n_cellTypes;
n  = params.n;
ti = ws.ti;

% Gains as an n x n mask: row i of type a, column j gets d(a, j).
Dmat = zeros(n);
for a = 1:C
    Dmat(ti{a}, :) = repmat(d(a, :), numel(ti{a}), 1);
end

% Centered W, block by block.
Wc = ws.Wf;
for a = 1:C
    for b = 1:C
        Wc(ti{a}, ti{b}) = Wc(ti{a}, ti{b}) - ws.mu(a, b);
    end
end

null_re = zeros(n_null, 1); null_abs = zeros(n_null, 1);
n_ev_null = min(3, n_null);
ev_null = complex(zeros(n, n_ev_null));
if per_neuron; ev_null_tau = complex(zeros(n, n_ev_null)); end
for k = 1:n_null
    Wn = Wc;
    for a = 1:C
        for b = 1:C
            blk = Wc(ti{a}, ti{b});
            blk(:) = blk(randperm(numel(blk)));
            Wn(ti{a}, ti{b}) = blk;
        end
    end
    Mn = Wn .* Dmat;
    ev = eig(Mn);
    if k <= n_ev_null
        ev_null(:, k) = ev;
        if per_neuron
            Mn = rate_of .* Mn;
            Mn(1:n + 1:end) = Mn(1:n + 1:end) + (1 - rate_of(:)');
            ev_null_tau(:, k) = eig(Mn);
        end
    end
    null_re(k)  = max(real(ev));
    null_abs(k) = max(abs(ev));
end

ev_M = eig(Mf);
obs_re = max(real(ev_M));

shuf_re = zeros(n_shuffle, 1);
for k = 1:n_shuffle
    Dsh = Dmat;
    for b = 1:C
        cols = ti{b};
        Dsh(:, cols) = Dmat(:, cols(randperm(numel(cols))));
    end
    shuf_re(k) = max(real(eig(ws.Wf .* Dsh)));
end

Dtm = Dmat;
for a = 1:C
    for b = 1:C
        Dtm(ti{a}, ti{b}) = mean(d(a, ti{b}));
    end
end
typemean_re = max(real(eig(ws.Wf .* Dtm)));
% Uniform gain at the rms of the observed gains, so the bulk keeps its size
% and only the E-I difference of the gains is removed (the grand MEAN gain
% is kept as uniform_mean_re: it shrinks the bulk as well).
ev_uniform = eig(ws.Wf .* sqrt(mean(d(:).^2)));
uniform_re = max(real(ev_uniform));
uniform_mean_re = max(real(eig(ws.Wf .* mean(d(:)))));

c = struct('R_eff', pred.R_eff, 'null_re', null_re, 'null_abs', null_abs, ...
    'q95_re', quantile_(null_re, 0.95), 'q95_abs', quantile_(null_abs, 0.95), ...
    'med_re', median(null_re), 'med_abs', median(null_abs), ...
    'obs_re', obs_re, 'shuf_re', shuf_re, ...
    'obs_pct_in_shuffle', mean(shuf_re < obs_re), ...
    'typemean_re', typemean_re, 'uniform_re', uniform_re, 'uniform_mean_re', uniform_mean_re, ...
    'ev_M', ev_M, 'ev_null', ev_null, 'ev_uniform', ev_uniform);
if per_neuron
    c.ev_M_tau = eig(Mt);
    c.ev_null_tau = ev_null_tau;
end
end

function q = quantile_(x, p)
% Quantile by linear interpolation of the sorted sample, without the
% Statistics Toolbox.
x = sort(x(:));
m = numel(x);
if m == 0; q = NaN; return; end
pos = min(max(p * m + 0.5, 1), m);
lo = floor(pos); hi = ceil(pos);
q = x(lo) + (pos - lo) * (x(hi) - x(lo));
end
