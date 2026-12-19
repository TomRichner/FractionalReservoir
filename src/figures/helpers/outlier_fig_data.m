function F = outlier_fig_data(cfg, caller, kind, want)
% OUTLIER_FIG_DATA What the four outlier figures draw, read from ONE run's outlier_spectra stage.
%
%   F = outlier_fig_data(cfg, 'fig_outlier_plane', 'plane')
%   F = outlier_fig_data(cfg, 'fig_outlier_dose', 'dose', 'networks', 'dose')
%
% THE ONLY PLACE the outlier figures (fig_outlier_plane, _dose,
% _slow_variables, _dwell; FD-045) read the stage's files (FD-040; the
% contract is the header of ospec_load_run). A figure never touches a run's
% struct R: this function loads each run it needs, keeps the few numbers
% the figure of that `kind` draws or tabulates (the local functions
% reduce_*, which name every field of R that is used), and lets R go. So a
% renamed field of the contract is a change to this file alone.
%
% It reads one run directory, <cfg.run_dir>/outlier_spectra/ospec_index.mat,
% or the index file given as cfg.data_file, and errors when neither is
% there (resolve_data_file: no fallback to another location).
%
% INPUT
%   cfg      the figure's cfg: run_dir, data_file, conditions, seed
%   caller   the figure's name, for error identifiers
%   kind     'plane' | 'dose' | 'slow' | 'dwell'
%   networks (name-value) cellstr of network names as the index has them,
%            in the order to draw; or 'dose': the reference and every
%            E-to-E level (EEx<a>p<b>) the index holds, by level
%   x_thr    (name-value; 'slow') the dendritic fraction that makes an
%            eigenvalue of the full Jacobian a network mode (0.1). It
%            enters the table's checks of the continuation only; the
%            figure draws every eigenvalue (d.lam) whatever its share.
%
% OUTPUT F
%   file, folder      the index file and the stage's folder
%   settings          the plan the stage ran
%   networks          1 x n_net cellstr; net_labels the same as axis text
%   cond_names        1 x n_cond cellstr, in the order drawn (select_conditions)
%   colors, titles    per condition (manuscript_style, sentence case)
%   seeds             n_seed x 2, in the order of the index (the stage lists
%                     the seeds outermost, so row 1 is the first seed run)
%   i_seed            the row of `seeds` that is DRAWN where one seed is
%                     drawn: cfg.seed ([] = row 1; a first seed number or
%                     the 1 x 2 pair)
%   D                 n_net x n_cond x n_seed cell: the reduced run, or []
%                     where the index has no finished run
%   window_txt        the measured window(s) for a caption, from the runs
%                     ('20 s', or '200 s (reference), 20 s (EEx1p5)': the
%                     networks need not share one window, FD-057)
%   n_failed          runs of the selection the index marks as not finished
%   st                manuscript_style()
%
% Errors (identifier <caller>:...): NoNetwork (a named network is not in
% the index), NoRuns (nothing finished in the selection), NoSeed (cfg.seed
% is not a seed of the selection), NeedsDense / NeedsFull (kind 'slow' on
% runs without the dense full-Jacobian spectra; a figure may ask),
% NeedsMode (kind 'slow' on runs that did not save the structural mode).
%
% See also: ospec_read_index, ospec_load_run, ospec_measures,
%           ospec_excursions, fig_outlier_plane, fig_outlier_dose,
%           fig_outlier_slow_variables, fig_outlier_dwell

arguments
    cfg (1,1) struct
    caller (1,:) char
    kind (1,:) char {mustBeMember(kind, {'plane', 'dose', 'slow', 'dwell'})}
    want.networks = {'reference', 'EEx1p5'}
    want.x_thr (1,1) double = 0.1
end

F = struct();
F.file = resolve_data_file(cfg.data_file, cfg.run_dir, ...
    {fullfile(cfg.run_dir, 'outlier_spectra')}, 'ospec_index.mat', ...
    'Run the opt-in stage outlier_spectra (run_outlier_spectra_stage) first');
F.folder = fileparts(F.file);
[runs, F.settings] = ospec_read_index(F.folder);

%% Networks
have = unique(runs.network, 'stable');
if ischar(want.networks) && strcmp(want.networks, 'dose')
    level = cellfun(@ee_level, have);
    keep = ~isnan(level);
    [~, order] = sort(level(keep));
    nets = have(keep); nets = nets(order);
else
    nets = cellstr(want.networks);
    missing = setdiff(nets, have);
    if ~isempty(missing)
        error([caller ':NoNetwork'], 'No runs of network ''%s'' in %s; it holds: %s.', ...
            missing{1}, F.file, strjoin(have, ', '));
    end
end
nets = reshape(nets, 1, []);
if isempty(nets)
    error([caller ':NoNetwork'], 'No reference or E-to-E network in %s; it holds: %s.', F.file, strjoin(have, ', '));
end
sel = ismember(runs.network, nets);
F.n_failed = nnz(sel & ~runs.ok);
runs = runs(sel & runs.ok, :);
if isempty(runs)
    error([caller ':NoRuns'], 'No finished run of %s in %s.', strjoin(nets, ', '), F.file);
end
F.networks = nets;
F.net_labels = cellfun(@net_label, nets, 'UniformOutput', false);

%% Conditions, seeds
F.cond_names = select_conditions(unique(runs.condition, 'stable'), cfg.conditions);
F.st = manuscript_style();
F.colors = cellfun(@(c) F.st.condition_color(c), F.cond_names, 'UniformOutput', false);
F.titles = grouped_condition_label(F.cond_names, 'sentence');
runs = runs(ismember(runs.condition, F.cond_names), :);
F.seeds = unique([runs.seed1, runs.seed2], 'rows', 'stable');
F.i_seed = 1;
if ~isempty(cfg.seed)
    s = cfg.seed(:)';
    if isscalar(s)
        k = find(F.seeds(:, 1) == s, 1);
    else
        k = find(F.seeds(:, 1) == s(1) & F.seeds(:, 2) == s(2), 1);
    end
    if isempty(k)
        error([caller ':NoSeed'], 'Seed %s is not among the seeds of these runs: %s.', mat2str(s), mat2str(F.seeds));
    end
    F.i_seed = k;
end

%% The runs, reduced
n_net = numel(nets); n_cond = numel(F.cond_names); n_seed = size(F.seeds, 1);
F.D = cell(n_net, n_cond, n_seed);
for k = 1:height(runs)
    w = strcmp(nets, runs.network{k});
    c = strcmp(F.cond_names, runs.condition{k});
    s = F.seeds(:, 1) == runs.seed1(k) & F.seeds(:, 2) == runs.seed2(k);
    R = ospec_load_run(F.folder, runs(k, :));
    switch kind
        case 'plane'; d = reduce_plane(R, caller);
        case 'dose';  d = reduce_dose(R);
        case 'slow';  d = reduce_slow(R, want.x_thr, caller);
        case 'dwell'; d = reduce_dwell(R);
    end
    d.network = R.network; d.condition = R.condition; d.seed = R.seed; d.n = R.n;
    d.window_s = R.window_s; d.n_cal = numel(R.cal.t);
    F.D{w, c, s} = d;
end
F.window_txt = window_text(F.D, nets);
end

function s = window_text(D, nets)
% The measured windows of the loaded runs, for a caption: '20 s' when every
% run has one length, else '200 s (reference), 20 s (EEx1p1, ...)'. The
% networks need not share one window (FD-057: only long_networks get the
% long one), so a caption must not take the first run's for all.
win = nan(1, numel(nets));
for w = 1:numel(nets)
    r = D(w, :, :); r = r(~cellfun(@isempty, r));
    if ~isempty(r); win(w) = max(cellfun(@(d) d.window_s, r)); end
end
u = unique(win(~isnan(win)), 'stable');
if isscalar(u)
    s = sprintf('%g s', u);
    return
end
parts = arrayfun(@(v) sprintf('%g s (%s)', v, strjoin(nets(win == v), ', ')), sort(u, 'descend'), 'UniformOutput', false);
s = strjoin(parts, ', ');
end

%% ------------------------------------------------------------------------
function d = reduce_plane(R, caller)
% The frozen-gain spectra at the calibration states as RATES (1/s), each
% state's own theoretical radius, the null spectra, and the neurons'
% operating points; and THE LINEAR NETWORK of the same weights (f(x) = x:
% no adaptation, no depression, unit slope), whose Jacobian is
% (-I + W)/tau_d: its spectrum (R.ref.ev_W - 1)/tau_d and the theoretical
% bulk radius R.ref.R_struct/tau_d (Plan 4, FD-059). The weights are the
% same in every condition of a network and seed, so these two are too.
tau = R.tau_d;
if ~isequal(R.cell_type_names(:)', {'E', 'I'})
    error([caller ':Types'], 'The figure colors E and I; the run has types %s.', strjoin(R.cell_type_names, ', '));
end
% A run with a dendritic time constant per neuron (R.tau_d_vector; items 1
% to 3 of docs/TAU_D_SPREAD_DEFINITIONS.md, FractionalReservoirRust): the
% rates are the eigenvalues of T^(-1) (M - I) itself, saved through the
% rate matrix as the _tau twins (ospec_run), and R.tau_d is the nominal
% value; the circles stay the theoretical bulk FOR THE NOMINAL tau_d
% (item 3: the bulk is then the level set R~(z) = 1, an almost-circle the
% panel cannot tell from this one), and d.nominal_circle says so.
d.tau_d = tau;
d.per_neuron_tau = isfield(R, 'tau_d_vector') && ~isempty(R.tau_d_vector);
d.center = -1 / tau;
ev = R.cal.ev_M; ev_lin = R.ref.ev_W; nul = cat(3, R.null.ev_null);   % n x n_draws x n_cal
if d.per_neuron_tau
    ev = R.cal.ev_M_tau; ev_lin = R.ref.ev_W_tau; nul = cat(3, R.null.ev_null_tau);
end
d.z = (ev - 1) ./ tau;                                  % n x n_cal
d.rad = R.cal.R_eff ./ tau;                             % 1 x n_cal: each state's own theoretical radius
d.kappa = R.kappa;                                      % the null-calibrated reach, as a factor on the radius
d.z_lin = (ev_lin(:) - 1) ./ tau;                       % n x 1: the linear network's eigenvalues
d.rad_lin = R.ref.R_struct / tau;                       % its theoretical bulk radius
d.z_null = (nul - 1) ./ tau;
d.ratio_theory_med = median(R.ratio_theory, 'omitnan'); % over the whole window
d.t = R.cal.t;
d.u = R.cal.u; d.rate = R.cal.rate; d.slope = R.cal.slope;
d.type = R.cal.cell_type(:);
d.S_a = R.S_a;
end

function d = reduce_dose(R)
% One row of measures (ospec_measures), the ones the dose figure plots or
% tabulates, and linear_ratio: the rightmost real part of the eigenvalues of
% W over the structural bulk radius, the detachment of the LINEAR network
% (f(x) = x) of the same weights. (structural_ratio, the horizontal
% position, is the outlier of the block-mean matrix over that radius: the
% same where the structure makes an outlier, but about 0.2 in the reference
% network, whose rightmost eigenvalue is the edge of the bulk, about 1.)
m = ospec_measures(R);
r = m.row;
d.linear_ratio = max(real(R.ref.ev_W)) / R.ref.R_struct;
keep = {'structural_ratio', 'ratio_theory_med', 'ratio_theory_p05', 'ratio_theory_p95', 'rho_uniform_theory', ...
    'reined_theory', 'frac_on_E', 'frac_on_I', 'gain_ratio_EI', 'kappa', 'lambda_1', 'rate_top_med', 'frac_unstable'};
for k = 1:numel(keep)
    d.(keep{k}) = r.(keep{k});
end
end

function d = reduce_slow(R, x_thr, caller)
% The dense full-Jacobian spectra at the calibration states (1/s): every
% eigenvalue (lam); the STRUCTURAL mode, the frozen-gain eigenvalue whose
% eigenvector overlaps most with the structural mode's (ospec_snapshot;
% the mode S8 panel B follows), as a rate, and its continuation in the full
% Jacobian; and the same pair for the RIGHTMOST frozen-gain eigenvalue,
% which the table still reports.
if ~R.has_dense || isempty(R.dense)
    error([caller ':NeedsDense'], ['The run %s, %s, seed [%d %d] has no dense full-Jacobian spectra: the stage ' ...
        'computes them for its full networks only (cfg.outlier_spectra_full_networks).'], ...
        R.network, R.condition, R.seed(1), R.seed(2));
end
D = R.dense;
lam = double([D.lam]); xf = double([D.xfrac]); ov = double([D.ov]);   % N x n_cal
d.tau_d = R.tau_d;
d.x_thr = x_thr;
d.lam = lam;                                            % N x n_cal: the whole spectrum
d.n_net = sum(xf >= x_thr, 1);                          % eigenvalues with at least x_thr of their norm^2 in the dendritic variables
if ~isfield(D, 'mode_lam_M') || ~isfield(D, 'mode_cont')
    error([caller ':NeedsMode'], ['The run %s, %s, seed [%d %d] did not save the structural mode at its calibration ' ...
        'states (dense.mode_lam_M, dense.mode_cont): rerun the stage.'], R.network, R.condition, R.seed(1), R.seed(2));
end
% With a dendritic time constant per neuron the frozen rates are the
% eigenvalues of T^(-1) (M - I) (the _tau twins, ospec_dense_spectrum) and
% the linear network's is its own T^(-1) (W - I)'s (ref.lam0_tau).
lam_mode = [D.mode_lam_M]; lam_1 = [D.lam1_M]; lam0 = R.ref.lam0;
if isfield(D, 'mode_lam_M_tau')
    lam_mode = [D.mode_lam_M_tau]; lam_1 = [D.lam1_M_tau]; lam0 = R.ref.lam0_tau;
end
d.mode_frozen = (lam_mode - 1) ./ R.tau_d;              % 1 x n_cal complex: the structural mode with the gains frozen
d.mode_cont = [D.mode_cont]; d.mode_cont_ov = [D.mode_cont_ov];
d.mode_ov_M = [D.mode_ov_M];                            % overlap of that frozen mode with the structural eigenvector
d.mode_is_rightmost = logical([D.mode_is_rightmost]);
d.lam0_rate = (lam0 - 1) / R.tau_d;
d.per_neuron_tau = isfield(D, 'mode_lam_M_tau');           % a dendritic time constant per neuron                     % the structural eigenvalue itself (of W), as a rate
d.has_slow = R.N > R.n;                                 % adaptation or depression variables beside the dendritic ones
d.frozen = (lam_1 - 1) ./ R.tau_d;                      % 1 x n_cal complex
d.cont = [D.cont]; d.cont_ov = [D.cont_ov]; d.cont_xfrac = [D.cont_xfrac];
d.n_pos = [D.n_pos]; d.abscissa = [D.abscissa];
% The continuation under another dendritic fraction: is it the same eigenvalue?
thr_alt = [0.02 0.3];
d.thr_alt = thr_alt;
d.same_alt = false(numel(thr_alt), size(lam, 2));
for q = 1:size(lam, 2)
    for j = 1:numel(thr_alt)
        o = ov(:, q); o(xf(:, q) < thr_alt(j)) = -Inf;
        [~, i] = max(o);
        z = complex(real(lam(i, q)), abs(imag(lam(i, q))));
        d.same_alt(j, q) = abs(z - d.cont(q)) <= 1e-4 * max(1, abs(d.cont(q)));
    end
end
end

function d = reduce_dwell(R)
% The excursions of the rightmost eigenvalue beyond zero: frozen gains
% (the series at R.dt) and the full Jacobian's rightmost network mode (at
% R.full.dt; an eigenvalue beyond zero is a network mode, ospec_load_run).
d.frozen = ospec_excursions(R.t, R.rate_top);
d.has_full = R.has_full_series && ~isempty(R.full);
d.full = [];
if d.has_full
    d.full = ospec_excursions(R.full.t, real(R.full.net));
end
end

function v = ee_level(name)
% The E-to-E multiple of a network name: 1 for 'reference', a.b for
% 'EEx<a>p<b>', NaN for anything else (another structure, a variant).
if strcmp(name, 'reference')
    v = 1;
    return
end
tok = regexp(name, '^EEx(\d+)p(\d+)$', 'tokens', 'once');
if isempty(tok); v = NaN; else; v = str2double([tok{1} '.' tok{2}]); end
end

function s = net_label(name)
tok = regexp(name, '^EEx(\d+)p(\d+)$', 'tokens', 'once');
if ~isempty(tok)
    s = sprintf('E-to-E %s %s.%s', char(215), tok{1}, tok{2});   % the sign itself, as Figure 5 and S3 write it (TeX's times set it with wide spaces)
elseif strcmp(name, 'reference')
    s = 'Reference';
else
    s = strrep(name, '_', '\_');
end
end
