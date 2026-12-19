function [new, note] = rust_import_ospec_align(ref, new)
%RUST_IMPORT_OSPEC_ALIGN An imported outlier run put in MATLAB's order and phase before the leaf-by-leaf comparison.
%
%   [new, note] = rust_import_ospec_align(ref, new)
%
%   ref    R of a run file MATLAB's stage wrote (ospec_load_run)
%   new    R of the same run as rust_import_ospec_run wrote it
%   new    the same numbers, with what two correct eigenvalue routines
%          return differently made the same as REF's
%   note   counts of what was done (printed by the tests)
%
% Used by test_rust_import_outlier_spectra and
% test_rust_import_outlier_structures before rust_import_compare. An
% eigenvalue problem has no order of its eigenvalues and no phase of its
% eigenvectors: MATLAB's eig (LAPACK) and the crate's routine return the
% same set and the same directions, listed and scaled differently, and no
% figure reads the order or the phase. So that the comparison is still of
% every element:
%
%   SPECTRA AS SETS. Each column of cal.ev_M, cal.ev_uniform, null(k).ev_M,
%   null(k).ev_null, null(k).ev_uniform, ref.ev_W and of
%   structural.K_eig_realized and lambda_O is reordered so that each
%   eigenvalue is beside the nearest of REF's (the closest pair first, each
%   used once). dense(k).lam is the whole spectrum of the full Jacobian by
%   real part, where ties and conjugate pairs fall either way: it is
%   matched the same way and dense(k).ov and xfrac, which are per
%   eigenvalue, are carried along. The same for each state of full.lam with
%   full.xfrac, pr and coh. Two spectra that differ still differ after it.
%
%   EIGENVECTORS UP TO A PHASE. Each column of V_top, and ref.r0 and
%   ref.l0, is multiplied by the unit complex number that brings it nearest
%   REF's column (the phase of their inner product). A column that is not
%   the same direction still differs after it.
%
%   WHAT IS NOT DEFINED, and is set to REF's and counted. The rules are
%   those of the crate's own test of its stage against MATLAB's
%   (FractionalReservoirRust, tests/regression/ospec.rs), by the same
%   numbers:
%   - A neuron at the floor or the ceiling has gain zero and its column of
%     the frozen-gain matrix M is zero: the eigenvalue 0 of M is as many
%     times degenerate as there are such neurons, and an eigenvector of it
%     is any vector of that eigenspace. Where a kept mode's eigenvalue is
%     within ZERO_CLUSTER (1e-6) of zero on both sides, the column of V_top
%     and R.coh, which is read off it, are whatever the routine returns
%     (note.undefined_vectors).
%     The same of what is read off the eigenvector of a mode that IS
%     that eigenvalue: dense(k).ov (every overlap is with the eigenvector
%     of the rightmost eigenvalue of M) and the continuation chosen by it
%     (cont, cont_ov, cont_xfrac) at a state whose lam1_M is in the
%     cluster; mode.ov at a state where the followed mode has sunk into
%     it; full.xfrac, pr and coh of an eigenvalue of the full Jacobian at
%     -1/tau_d, where the cluster is.
%   - That eigenvalue sits on Jordan blocks, where rounding of size eps
%     moves a computed eigenvalue by up to sqrt(eps): 0 becomes 2.5e-9 on
%     one side and 0 on the other. An entry of ev_top, re_keep or abs_keep
%     below 1e-4 on both sides that agrees within EIGENVALUE_DEFECTIVE
%     (1e-6) is such a one (note.defective). In the full Jacobian the same
%     eigenvalues are at -1/tau_d: an entry of full.lam, full.bound,
%     full.abscissa and dense(k).lam within 1e-4/tau_d of it on both
%     sides, agreeing within 1e-6 of the spectrum's extent, likewise.
%   - An eigenvalue of the full Jacobian with several eigenvectors (that
%     cluster; two routes of a silent neuron relaxing at one rate) has no
%     eigenvector of its own: dense(k).ov and xfrac, which are read off
%     "its" eigenvector, are compared for the eigenvalues that stand alone
%     (no other within 1e-5 of the extent in MATLAB's list) and not for the
%     others (note.undefined_dense).
%     Nor is dense(k).ov compared for an eigenvalue whose eigenvector has no
%     dendritic part (a share below 1e-12 on both sides: a slow mode of
%     one neuron): the overlap is that part's over the root of its share,
%     rounding over rounding. full.coh, the uniform share of that part,
%     likewise.
%   - full.lam holds the k rightmost eigenvalues. Where eigenvalues tie at
%     the cut to rounding (a conjugate pair of M with real part 1e-16
%     beside the cluster at zero), which of them are among the k is
%     rounding: when every eigenvalue one side lists and the other does not
%     has its real part within 1e-9 of the extent of the smallest real part
%     listed, those entries of full.lam, xfrac, pr and coh are not compared
%     (note.ties).
%
%   RESIDUALS. R.res (the norm of M v - lambda v) and lya.orth_defect_max
%   are rounding error on both sides, of sizes that depend on the routine.
%   Where both are below 1e-12 (the crate's RESIDUAL) the import's is set
%   to REF's and counted; a residual above it on either side is compared.
%
% Nothing else is touched. No tolerance is set here.
%
% See also: rust_import_compare, rust_import_tol_settings, rust_import_ospec_run

arguments
    ref (1,1) struct
    new (1,1) struct
end
RESIDUAL = 1e-12;
ZERO_CLUSTER = 1e-6;
DEFECTIVE = 1e-6;
NEAR = 1e-4;
ALONE = 1e-5;
TIE = 1e-9;
note = struct('spectra', 0, 'vectors', 0, 'undefined_vectors', 0, 'defective', 0, 'undefined_dense', 0, 'ties', 0, ...
    'residuals', 0);
leak = -1 / ref.tau_d;                               % where the full Jacobian's defective eigenvalues sit

% The degenerate zero of M on its Jordan blocks.
ev_top_as_read = new.ev_top;                        % before the alignment below sets the chain's members to MATLAB's
for f = {'ev_top', 're_keep', 'abs_keep'}
    a = ref.(f{1}); b = new.(f{1});
    if ~isequal(size(a), size(b)); continue; end
    at = abs(a) <= NEAR & abs(b) <= NEAR & abs(a - b) <= DEFECTIVE & a ~= b;
    if strcmp(f{1}, 'ev_top')
        % The degenerate zero of M on a long Jordan chain (a run pinned hard,
        % with a time constant per neuron, case taud): rounding splits it by
        % its k-th root, up to 0.44i seen, the real part staying at rounding.
        % A member of that cluster on one side and a value with zero real
        % part on the other (either way round) is the same undefined eigenvalue.
        chain = abs(real(a)) <= ZERO_CLUSTER & abs(real(b)) <= ZERO_CLUSTER & min(abs(a), abs(b)) <= ZERO_CLUSTER & a ~= b;
        at = at | chain;
        note.defective = note.defective + nnz(chain & ~(abs(b) <= NEAR & abs(a - b) <= DEFECTIVE));
    end
    b(at) = a(at);
    new.(f{1}) = b;
    note.defective = note.defective + nnz(at);
end

% Spectra, column by column (and, of M and its nulls, the zero on its Jordan blocks).
[new.cal.ev_M, note] = columns(ref.cal.ev_M, new.cal.ev_M, note);
[new.cal.ev_uniform, note] = columns(ref.cal.ev_uniform, new.cal.ev_uniform, note);
[new.ref.ev_W, note] = columns(ref.ref.ev_W, new.ref.ev_W, note);
[new.structural.K_eig_realized, note] = columns(ref.structural.K_eig_realized, new.structural.K_eig_realized, note);
[new.structural.lambda_O, note] = columns(ref.structural.lambda_O, new.structural.lambda_O, note);
if isequal(size(ref.null), size(new.null))
    for k = 1:numel(ref.null)
        for f = {'ev_M', 'ev_null', 'ev_uniform'}
            [new.null(k).(f{1}), note] = columns(ref.null(k).(f{1}), new.null(k).(f{1}), note);
        end
    end
end
% A dendritic time constant per neuron (ospec_run's rate spectra, the _tau twins): sets as the others.
if isfield(ref.cal, 'ev_M_tau') && isfield(new.cal, 'ev_M_tau')
    [new.cal.ev_M_tau, note] = columns(ref.cal.ev_M_tau, new.cal.ev_M_tau, note);
end
if isfield(ref.ref, 'ev_W_tau') && isfield(new.ref, 'ev_W_tau')
    [new.ref.ev_W_tau, note] = columns(ref.ref.ev_W_tau, new.ref.ev_W_tau, note);
end
if isfield(ref.null, 'ev_null_tau') && isfield(new.null, 'ev_null_tau') && isequal(size(ref.null), size(new.null))
    for k = 1:numel(ref.null)
        for f = {'ev_M_tau', 'ev_null_tau'}
            [new.null(k).(f{1}), note] = columns(ref.null(k).(f{1}), new.null(k).(f{1}), note);
        end
    end
end
if isstruct(ref.dense) && isstruct(new.dense) && isequal(size(ref.dense), size(new.dense))
    for k = 1:numel(ref.dense)
        a = ref.dense(k).lam; b = new.dense(k).lam;
        if ~isequal(size(a), size(b)); continue; end
        order = nearest_order(double(a(:)), double(b(:)));
        b = b(order);
        extent = max(abs(double(a(:))));
        at = near(a, leak, NEAR, ref.tau_d) & near(b, leak, NEAR, ref.tau_d) & abs(double(a) - double(b)) <= DEFECTIVE * extent & a ~= b;
        b(at) = a(at);
        note.defective = note.defective + nnz(at);
        new.dense(k).lam = b;
        % An eigenvalue that stands alone has an eigenvector of its own.
        d = abs(double(a(:)) - double(a(:)).');
        d(1:numel(a) + 1:end) = Inf;
        crowded = min(d, [], 2) <= ALONE * extent;
        for f = {'ov', 'xfrac'}
            if ~isequal(size(new.dense(k).(f{1})), size(b)) || ~isequal(size(ref.dense(k).(f{1})), size(b)); continue; end
            v = new.dense(k).(f{1})(order);
            v(crowded) = ref.dense(k).(f{1})(crowded);
            new.dense(k).(f{1}) = v;
        end
        note.undefined_dense = note.undefined_dense + nnz(crowded);
        note.spectra = note.spectra + 1;
        % A slow mode of one neuron has no dendritic part: its share is rounding, and the overlap, which is
        % the overlap of that part over the root of the share, is rounding over rounding.
        if isequal(size(new.dense(k).ov), size(new.dense(k).xfrac)) && isequal(size(ref.dense(k).ov), size(new.dense(k).ov))
            none = ref.dense(k).xfrac < RESIDUAL & new.dense(k).xfrac < RESIDUAL & ~crowded;
            new.dense(k).ov(none) = ref.dense(k).ov(none);
            note.undefined_dense = note.undefined_dense + nnz(none);
        end
        % The rightmost eigenvalue of M is the degenerate zero: "its" eigenvector is any of them.
        if abs(ref.dense(k).lam1_M) <= ZERO_CLUSTER && abs(new.dense(k).lam1_M) <= ZERO_CLUSTER
            for f = {'ov', 'cont', 'cont_ov', 'cont_xfrac'}
                if isequal(size(new.dense(k).(f{1})), size(ref.dense(k).(f{1}))); new.dense(k).(f{1}) = ref.dense(k).(f{1}); end
            end
            note.undefined_vectors = note.undefined_vectors + 1;
        end
        if isfield(ref.dense, 'mode_lam_M') && isfield(new.dense, 'mode_lam_M') && ...
                abs(ref.dense(k).mode_lam_M) <= ZERO_CLUSTER && abs(new.dense(k).mode_lam_M) <= ZERO_CLUSTER
            for f = {'mode_ov_M', 'mode_cont', 'mode_cont_ov', 'mode_cont_xfrac', 'mode_lam_M_tau'}
                if isfield(ref.dense, f{1}) && isfield(new.dense, f{1}); new.dense(k).(f{1}) = ref.dense(k).(f{1}); end
            end
            note.undefined_vectors = note.undefined_vectors + 1;
        end
    end
end
if isstruct(ref.full) && isstruct(new.full) && isequal(size(ref.full.lam), size(new.full.lam))
    for j = 1:size(ref.full.lam, 2)
        a = ref.full.lam(:, j);
        order = nearest_order(a, new.full.lam(:, j));
        for f = {'lam', 'xfrac', 'pr', 'coh'}
            if isequal(size(new.full.(f{1})), size(ref.full.lam)); new.full.(f{1})(:, j) = new.full.(f{1})(order, j); end
        end
        note.spectra = note.spectra + 1;
        b = new.full.lam(:, j);
        if any(~isfinite(a)) || any(~isfinite(b)); continue; end
        extent = max(abs(a));
        % Eigenvalues on the Jordan blocks at -1/tau_d.
        at = near(a, leak, NEAR, ref.tau_d) & near(b, leak, NEAR, ref.tau_d) & abs(a - b) <= DEFECTIVE * extent & a ~= b;
        new.full.lam(at, j) = a(at);
        note.defective = note.defective + nnz(at);
        % What is read off the eigenvector of an eigenvalue in the cluster at -1/tau_d.
        b = new.full.lam(:, j);
        there = near(a, leak, NEAR, ref.tau_d) & near(b, leak, NEAR, ref.tau_d);
        for f = {'xfrac', 'pr', 'coh'}
            if isequal(size(new.full.(f{1})), size(ref.full.lam)); new.full.(f{1})(there, j) = ref.full.(f{1})(there, j); end
        end
        note.undefined_vectors = note.undefined_vectors + nnz(there);
        % The uniform share of a dendritic part that is rounding (a slow mode of one neuron).
        if isequal(size(new.full.xfrac), size(ref.full.lam)) && isequal(size(new.full.coh), size(ref.full.lam))
            none = ref.full.xfrac(:, j) < RESIDUAL & new.full.xfrac(:, j) < RESIDUAL & ~there;
            new.full.coh(none, j) = ref.full.coh(none, j);
            note.undefined_dense = note.undefined_dense + nnz(none);
        end
        % A tie at the cut: listed on one side only, and level with the last one listed.
        b = new.full.lam(:, j);
        apart = abs(a - b) > DEFECTIVE * extent;
        cut = min(real(a));
        if any(apart) && all(abs(real(a(apart)) - cut) <= TIE * extent) && all(abs(real(b(apart)) - cut) <= TIE * extent)
            for f = {'lam', 'xfrac', 'pr', 'coh'}
                if isequal(size(new.full.(f{1})), size(ref.full.lam)); new.full.(f{1})(apart, j) = ref.full.(f{1})(apart, j); end
            end
            note.ties = note.ties + nnz(apart);
        end
    end
    for f = {'bound', 'abscissa'}
        a = ref.full.(f{1}); b = new.full.(f{1});
        if ~isequal(size(a), size(b)); continue; end
        at = near(a, leak, NEAR, ref.tau_d) & near(b, leak, NEAR, ref.tau_d) & abs(a - b) <= DEFECTIVE * max(abs(a(:))) & a ~= b;
        b(at) = a(at);
        new.full.(f{1}) = b;
        note.defective = note.defective + nnz(at);
    end
end

% Eigenvectors: the phase, and the states where they are not defined.
if isequal(size(ref.V_top), size(new.V_top)) && isequal(size(ref.ev_top), size(new.ev_top))
    [~, at] = ismember(ref.vec_t, ref.t);                 % the kept vectors' places in the series
    for j = 1:size(ref.V_top, 3)
        for q = 1:size(ref.V_top, 2)
            if at(j) > 0 && in_chain(ref.ev_top(q, at(j)), ev_top_as_read(q, at(j)), ZERO_CLUSTER)
                new.V_top(:, q, j) = ref.V_top(:, q, j);
                note.undefined_vectors = note.undefined_vectors + 1;
            else
                new.V_top(:, q, j) = phased(ref.V_top(:, q, j), new.V_top(:, q, j));
                note.vectors = note.vectors + 1;
            end
        end
    end
    if isequal(size(ref.coh), size(new.coh))
        zero = in_chain(ref.ev_top, ev_top_as_read, ZERO_CLUSTER);
        new.coh(zero) = ref.coh(zero);
    end
end
% The followed mode where it has sunk into the degenerate zero.
if isfield(ref.mode, 'lam') && isfield(new.mode, 'lam') && isequal(size(ref.mode.lam), size(new.mode.lam)) && ...
        isequal(size(ref.mode.ov), size(new.mode.ov))
    sunk = in_chain(ref.mode.lam, new.mode.lam, ZERO_CLUSTER);
    new.mode.ov(sunk) = ref.mode.ov(sunk);
    new.mode.lam(sunk) = ref.mode.lam(sunk);        % the zero on a Jordan chain (above)
    % With a time constant per neuron the mode's rate is matched to M's chosen vector, undefined there too.
    if isfield(ref.mode, 'lam_tau') && isfield(new.mode, 'lam_tau') && isequal(size(ref.mode.lam_tau), size(new.mode.lam_tau))
        new.mode.lam_tau(sunk) = ref.mode.lam_tau(sunk);
    end
    note.undefined_vectors = note.undefined_vectors + nnz(sunk);
end
for f = {'r0', 'l0'}
    if isequal(size(ref.ref.(f{1})), size(new.ref.(f{1})))
        v = phased(ref.ref.(f{1}), new.ref.(f{1}));
        if isreal(ref.ref.(f{1})) && max(abs(imag(v))) <= 1e-12 * max(abs(v)); v = real(v); end
        new.ref.(f{1}) = v;
        note.vectors = note.vectors + 1;
    end
end

% Residuals: rounding on both sides.
if isequal(size(ref.res), size(new.res))
    tiny = abs(ref.res) < RESIDUAL & abs(new.res) < RESIDUAL;
    new.res(tiny) = ref.res(tiny);
    note.residuals = note.residuals + nnz(tiny);
end
if isfield(ref.lya, 'orth_defect_max') && isfield(new.lya, 'orth_defect_max') && ...
        abs(ref.lya.orth_defect_max) < RESIDUAL && abs(new.lya.orth_defect_max) < RESIDUAL
    new.lya.orth_defect_max = ref.lya.orth_defect_max;
    note.residuals = note.residuals + 1;
end
end

%% ------------------------------------------------------------------------
function tf = in_chain(a, b, tol)
% Both in the degenerate zero of M: real parts at rounding, and one side's
% modulus too (the other may carry the Jordan chain's split, imaginary).
tf = abs(real(a)) <= tol & abs(real(b)) <= tol & min(abs(a), abs(b)) <= tol;
end

function [b, note] = columns(a, b, note)
% Each column of B in the order of the nearest values of A's column; then
% the entries below 1e-4 on both sides that agree within 1e-6 (the
% degenerate zero on its Jordan blocks) are A's.
if ~isnumeric(a) || ~isnumeric(b) || ~isequal(size(a), size(b)); return; end
for j = 1:size(a, 2)
    order = nearest_order(double(a(:, j)), double(b(:, j)));
    b(:, j) = b(order, j);
    note.spectra = note.spectra + 1;
end
at = abs(a) <= 1e-4 & abs(b) <= 1e-4 & abs(a - b) <= 1e-6 & a ~= b;
b(at) = a(at);
note.defective = note.defective + nnz(at);
end

function order = nearest_order(ref, new)
% order(i): which of NEW goes beside REF(i). The closest pair first, each
% value used once (rust_import_compare's rule for spectra).
n = numel(ref);
order = (1:n)';
if n < 2 || any(~isfinite(ref)) || any(~isfinite(new)); return; end
D = abs(ref - new.');                       % D(i, j): ref i against new j
[~, by] = sort(D(:));
[ri, nj] = ind2sub([n n], by);
used_r = false(n, 1); used_n = false(n, 1);
left = n;
for k = 1:numel(by)
    if used_r(ri(k)) || used_n(nj(k)); continue; end
    order(ri(k)) = nj(k);
    used_r(ri(k)) = true; used_n(nj(k)) = true;
    left = left - 1;
    if left == 0; break; end
end
end

function tf = near(z, leak, how_near, tau_d)
% Within how_near / tau_d of the place of the defective eigenvalues.
tf = abs(double(z) - leak) <= how_near / tau_d;
end

function v = phased(a, v)
% V times the unit complex number that brings it nearest A.
c = double(a(:))' * double(v(:));
if c == 0 || ~isfinite(c); return; end
v = v .* cast(conj(c) / abs(c), 'like', v);
end
