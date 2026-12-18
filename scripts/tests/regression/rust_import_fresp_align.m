function [new, note] = rust_import_fresp_align(ref, new)
%RUST_IMPORT_FRESP_ALIGN An imported frequency_response file put in MATLAB's order before the leaf-by-leaf comparison.
%
%   [new, note] = rust_import_fresp_align(ref, new)
%
%   ref    load(...) of the frequency_response_data.mat MATLAB's stage wrote
%   new    the same of what rust_import_frequency_response wrote
%   new    the same numbers, with what has no order, and what is not
%          defined, made the same as REF's
%   note   counts of what was done (printed by the test)
%
% Used by test_rust_import_frequency_response before rust_import_compare.
% The rules are those of the crate's own test of this stage against
% MATLAB's (FractionalReservoirRust, tests/regression/spectral.rs), by the
% same numbers:
%
%   SPECTRA AS SETS. The eigenvalues of the mean part (K_eig per frequency
%   and state, K_inf and K_zero per state, K_struct_eig, K_theory_eig) and
%   a plane's lam are listed by real part, where the two of a conjugate
%   pair fall either way (MATLAB's own order of a pair varies between
%   runs): each column is reordered to the nearest of REF's. plane.K_inf1,
%   the first of K_inf, is then one of a pair: where the import's is the
%   conjugate of REF's it is conjugated (note.conjugated).
%
%   RESIDUALS THAT ARE ZERO AT A ROOT. exact.sigma and exact.eigd are zero
%   where the reduced problem has a root, exact.closed_diff, exact.offdiag
%   and single.max_diff where the closed form is the Schur complement:
%   rounding on both sides, of sizes that depend on the routine. Where both
%   are below ROOT_RESIDUAL (1e-8) the import's is set to REF's and
%   counted (note.residuals); one above it on either side is compared.
%
%   WHAT IS NOT DEFINED. Where a tested eigenvalue z is also an eigenvalue
%   of a neuron's own slow block (exact.dslow <= 1e-6, which is where
%   fresp_exactness says not to judge them), the reduced problem has a
%   pole: sigma and eigd are rounding noise in MATLAB and NaN or noise in
%   the crate. They are set to REF's and counted (note.undefined).
%
% Nothing else is touched. No tolerance is set here.
%
% See also: rust_import_compare, rust_import_tol_settings, rust_import_frequency_response

arguments
    ref (1,1) struct
    new (1,1) struct
end
ROOT_RESIDUAL = 1e-8;
note = struct('spectra', 0, 'conjugated', 0, 'residuals', 0, 'undefined', 0);
if ~isequal(size(ref.runs), size(new.runs)); return; end
for k = 1:numel(ref.runs)
    a = ref.runs(k); b = new.runs(k);
    for f = {'K_eig', 'K_inf', 'K_zero'}
        [b.(f{1}), note] = columns(a.(f{1}), b.(f{1}), note);
    end
    for f = {'K_struct_eig', 'K_theory_eig'}
        [b.structural.(f{1}), note] = columns(a.structural.(f{1}), b.structural.(f{1}), note);
    end
    if isequal(size(a.plane), size(b.plane))
        for q = 1:numel(a.plane)
            [b.plane(q).lam, note] = columns(a.plane(q).lam, b.plane(q).lam, note);
            x = a.plane(q).K_inf1; y = b.plane(q).K_inf1;
            if isscalar(x) && isscalar(y) && abs(conj(y) - x) < abs(y - x)
                b.plane(q).K_inf1 = conj(y);
                note.conjugated = note.conjugated + 1;
            end
        end
    end
    if isequal(size(a.exact), size(b.exact))
        for q = 1:numel(a.exact)
            x = a.exact(q); y = b.exact(q);
            if isequal(size(x.dslow), size(y.dslow))
                pole = x.dslow <= 1e-6;
                for f = {'sigma', 'eigd'}
                    if ~isequal(size(x.(f{1})), size(y.(f{1}))); continue; end
                    y.(f{1})(pole) = x.(f{1})(pole);
                    note.undefined = note.undefined + nnz(pole);
                    [y.(f{1}), note] = residual(x.(f{1}), y.(f{1}), ROOT_RESIDUAL, note);
                end
            end
            for f = {'closed_diff', 'offdiag'}
                [y.(f{1}), note] = residual(x.(f{1}), y.(f{1}), ROOT_RESIDUAL, note);
            end
            b.exact(q) = y;
        end
    end
    if isstruct(a.single) && isstruct(b.single) && isequal(size(a.single), size(b.single))
        for p = 1:numel(a.single)
            [b.single(p).max_diff, note] = residual(a.single(p).max_diff, b.single(p).max_diff, ROOT_RESIDUAL, note);
        end
    end
    new.runs(k) = b;
end
end

%% ------------------------------------------------------------------------
function [b, note] = residual(a, b, limit, note)
% Where both are below the limit, B is A.
if ~isequal(size(a), size(b)); return; end
small = abs(a) < limit & abs(b) < limit & a ~= b;
b(small) = a(small);
note.residuals = note.residuals + nnz(small);
end

function [b, note] = columns(a, b, note)
% Each column (along the first dimension) of B in the order of the nearest
% values of A's column: the closest pair first, each value used once.
if ~isnumeric(a) || ~isnumeric(b) || ~isequal(size(a), size(b)) || isempty(a); return; end
sz = size(a);
a2 = reshape(a, sz(1), []); b2 = reshape(b, sz(1), []);
for j = 1:size(a2, 2)
    x = double(a2(:, j)); y = double(b2(:, j));
    n = numel(x);
    if n < 2 || any(~isfinite(x)) || any(~isfinite(y)); continue; end
    D = abs(x - y.');
    [~, by] = sort(D(:));
    [ri, nj] = ind2sub([n n], by);
    order = (1:n)'; used_r = false(n, 1); used_n = false(n, 1);
    for t = 1:numel(by)
        if used_r(ri(t)) || used_n(nj(t)); continue; end
        order(ri(t)) = nj(t); used_r(ri(t)) = true; used_n(nj(t)) = true;
    end
    b2(:, j) = b2(order, j);
    note.spectra = note.spectra + 1;
end
b = reshape(b2, sz);
end
