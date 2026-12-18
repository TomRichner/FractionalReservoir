function [new, note] = rust_import_transient_align(stage, ref, new)
%RUST_IMPORT_TRANSIENT_ALIGN An imported stage of the transient group put in MATLAB's order before the leaf-by-leaf comparison.
%
%   [new, note] = rust_import_transient_align(stage, ref, new)
%
%   stage  'eig_heatmap' or 'local_lyapunov_spectra' (what ref and new
%          are: load() of eig_heatmap_data.mat, of local_lyapunov_spectra.mat)
%   ref    MATLAB's file as a struct
%   new    the imported file as a struct
%   new    the same numbers, with what two correct eigenvalue routines
%          return differently made the same as REF's
%   note   counts of what was done, and note.defective_max (printed and
%          held to EIGENVALUE_DEFECTIVE by the tests)
%
% Used by test_rust_import_eig_heatmap and test_rust_import_local_lyapunov
% before rust_import_compare. The rules and numbers are those of the
% crate's own tests of these stages (FractionalReservoirRust,
% tests/regression/support.rs, jacobian_spectra_distance; local_lyapunov.rs,
% eig_heatmap.rs):
%
%   SPECTRA AS SETS, STATE BY STATE. A pooled spectrum (evals_by_cond{i},
%   the states one after another, N each) is reordered state by state so
%   that each eigenvalue is beside the nearest of REF's (the closest pair
%   first, each used once); the Ritz values (ritz_by_cond{i}.values, K x
%   states) column by column. Two spectra that differ still differ after
%   it.
%
%   THE JORDAN BLOCK AT -1/tau_d. A silent neuron's dendritic and slow
%   variables give the full Jacobian the eigenvalue -1/tau_d on Jordan
%   blocks, where a computed eigenvalue moves by up to sqrt(eps) of the
%   spectrum's extent, differently on each side. Of a state's eigenvalues
%   within 1e-4 of the extent of -1/tau_d (CLUSTER_RADIUS), as many on both
%   sides: those that are -1/tau_d exactly on both are paired, then the
%   nearest pairs; a pair further apart than EIGENVALUE (1e-9 of the
%   extent) is such an eigenvalue: it is set to REF's and counted, and the
%   larger distance of the two from -1/tau_d, relative to the extent, is
%   note.defective_max. A different count near -1/tau_d is an error.
%
% Nothing else is touched. No tolerance is set here.
%
% See also: rust_import_compare, rust_import_tol_settings, rust_import_ospec_align

arguments
    stage (1,:) char {mustBeMember(stage, {'eig_heatmap', 'local_lyapunov_spectra'})}
    ref (1,1) struct
    new (1,1) struct
end
note = struct('states', 0, 'ritz', 0, 'defective', 0, 'defective_max', 0);
switch stage
    case 'eig_heatmap'
        % The preset's dendritic time constant (the stage saves none; a per-neuron tau_d is refused by both sides).
        leak = -1 / 0.1;
        [new.evals_by_cond, note] = pooled(ref.evals_by_cond, new.evals_by_cond, ref.J_times_by_cond, leak, note);
        if isequal(size(ref.examples), size(new.examples))
            for e = 1:numel(ref.examples)
                [new.examples(e).evals_by_cond, note] = pooled(ref.examples(e).evals_by_cond, ...
                    new.examples(e).evals_by_cond, ref.examples(e).J_times_by_cond, leak, note);
            end
        end
    case 'local_lyapunov_spectra'
        for i = 1:numel(ref.evals_by_cond)
            leak = -1 / ref.disk_by_cond{i}.tau_d;
            [new.evals_by_cond(i), note] = pooled(ref.evals_by_cond(i), new.evals_by_cond(i), ref.J_times_by_cond(i), leak, note);
            a = ref.ritz_by_cond{i}.values; b = new.ritz_by_cond{i}.values;
            if isequal(size(a), size(b))
                for j = 1:size(a, 2)
                    b(:, j) = b(nearest_order(a(:, j), b(:, j)), j);
                    note.ritz = note.ritz + 1;
                end
                new.ritz_by_cond{i}.values = b;
            end
        end
end
end

%% ------------------------------------------------------------------------
function [b, note] = pooled(a, b, times, leak, note)
% A cell of pooled spectra, one per condition, state by state.
if ~iscell(a) || ~iscell(b) || ~isequal(size(a), size(b)); return; end
for i = 1:numel(a)
    n_s = numel(times{i});
    if ~isequal(size(a{i}), size(b{i})) || n_s == 0 || mod(numel(a{i}), n_s) ~= 0; continue; end
    N = numel(a{i}) / n_s;
    bi = b{i};
    if isreal(bi) && ~isreal(a{i}); bi = complex(bi); end
    for s = 1:n_s
        at = (s - 1) * N + (1:N);
        [bi(at), note] = one_state(a{i}(at), bi(at), leak, note);
        note.states = note.states + 1;
    end
    if ~isreal(bi) && ~any(imag(bi)); bi = real(bi); end
    b{i} = bi;
end
end

function [b, note] = one_state(a, b, leak, note)
% One state's spectrum: as a set, and the eigenvalues on the Jordan block at the leak.
CLUSTER_RADIUS = 1e-4;
EIGENVALUE = 1e-9;
b = b(nearest_order(a, b));
extent = max([abs(a(:)); 1]);
near_a = find(abs(a - leak) <= CLUSTER_RADIUS * extent);
near_b = find(abs(b - leak) <= CLUSTER_RADIUS * extent);
if numel(near_a) ~= numel(near_b)
    error('rust_import_transient_align:Leak', ['%d eigenvalues of the import and %d of MATLAB''s are at -1/tau_d: ' ...
        'not the same spectrum.'], numel(near_b), numel(near_a));
end
if isempty(near_a); return; end
va = a(near_a); vb = b(near_b);
% Exactly the leak on both sides: paired as they are.
ea = find(va == leak); eb = find(vb == leak);
m = min(numel(ea), numel(eb));
pair_a = ea(1:m); pair_b = eb(1:m);
left_a = setdiff(1:numel(va), pair_a); left_b = setdiff(1:numel(vb), pair_b);
% Then the nearest pairs.
while ~isempty(left_a)
    D = abs(va(left_a) - vb(left_b).');
    [~, k] = min(D(:));
    [i, j] = ind2sub(size(D), k);
    pair_a(end + 1) = left_a(i); pair_b(end + 1) = left_b(j); %#ok<AGROW>
    left_a(i) = []; left_b(j) = [];
end
placed = vb;
for k = 1:numel(pair_a)
    x = va(pair_a(k)); y = vb(pair_b(k));
    if abs(x - y) <= EIGENVALUE * extent
        placed(pair_a(k)) = y;
    else
        placed(pair_a(k)) = x;             % on the Jordan block: each side's own error
        note.defective = note.defective + 1;
        note.defective_max = max([note.defective_max, abs(x - leak) / extent, abs(y - leak) / extent]);
    end
end
% The others, as a set among themselves.
far_a = setdiff(1:numel(a), near_a); far_b = setdiff(1:numel(b), near_b);
rest = b(far_b);
out = b;
out(far_a) = rest(nearest_order(a(far_a), rest));
out(near_a) = placed;
b = out;
end

function order = nearest_order(ref, new)
% order(i): which of NEW goes beside REF(i). The closest pair first, each
% value used once (rust_import_compare's rule for spectra).
n = numel(ref);
order = (1:n)';
if n < 2 || any(~isfinite(ref)) || any(~isfinite(new)); return; end
D = abs(ref(:) - new(:).');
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
