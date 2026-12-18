function out = rust_import_ospec_compare(ref_dir, new_dir, files, opts)
%RUST_IMPORT_OSPEC_COMPARE The run files of an imported outlier stage against MATLAB's own, every leaf.
%
%   out = rust_import_ospec_compare(ref_dir, new_dir, files)
%
%   ref_dir   the folder MATLAB's stage wrote (the fixture's
%             matlab/outlier_spectra or matlab/outlier_structures)
%   new_dir   the same folder of an imported run
%   files     the run files to compare (the index's file column)
%   out       .ok          every leaf of every run passes or is excluded
%             .n_compared  leaves compared;  .n_excluded
%             .n_stable, .n_other   runs MATLAB found to contract, and not
%             .worst       struct: per class the worst relative difference
%             .note        what rust_import_ospec_align did, summed
%             .failed      {file, key, detail} of every failure
%
% Shared by test_rust_import_outlier_spectra and
% test_rust_import_outlier_structures. Per run: both files' R; the import's
% put in MATLAB's order and phase (rust_import_ospec_align); then
% rust_import_compare under the rows 'outlier_run_stable' when MATLAB's
% lambda_1 of the run is negative and 'outlier_run_chaotic' otherwise
% (rust_import_tol_settings). Prints one summary; the per-run tables only
% with 'verbose', true.
%
% See also: rust_import_ospec_align, rust_import_compare, rust_import_tol_settings

arguments
    ref_dir (1,:) char
    new_dir (1,:) char
    files cell
    opts.verbose (1,1) logical = false
end
out = struct('ok', true, 'n_compared', 0, 'n_excluded', 0, 'n_stable', 0, 'n_other', 0, 'worst', struct(), ...
    'note', struct('spectra', 0, 'vectors', 0, 'undefined_vectors', 0, 'defective', 0, 'undefined_dense', 0, 'ties', 0, ...
    'residuals', 0), 'failed', {cell(0, 3)});
for k = 1:numel(files)
    a = load(fullfile(ref_dir, files{k}), 'R');
    assert(isfile(fullfile(new_dir, files{k})), 'rust_import_ospec_compare:NoFile', 'The import has no %s.', files{k});
    b = load(fullfile(new_dir, files{k}), 'R');
    [b.R, note] = rust_import_ospec_align(a.R, b.R);
    for f = fieldnames(note)'; out.note.(f{1}) = out.note.(f{1}) + note.(f{1}); end
    stable = isfield(a.R.lya, 'LLE') && a.R.lya.LLE < 0;
    rows = 'outlier_run_chaotic';
    if stable; rows = 'outlier_run_stable'; out.n_stable = out.n_stable + 1; else; out.n_other = out.n_other + 1; end
    [ok, leaves] = rust_import_compare(rows, a, b, 'verbose', opts.verbose);
    out.ok = out.ok && ok;
    excluded = strcmp(leaves.status, 'excluded');
    out.n_compared = out.n_compared + nnz(~excluded);
    out.n_excluded = out.n_excluded + nnz(excluded);
    L = leaves(~excluded, :);
    for j = 1:height(L)
        c = L.class{j};
        if ~isfield(out.worst, c); out.worst.(c) = 0; end
        if isfinite(L.max_rel(j)); out.worst.(c) = max(out.worst.(c), L.max_rel(j)); end
    end
    bad = leaves(ismember(leaves.status, {'FAIL', 'missing'}), :);
    for j = 1:height(bad)
        out.failed(end + 1, :) = {files{k}, bad.key{j}, bad.detail{j}};
    end
end
P = rust_import_tol_settings();
fprintf('  %d run files (%d contracting, %d not): %d leaves compared, %d excluded\n', numel(files), out.n_stable, ...
    out.n_other, out.n_compared, out.n_excluded);
names = fieldnames(out.worst);
for k = 1:numel(names)
    tol = 0;
    if isfield(P.class, names{k}); tol = P.class.(names{k}); end
    fprintf('    %-16s worst relative difference %.1e  (allowed %.0e)\n', names{k}, out.worst.(names{k}), tol);
end
fprintf(['    aligned first (rust_import_ospec_align): %d spectra put in MATLAB''s order, %d eigenvectors in MATLAB''s ' ...
    'phase;\n    not defined and not compared: %d eigenvectors of the degenerate zero, %d eigenvalues on Jordan blocks ' ...
    'within 1e-6, %d overlaps and shares of repeated eigenvalues of the full Jacobian, %d eigenvalues tied at the cut ' ...
    'of the k rightmost, %d residuals below 1e-12 on both sides\n'], out.note.spectra, out.note.vectors, ...
    out.note.undefined_vectors, out.note.defective, out.note.undefined_dense, out.note.ties, out.note.residuals);
for k = 1:min(size(out.failed, 1), 40)
    fprintf('    FAIL %s: %s\n         %s\n', out.failed{k, :});
end
if size(out.failed, 1) > 40; fprintf('    ... and %d more\n', size(out.failed, 1) - 40); end
end
