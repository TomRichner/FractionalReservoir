function hex = rust_import_sha256(file)
%RUST_IMPORT_SHA256 The SHA-256 of a file's bytes, as lower-case hex.
%
%   hex = rust_import_sha256(file)
%
% What import_rust_run records per HDF5 file and compares on the next call
% to decide whether a stage is imported again. Through Java's
% MessageDigest, as fig_main2_dynamics does.
%
% See also: import_rust_run

arguments
    file (1,:) char
end
fid = fopen(file, 'r');
if fid < 0; error('rust_import_sha256:NoFile', 'Cannot read %s.', file); end
closer = onCleanup(@() fclose(fid));
md = java.security.MessageDigest.getInstance('SHA-256');
while true
    bytes = fread(fid, 2^22, '*uint8');
    if isempty(bytes); break; end
    md.update(typecast(bytes, 'int8'));
end
hex = lower(reshape(dec2hex(typecast(md.digest(), 'uint8'), 2)', 1, []));
end
