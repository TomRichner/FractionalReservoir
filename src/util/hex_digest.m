function h = hex_digest(bytes, algorithm)
% HEX_DIGEST Lower-case hexadecimal checksum of a byte array, without Java.
%
%   h = hex_digest(bytes)              MD5
%   h = hex_digest(bytes, algorithm)   'MD5', 'SHA-1' or 'SHA-256'
%
% bytes is uint8 or int8 (any shape, read in column order); anything else
% is an error, so the caller says how an array becomes bytes (typecast,
% getByteStreamFromArray, fread ...'*uint8'). An empty input gives the
% algorithm's checksum of zero bytes.
%
% WHY THIS EXISTS (2026-12-09). The regression digests, a figure's source
% check and a memo key called java.security.MessageDigest. MATLAB on Apple
% silicon ships no Java runtime, so on a machine without one those calls
% stopped the byte-exact regression tiers before any comparison. MD5,
% SHA-1 and SHA-256 are standards: the value does not depend on who
% computes it, so the stored reference digests stay valid.
%
% It uses matlab.internal.crypto.BasicDigester, which is part of MATLAB
% and needs no JVM, but is not a documented interface. If a release
% removes or changes it, this function falls back to Java where a JVM is
% running, and otherwise errors with the reason. test_hex_digest checks
% the standard test vectors on whichever path is taken, and the two
% paths against each other where both exist.
%
% See also: canonical_path, regression_digest

if nargin < 2, algorithm = 'MD5'; end
if ~(isa(bytes, 'uint8') || isa(bytes, 'int8'))
    error('hex_digest:NotBytes', 'hex_digest needs uint8 or int8, got %s.', class(bytes));
end
bytes = typecast(bytes(:), 'uint8');
switch upper(strrep(char(algorithm), '-', ''))
    case 'MD5',    native = 'DeprecatedMD5';  java_name = 'MD5';
    case 'SHA1',   native = 'DeprecatedSHA1'; java_name = 'SHA-1';
    case 'SHA256', native = 'SHA256';         java_name = 'SHA-256';
    otherwise
        error('hex_digest:Algorithm', 'Unknown algorithm ''%s''; use MD5, SHA-1 or SHA-256.', char(algorithm));
end
try
    d = matlab.internal.crypto.BasicDigester(native);
    raw = d.computeDigest(bytes);
catch native_err
    if usejava('jvm')
        md = java.security.MessageDigest.getInstance(java_name);
        md.update(bytes);
        raw = typecast(md.digest(), 'uint8');
    else
        error('hex_digest:NoDigester', ...
            ['No way to compute %s here: matlab.internal.crypto.BasicDigester failed (%s) ' ...
             'and this MATLAB has no Java runtime.'], java_name, native_err.message);
    end
end
h = lower(sprintf('%02x', raw));
end
