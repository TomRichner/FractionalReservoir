% TEST_HEX_DIGEST The checksum and canonical-path helpers that replaced Java.
%
% hex_digest and canonical_path stand in for java.security.MessageDigest and
% java.io.File.getCanonicalPath (2026-12-09), so that the regression digests,
% a figure's source check and a memo key run on a MATLAB without a Java
% runtime (Apple silicon ships none). The stored regression references are
% MD5 values, so hex_digest has to give the standard's value exactly:
%
%   - the published test vectors of MD5, SHA-1 and SHA-256;
%   - where this MATLAB has a JVM, the same value as Java for arrays of
%     several classes and sizes, and the same canonical path;
%   - without a JVM those two comparisons are reported as skipped, and the
%     test vectors alone decide.
%
% Prints PASS/FAIL per check and a final banner. Assumes setup_paths has run.
%
% See also: hex_digest, canonical_path, regression_digest

all_passed = true;
fprintf('\n=== test_hex_digest ===\n');
have_java = usejava('jvm');
fprintf('Java runtime in this MATLAB: %d\n', have_java);

%% ------------------------------------------------------------------------
fprintf('\n-- published test vectors --\n');
abc = uint8('abc');
long = uint8('abcdbcdecdefdefgefghfghighijhijkijkljklmklmnlmnomnopnopq');
vec = {
    'MD5',     uint8([]), 'd41d8cd98f00b204e9800998ecf8427e'
    'MD5',     abc,       '900150983cd24fb0d6963f7d28e17f72'
    'MD5',     long,      '8215ef0796a20bcaaae116d3876c664a'
    'SHA-1',   uint8([]), 'da39a3ee5e6b4b0d3255bfef95601890afd80709'
    'SHA-1',   abc,       'a9993e364706816aba3e25717850c26c9cd0d89d'
    'SHA-1',   long,      '84983e441c3bd26ebaae4aa1f95129e5e54670f1'
    'SHA-256', uint8([]), 'e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855'
    'SHA-256', abc,       'ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad'
    'SHA-256', long,      '248d6a61d20638b8e5c026930c3e6039a33ce45964ff2167f6ecedd419db06c1'
    };
for k = 1:size(vec, 1)
    all_passed = check(sprintf('%s of %d bytes', vec{k, 1}, numel(vec{k, 2})), ...
        strcmp(hex_digest(vec{k, 2}, vec{k, 1}), vec{k, 3})) && all_passed;
end
all_passed = check('MD5 is the default', strcmp(hex_digest(abc), vec{2, 3})) && all_passed;
all_passed = check('the algorithm name is case- and hyphen-insensitive', ...
    strcmp(hex_digest(abc, 'sha256'), vec{8, 3}) && strcmp(hex_digest(abc, 'Sha-1'), vec{5, 3})) && all_passed;
all_passed = check('int8 and uint8 with the same bits agree', ...
    strcmp(hex_digest(typecast(uint8(200:255), 'int8')), hex_digest(uint8(200:255)))) && all_passed;
all_passed = check('shape does not matter, order does', ...
    strcmp(hex_digest(reshape(uint8(1:12), 3, 4)), hex_digest(uint8(1:12))) && ...
    ~strcmp(hex_digest(uint8(1:12)), hex_digest(uint8(12:-1:1)))) && all_passed;
all_passed = check('a non-byte input is refused', throws_id(@() hex_digest([1 2 3]), 'hex_digest:NotBytes')) && all_passed;
all_passed = check('an unknown algorithm is refused', throws_id(@() hex_digest(abc, 'CRC32'), 'hex_digest:Algorithm')) && all_passed;

%% ------------------------------------------------------------------------
fprintf('\n-- the same value as Java (the stored references were made with it) --\n');
if have_java
    s = rng; rng(20261209, 'twister'); cleanup = onCleanup(@() rng(s));
    cases = {rand(1, 1), rand(1000, 7), single(rand(33, 5)), int32(randi(1e6, 50, 3)), ...
        uint8(randi([0 255], 1, 4097)), rand(2e6, 1), [NaN -0 0 Inf -Inf], true(3)};
    names = {'MD5', 'SHA-1', 'SHA-256'};
    same = true;
    for k = 1:numel(cases)
        x = cases{k};
        if islogical(x); x = uint8(x); end
        bytes = typecast(x(:), 'uint8');
        for a = 1:numel(names)
            md = java.security.MessageDigest.getInstance(names{a});
            md.update(bytes);
            want = sprintf('%02x', typecast(md.digest(), 'uint8'));
            same = same && strcmp(hex_digest(bytes, names{a}), want);
        end
    end
    all_passed = check(sprintf('%d arrays x 3 algorithms equal Java''s', numel(cases)), same) && all_passed;
    clear cleanup
else
    fprintf('  SKIPPED  no Java runtime here; the test vectors above decide\n');
end

%% ------------------------------------------------------------------------
fprintf('\n-- canonical_path --\n');
base = tempname; mkdir(base); tidy = onCleanup(@() rmdir(base, 's'));
real_dir = fullfile(base, 'real', 'inner'); mkdir(real_dir);
f = fullfile(real_dir, 'file.txt'); fid = fopen(f, 'w'); fwrite(fid, 'x'); fclose(fid);
c = canonical_path(real_dir);
all_passed = check('an existing folder comes back absolute, without a trailing separator', ...
    isfolder(c) && c(end) ~= filesep && strcmp(c, canonical_path([real_dir filesep]))) && all_passed;
all_passed = check('''..'' and ''.'' are resolved', ...
    strcmp(canonical_path(fullfile(real_dir, '..', 'inner', '.')), c)) && all_passed;
here = pwd; cd(real_dir); rel = canonical_path('.'); cd(here);
all_passed = check('a relative path is resolved against the current folder', strcmp(rel, c)) && all_passed;
all_passed = check('a file is resolved too', strcmp(canonical_path(f), fullfile(c, 'file.txt'))) && all_passed;
all_passed = check('a missing path is refused', ...
    throws_id(@() canonical_path(fullfile(base, 'nothing_here')), 'canonical_path:NotFound')) && all_passed;
if isunix
    link = fullfile(base, 'link');
    [st, ~] = system(sprintf('ln -s "%s" "%s"', real_dir, link));
    all_passed = check('a symbolic link is resolved to its target', ...
        st == 0 && strcmp(canonical_path(link), c)) && all_passed;
    all_passed = check('through a link, a file has one spelling', ...
        strcmp(canonical_path(fullfile(link, 'file.txt')), fullfile(c, 'file.txt'))) && all_passed;
end
if have_java
    probes = {real_dir, [real_dir filesep], fullfile(real_dir, '..', 'inner'), f, tempdir};
    if isunix; probes{end + 1} = fullfile(base, 'link'); end
    same = true;
    for k = 1:numel(probes)
        same = same && strcmp(canonical_path(probes{k}), char(java.io.File(probes{k}).getCanonicalPath()));
    end
    all_passed = check(sprintf('%d paths equal Java''s getCanonicalPath', numel(probes)), same) && all_passed;
else
    fprintf('  SKIPPED  no Java runtime here; not compared with getCanonicalPath\n');
end
clear tidy

%% ------------------------------------------------------------------------
fprintf('\n');
if all_passed
    fprintf('test_hex_digest: ALL TESTS PASSED\n');
else
    fprintf(2, 'test_hex_digest: FAILURES ABOVE\n');
end

%% ------------------------------------------------------------------------
function passed = check(name, condition)
if condition
    fprintf('  PASS  %s\n', name);
    passed = true;
else
    fprintf(2, '  FAIL  %s\n', name);
    passed = false;
end
end

function tf = throws_id(fn, id)
try
    fn();
    tf = false;
catch err
    tf = strcmp(err.identifier, id);
end
end
