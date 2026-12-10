function p = canonical_path(p)
% CANONICAL_PATH The absolute path of an existing file or folder, with
% symbolic links and '.' and '..' resolved and no trailing separator.
%
%   p = canonical_path(p)
%
% What java.io.File(p).getCanonicalPath() gave, without Java (2026-12-09;
% see hex_digest for why). On macOS tempdir is under /var, a link to
% /private/var: both spellings of a run folder must give the same text,
% because the regression digest records paths relative to it.
%
% A folder is resolved by going there and asking where that is (cd, pwd),
% which the operating system answers with links resolved, the last
% component included; the current folder is put back. fileattrib's 'Name'
% was tried first and leaves a link that is the LAST component as it is.
% A file is its folder, resolved, plus its own name: a link that is itself
% a file is not followed (Java did follow it; no caller here passes one).
% A path that does not exist is an error: Java would have returned a
% guess, and no caller here wants one.
%
% See also: hex_digest, regression_digest

p = char(p);
if isfolder(p)
    here = pwd;
    back = onCleanup(@() cd(here));
    cd(p);
    p = pwd;
    clear back
elseif isfile(p)
    [folder, name, ext] = fileparts(p);
    if isempty(folder); folder = '.'; end
    p = fullfile(canonical_path(folder), [name ext]);
else
    error('canonical_path:NotFound', 'canonical_path: no such file or folder: %s', p);
end
if numel(p) > 1 && any(p(end) == '/\') && ~(ispc && numel(p) == 3)
    p = p(1:end-1);
end
end
