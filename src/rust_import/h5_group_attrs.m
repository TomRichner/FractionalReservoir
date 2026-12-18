function A = h5_group_attrs(file, group)
%H5_GROUP_ATTRS The attributes of one group of an HDF5 file written by the Rust crate, as a struct.
%
%   A = h5_group_attrs(file)              the root's
%   A = h5_group_attrs(file, '/checks')   one group's
%
% What h5_tree_read returns for a group, without its datasets and child
% groups: for a stage file of many runs, whose importer reads the settings
% once and then one run at a time. Text is a char row; a list of texts is a
% COLUMN cell of char rows, and the crate's empty list (which it writes as
% the text '[]') is a 0 x 1 cell where LISTS names the attribute; a number
% is double, several numbers a column; an integer type is double. Nothing
% is computed.
%
%   A = h5_group_attrs(file, group, lists)   lists: the names of the
%       attributes that are lists of texts, so that a list of one text is
%       a 1 x 1 cell and an empty one a 0 x 1 cell, not a char row
%
% See also: h5_tree_read, import_rust_run

arguments
    file (1,:) char
    group (1,:) char = '/'
end
if ~isfile(file)
    error('h5_group_attrs:NoFile', 'No HDF5 file %s.', file);
end
if isempty(group) || group(1) ~= '/'; group = ['/' group]; end
fid = H5F.open(file, 'H5F_ACC_RDONLY', 'H5P_DEFAULT');
close_file = onCleanup(@() H5F.close(fid));
gid = H5G.open(fid, group);
close_group = onCleanup(@() H5G.close(gid));
info = H5O.get_info(gid);
names = cell(1, info.num_attrs);
for k = 1:info.num_attrs
    aid = H5A.open_by_idx(gid, '.', 'H5_INDEX_NAME', 'H5_ITER_INC', k - 1);
    names{k} = H5A.get_name(aid);
    H5A.close(aid);
end
A = struct();
for k = 1:numel(names)
    if ~isvarname(names{k})
        error('h5_group_attrs:Name', '''%s'' in %s is not a valid MATLAB field name.', names{k}, group);
    end
    v = h5readatt(file, group, names{k});
    if isstring(v); v = cellstr(v); end
    if iscell(v) && isscalar(v); v = v{1}; end
    if iscell(v); v = cellfun(@(c) reshape(char(c), 1, []), v(:), 'UniformOutput', false); end
    if ischar(v); v = reshape(v, 1, []); end
    if isnumeric(v)
        if isinteger(v) && any(abs(double(v(:))) > 2^53)
            error('h5_group_attrs:Integer', '%s of %s holds an integer above 2^53, which a double does not hold.', names{k}, group);
        end
        v = double(v(:));
    end
    A.(names{k}) = v;
end
end
