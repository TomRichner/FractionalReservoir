function S = h5_tree_read(file, group, opts)
%H5_TREE_READ A group of an HDF5 file written by the Rust crate, as a nested struct in MATLAB's conventions.
%
%   S = h5_tree_read(file)                    the whole file
%   S = h5_tree_read(file, '/examples')       one group
%   S = h5_tree_read(file, group, 'complex', {'(^|/)ev$'}, 'row', {'(^|/)t$'})
%
% The one reader of the Rust importer (import_rust_run): every stage's
% importer starts from what this returns and then only places it (a table,
% a struct array, a file per run). It READS AND RETYPES; it computes
% nothing.
%
%   group      a struct, one field per child group, dataset and attribute
%   dataset    its array with the DIMENSIONS IN THE CRATE'S ORDER. The
%              crate writes C order (row-major), which MATLAB's h5read
%              returns with the dimensions reversed; they are put back, so
%              a dataset the crate describes as [neuron, time] is
%              neuron x time here. A dataset of one dimension is a COLUMN
%              unless its path matches 'row'. float64 is double, float32
%              single; an integer type is double (see 'integers').
%   attribute  a field of its group's struct, beside the datasets: text is
%              a char row; a number is double; several numbers are a
%              column, or a row when the path matches 'row'. An attribute
%              with the name of a child of the same group (the crate's
%              root has both the attribute 'examples', the keys in order,
%              and the group 'examples') is the field <name>_attr.
%   complex    the crate has no complex type: it writes pairs, a dataset
%              of shape [..., 2] or an attribute of two numbers (real,
%              imaginary). A leaf whose path matches 'complex' is returned
%              as complex(re, im) without the last dimension, and as REAL
%              when every imaginary part is zero, which is how MATLAB's
%              arithmetic returns such a result (eig of a matrix whose
%              eigenvalues are all real).
%
% A PATH is the leaf's place below GROUP with '/' between names and no
% leading '/' ('decay/sample/idx'); 'complex', 'row' and 'index' are cells
% of regular expressions matched against it (regexp, 'once').
%
% Name-value options
%   complex   leaves that are pairs (above). Default: none.
%   row       leaves of one dimension returned as rows. Default: none.
%   index     leaves that count from 0 in the crate and from 1 in MATLAB
%             (a neuron's number, a cell type 0 = E): returned plus one.
%             THE ONE CHANGE OF A VALUE the importer makes; it is a change
%             of convention, as the dimension order is, and is named per
%             leaf so that nothing is shifted by accident. Default: none.
%   logical   leaves the crate writes as 0 and 1 that are logical in
%             MATLAB. Default: none.
%   integers  'double' (default): integer datasets and attributes become
%             double, as every number of a MATLAB stage file is (refused
%             above 2^53, where a double no longer holds them); 'keep'
%             leaves their class.
%
% A name that is not a valid MATLAB field name is an error (the crate's
% keys are MATLAB names), as are two children that would share a field.
%
% See also: import_rust_run, rust_import_stages, h5info, h5read

arguments
    file (1,:) char
    group (1,:) char = '/'
    opts.complex cell = {}
    opts.row cell = {}
    opts.index cell = {}
    opts.logical cell = {}
    opts.integers (1,:) char {mustBeMember(opts.integers, {'double', 'keep'})} = 'double'
end
if ~isfile(file)
    error('h5_tree_read:NoFile', 'No HDF5 file %s.', file);
end
if isempty(group) || group(1) ~= '/'; group = ['/' group]; end
info = h5info(file, group);
S = read_group(file, info, '', opts);
end

%% ------------------------------------------------------------------------
function S = read_group(file, info, below, opts)
% below: this group's path below the group asked for ('' for that group).
S = struct();
children = {};
for k = 1:numel(info.Groups)
    name = leaf_name(info.Groups(k).Name);
    S = put(S, name, read_group(file, info.Groups(k), join_path(below, name), opts), info.Name);
    children{end + 1} = name; %#ok<AGROW>
end
for k = 1:numel(info.Datasets)
    d = info.Datasets(k);
    name = d.Name;
    path = join_path(below, name);
    dims = d.Dataspace.Size;
    if isempty(dims)
        v = h5read(file, full_name(info.Name, name));              % a scalar dataspace
    elseif any(dims == 0)
        v = zeros(fliplr(dims));                                    % nothing to read
    else
        v = h5read(file, full_name(info.Name, name));
    end
    if isnumeric(v) && numel(dims) > 1
        v = permute(v, numel(dims):-1:1);                           % back to the crate's order
    end
    S = put(S, name, retype(v, path, opts, numel(dims) <= 1), info.Name);
    children{end + 1} = name; %#ok<AGROW>
end
for k = 1:numel(info.Attributes)
    a = info.Attributes(k);
    name = a.Name;
    path = join_path(below, name);
    v = retype(a.Value, path, opts, true);
    if ismember(name, children); name = [name '_attr']; end %#ok<AGROW>
    S = put(S, name, v, info.Name);
end
end

function v = retype(v, path, opts, one_dimension)
% Text, integers, pairs, rows, indices, logicals: by the leaf's path.
if iscell(v) && isscalar(v); v = v{1}; end
if isstring(v) && isscalar(v); v = char(v); end
if ischar(v); v = reshape(v, 1, []); return; end
if ~isnumeric(v); return; end
if isinteger(v) && strcmp(opts.integers, 'double')
    if any(abs(double(v(:))) > 2^53)
        error('h5_tree_read:Integer', '%s holds an integer above 2^53, which a double does not hold.', path);
    end
    v = double(v);
end
if path_matches(path, opts.complex)
    if one_dimension
        if numel(v) ~= 2
            error('h5_tree_read:Complex', '%s is to be one complex number and has %d values, not 2.', path, numel(v));
        end
        re = v(1); im = v(2);
    else
        sz = size(v);
        if sz(end) ~= 2
            error('h5_tree_read:Complex', '%s is to be complex and its last dimension is %d, not 2.', path, sz(end));
        end
        flat = reshape(v, [], 2);
        shape = [sz(1:end - 1), 1];
        re = reshape(flat(:, 1), shape); im = reshape(flat(:, 2), shape);
    end
    v = complex(re, im);
    if ~any(im(:)); v = re; end                 % as MATLAB's arithmetic returns it
elseif one_dimension
    v = v(:);
end
if isvector(v) && path_matches(path, opts.row); v = reshape(v, 1, []); end
if path_matches(path, opts.index); v = v + 1; end
if path_matches(path, opts.logical)
    if ~all(v(:) == 0 | v(:) == 1)
        error('h5_tree_read:Logical', '%s is to be logical and holds values other than 0 and 1.', path);
    end
    v = logical(v);
end
end

function tf = path_matches(path, patterns)
tf = false;
for k = 1:numel(patterns)
    if ~isempty(regexp(path, patterns{k}, 'once')); tf = true; return; end
end
end

function S = put(S, name, value, where)
if ~isvarname(name)
    error('h5_tree_read:Name', '''%s'' in %s is not a valid MATLAB field name.', name, where);
end
if isfield(S, name)
    error('h5_tree_read:Twice', 'Two children of %s would be the field ''%s''.', where, name);
end
S.(name) = value;
end

function name = leaf_name(full)
parts = strsplit(full, '/');
name = parts{end};
end

function p = join_path(below, name)
if isempty(below); p = name; else; p = [below '/' name]; end
end

function p = full_name(group, name)
if strcmp(group, '/'); p = ['/' name]; else; p = [group '/' name]; end
end
