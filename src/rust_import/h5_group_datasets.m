function D = h5_group_datasets(file, group)
%H5_GROUP_DATASETS The datasets of ONE group of an HDF5 file written by the Rust crate, as a struct, without its child groups.
%
%   D = h5_group_datasets(file, '/runs/reference_sfa1_std1_s7-8')
%
% What h5_tree_read returns for the group's own datasets: the array with
% the DIMENSIONS IN THE CRATE'S ORDER (the crate writes C order, which
% h5read returns reversed; they are put back), a dataset of one dimension
% as a COLUMN, of no element as zeros of its shape, float32 as single and
% everything else as double. Child groups are not entered: h5_tree_read
% makes a field of every child, and some of the crate's are numbered
% ('checks/0', 'single/2'), which no field can be called. The attributes
% of the group are h5_group_attrs's. Nothing is computed.
%
% See also: h5_tree_read, h5_group_attrs, import_rust_run

arguments
    file (1,:) char
    group (1,:) char
end
if ~isfile(file)
    error('h5_group_datasets:NoFile', 'No HDF5 file %s.', file);
end
if isempty(group) || group(1) ~= '/'; group = ['/' group]; end
info = h5info(file, group);
D = struct();
for k = 1:numel(info.Datasets)
    d = info.Datasets(k);
    if ~isvarname(d.Name)
        error('h5_group_datasets:Name', '''%s'' in %s is not a valid MATLAB field name.', d.Name, group);
    end
    dims = d.Dataspace.Size;
    path = [group '/' d.Name];
    if strcmp(group, '/'); path = ['/' d.Name]; end
    if ~isempty(dims) && any(dims == 0)
        v = zeros(fliplr(dims));
    else
        v = h5read(file, path);
    end
    if isnumeric(v) && numel(dims) > 1; v = permute(v, numel(dims):-1:1); end
    if isnumeric(v) && numel(dims) <= 1; v = v(:); end
    if isinteger(v); v = double(v); end
    D.(d.Name) = v;
end
end
