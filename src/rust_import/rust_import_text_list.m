function list = rust_import_text_list(v)
%RUST_IMPORT_TEXT_LIST An attribute of the crate that is a list of texts, as a 1 x m cell of char rows.
%
%   list = rust_import_text_list(v)
%
% The crate writes a list of texts as an array of variable-length strings,
% which MATLAB reads as a cell; a list of ONE text reads as a char row; and
% an EMPTY list is written as the text '[]' (the crate's src/h5.rs: HDF5
% has no empty array of strings there). All three become a row cell here:
% {'a', 'b'}, {'a'}, cell(1, 0). A reshaping; nothing is computed.
%
% See also: h5_group_attrs, h5_tree_read

if ischar(v) || (isstring(v) && isscalar(v))
    v = char(v);
    if strcmp(v, '[]'); list = cell(1, 0); else; list = {reshape(v, 1, [])}; end
elseif isnumeric(v) && isempty(v)
    list = cell(1, 0);
else
    list = reshape(cellfun(@(c) reshape(char(c), 1, []), cellstr(v), 'UniformOutput', false), 1, []);
end
end
