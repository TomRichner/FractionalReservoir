%% test_h5_tree_read.m
% h5_tree_read, the one reader of the Rust importer, on a file written
% here with h5create / h5write / h5writeatt in the layout the crate writes
% (C order: a dataset the crate calls [rows, cols] is written from MATLAB
% as the cols x rows transpose).
%
% Checks:
%   1. groups nest as structs; a dataset comes back in the crate's
%      dimension order (2-D and 3-D); a dataset of one dimension is a
%      column, or a row when named; float32 stays single; integers become
%      double;
%   2. attributes are fields: text a char row, numbers double, several a
%      column (a row when named); an attribute named as a child group is
%      <name>_attr;
%   3. pairs become complex without the last dimension (dataset [n, 2],
%      attribute of two), and real when every imaginary part is zero;
%   4. 'index' adds one, 'logical' retypes 0 and 1 and refuses anything
%      else; a group can be read alone, with paths relative to it;
%   5. errors: no file; a pair leaf whose last dimension is not 2.
%
% Asserts; prints one PASS line. Under a second. Assumes setup_paths has run.
%
% See also: h5_tree_read, import_rust_run

work = tempname; mkdir(work);
cleanup = onCleanup(@() rmdir(work, 's'));
f = fullfile(work, 't.h5');

A = reshape(1:6, 2, 3);                      % the crate's [2, 3]: rows 1 3 5 / 2 4 6
B = reshape(1:24, 2, 3, 4);                  % the crate's [2, 3, 4]
put(f, '/net/a/W', A);
put(f, '/net/a/cube', B);
put(f, '/net/a/t', (0:0.5:2)');
put(f, '/net/a/idx', [0 3 7]');
put(f, '/net/a/flag', [1 0 1]');
put(f, '/net/a/ev', [1 2; 3 -4; 5 0]);       % [3, 2]: 1+2i, 3-4i, 5
put(f, '/net/a/ev_real', [1 0; 3 0]);
h5create(f, '/net/a/single', 3, 'Datatype', 'single'); h5write(f, '/net/a/single', single([1 2 3]'));
h5create(f, '/net/a/count', 2, 'Datatype', 'int64'); h5write(f, '/net/a/count', int64([4 5]'));
h5writeatt(f, '/net/a', 'key', 'a');
h5writeatt(f, '/net/a', 'seed', int64([7 8]));
h5writeatt(f, '/net/a', 'rightmost', [1.5 -2]);
h5writeatt(f, '/net/a', 'lle', -0.25);
h5writeatt(f, '/', 'net', 'a,b');            % an attribute named as the group beside it
h5writeatt(f, '/', 'T', 4);

S = h5_tree_read(f, '/', 'complex', {'/(ev|ev_real|rightmost)$'}, 'row', {'/t$', '/seed$'}, 'index', {'/idx$'}, ...
    'logical', {'/flag$'});
a = S.net.a;
% 1
assert(isequal(a.W, A) && isequal(a.cube, B), 'datasets in the crate''s dimension order');
assert(isequal(a.t, 0:0.5:2) && isrow(a.t), 'a named leaf of one dimension is a row');
assert(iscolumn(a.single) && isa(a.single, 'single') && isequal(a.count, [4; 5]) && isa(a.count, 'double'), ...
    'float32 stays single, integers become double, columns by default');
% 2
assert(strcmp(a.key, 'a') && isequal(a.seed, [7 8]) && isa(a.seed, 'double') && a.lle == -0.25, 'attributes as fields');
assert(strcmp(S.net_attr, 'a,b') && isstruct(S.net) && S.T == 4, 'an attribute named as a child is <name>_attr');
% 3
assert(isequal(a.ev, [1 + 2i; 3 - 4i; 5]) && iscolumn(a.ev) && ~isreal(a.ev), 'pairs are complex');
assert(isequal(a.ev_real, [1; 3]) && isreal(a.ev_real), 'real when every imaginary part is zero');
assert(a.rightmost == 1.5 - 2i, 'an attribute of two is one complex number');
% 4
assert(isequal(a.idx, [1; 4; 8]), 'an index counts from 1');
assert(islogical(a.flag) && isequal(a.flag, [true; false; true]), 'a logical leaf');
G = h5_tree_read(f, '/net/a', 'row', {'^t$'});
assert(isrow(G.t) && isequal(size(G.ev), [3 2]) && isequal(G.idx, [0; 3; 7]), 'a group alone: paths below it, nothing retyped unasked');
% 5
assert(threw(@() h5_tree_read(fullfile(work, 'none.h5')), 'h5_tree_read:NoFile'), 'no file');
assert(threw(@() h5_tree_read(f, '/', 'complex', {'/W$'}), 'h5_tree_read:Complex'), 'a pair leaf of another shape');
assert(threw(@() h5_tree_read(f, '/', 'logical', {'/idx$'}), 'h5_tree_read:Logical'), 'a logical leaf with other values');

fprintf('PASS test_h5_tree_read: dimension order, attributes, pairs, indices and logicals\n');

function put(file, path, crate_array)
% Write an array as the crate would: its dimensions in C order, which from
% MATLAB is the array with its dimensions reversed.
M = permute(crate_array, ndims(crate_array):-1:1);
if iscolumn(crate_array); M = crate_array; end
sz = size(M);
if iscolumn(M); sz = numel(M); end
h5create(file, path, sz);
h5write(file, path, M);
end

function tf = threw(fn, id)
tf = false;
try
    fn();
catch err
    tf = strcmp(err.identifier, id);
end
end
