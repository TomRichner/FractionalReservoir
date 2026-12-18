function T = rust_import_psa_tree(folder, only)
%RUST_IMPORT_PSA_TREE What a ParamSpaceAnalysis2 run folder holds, as one struct that rust_import_compare can walk.
%
%   T = rust_import_psa_tree(folder)
%   T = rust_import_psa_tree(folder, only)   only the fields ONLY names
%
%   T.psa                   psa_object.mat: the object as its saveobj
%                           struct (30 fields, the results inline)
%   T.summary               param_space_summary.mat: summary_data
%   T.results_<condition>   <condition>/param_space_results_<condition>.mat:
%                           results
%   T.tau_levels            tau_levels.mat: its four variables
% Each only when the file is there (and named in ONLY, when given): a
% reference keeps some of a folder's files, and the import is read down to
% the same ones.
%
% See also: rust_import_compare, test_rust_import_sweeps,
%           test_rust_import_uncoupled_reference

arguments
    folder (1,:) char
    only cell = {}
end
T = struct();
if isfile(fullfile(folder, 'psa_object.mat')) && wanted('psa', only)
    S = load(fullfile(folder, 'psa_object.mat'));
    T.psa = S.psa.saveobj();
end
if isfile(fullfile(folder, 'param_space_summary.mat')) && wanted('summary', only)
    S = load(fullfile(folder, 'param_space_summary.mat'));
    T.summary = S.summary_data;
end
d = dir(fullfile(folder, '*', 'param_space_results_*.mat'));
for k = 1:numel(d)
    name = regexprep(d(k).name, '^param_space_(results_.*)\.mat$', '$1');
    if ~wanted(name, only); continue; end
    S = load(fullfile(d(k).folder, d(k).name));
    T.(name) = S.results;
end
if isfile(fullfile(folder, 'tau_levels.mat')) && wanted('tau_levels', only)
    T.tau_levels = load(fullfile(folder, 'tau_levels.mat'));
end
end

function tf = wanted(name, only)
tf = isempty(only) || ismember(name, only);
end
