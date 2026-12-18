function s = rust_plan_memory_knobs(s)
%RUST_PLAN_MEMORY_KNOBS The memory stages' plan settings with MATLAB's types: model_args as a name-value row cell.
%
%   s = rust_plan_memory_knobs(settings)
%
% jsondecode gives an array of names and values as a cell (mixed types),
% a column of numbers when every entry is one; model_args is a row cell of
% name-value pairs, as run_mc_gain_sweep takes it, with its numbers
% double. Every other field is left as jsondecode gives it.
%
% See also: rust_plan_cfg_memory_capacity, rust_plan_cfg_mc_example, rust_plan_cfg_mc_gain_sweep

if isfield(s, 'model_args')
    v = s.model_args;
    if isnumeric(v) || islogical(v); v = num2cell(v); end
    v = reshape(v, 1, []);
    for k = 2:2:numel(v)
        if isnumeric(v{k}); v{k} = double(v{k}); end
    end
    s.model_args = v;
end
end
