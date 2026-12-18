function plan = rust_plan_read(plan_file)
%RUST_PLAN_READ A stage's plan as data: the JSON file MATLAB and the Rust crate both read.
%
%   plan = rust_plan_read(plan_file)
%
% A plan file states the settings of ONE stage that differ from a run
% mode's (FractionalReservoirRust, plans/tiny/<stage>.json; its
% docs/IMPORTER.md describes the format). The crate lays them over the
% mode's settings (fracres stage <name> --plan <file>); here
% rust_plan_cfg lays the same settings over a bundle's config, so the two
% sides run the same plan from one file.
%
%   plan.format    'fractional_reservoir/plan/v1'
%   plan.stage     the stage's name (an entry of rust_import_stages)
%   plan.name      what the plan is called ('tiny')
%   plan.mode      the run mode the settings are laid over ('' when the
%                  file names none)
%   plan.settings  struct: the stage's knobs by MATLAB's names
%   plan.expect    struct of what the reference maker checks ('stable': the
%                  keys whose lambda_1 must be negative), or an empty struct
%   plan.file      the file read
%   plan.text      its text (what a fixture stores a copy of)
%
% Errors on a file that is not a plan of this format.
%
% See also: rust_plan_cfg, rust_import_stages, make_rust_import_reference

arguments
    plan_file (1,:) char
end
FORMAT = 'fractional_reservoir/plan/v1';
if ~isfile(plan_file)
    error('rust_plan_read:NoFile', 'No plan file %s.', plan_file);
end
text = fileread(plan_file);
try
    raw = jsondecode(text);
catch err
    error('rust_plan_read:NotJson', '%s is not JSON: %s', plan_file, err.message);
end
need = {'format', 'stage', 'name', 'settings'};
if ~isstruct(raw) || ~all(isfield(raw, need))
    error('rust_plan_read:NotAPlan', '%s is not a plan: it needs the fields %s.', plan_file, strjoin(need, ', '));
end
if ~strcmp(raw.format, FORMAT)
    error('rust_plan_read:Format', '%s has format ''%s''; this reader knows ''%s''.', plan_file, char(raw.format), FORMAT);
end
known = [need, {'mode', 'about', 'floors', 'expect'}];
unknown = setdiff(fieldnames(raw), known);
if ~isempty(unknown)
    error('rust_plan_read:UnknownField', '%s has the unknown field(s) %s (a plan has %s).', plan_file, ...
        strjoin(unknown', ', '), strjoin(known, ', '));
end
if ~isstruct(raw.settings) || ~isscalar(raw.settings)
    error('rust_plan_read:Settings', '%s: settings must be an object of knobs.', plan_file);
end
plan = struct('format', FORMAT, 'stage', char(raw.stage), 'name', char(raw.name), 'mode', '', ...
    'settings', raw.settings, 'expect', struct(), 'file', plan_file, 'text', text);
if isfield(raw, 'mode') && ~isempty(raw.mode); plan.mode = char(raw.mode); end
if isfield(raw, 'expect') && isstruct(raw.expect); plan.expect = raw.expect; end
end
