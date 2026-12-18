function S = rust_import_stages(name)
%RUST_IMPORT_STAGES The registry of the Rust importer: one entry per stage of the crate that MATLAB reads.
%
%   S = rust_import_stages()        every entry, in the order they are imported
%   S = rust_import_stages(name)    one entry; errors on an unknown name
%
% THE ONE LIST. import_rust_run, rust_plan_cfg and the tests read it, so a
% stage is added by adding its entry here and the functions it names:
%
%   name      the crate's name for the stage (bundle::STAGES, the entry of
%             bundle.json)
%   h5        the crate's file(s), relative to the run folder: what the
%             importer reads and whose SHA-256 it records
%   import    files = f(run_dir, h5_files): reads the crate's files and
%             writes MATLAB's, in MATLAB's folders; returns what it wrote,
%             relative to the run folder. It COMPUTES NOTHING (see
%             import_rust_run)
%   writes    the files it always writes, relative to the run folder: what
%             the refusal of a folder that already holds MATLAB's output
%             looks for
%   plan_cfg  cfg = f(cfg, settings): a plan's settings as the knobs of
%             MATLAB's stage (rust_plan_cfg); [] for a stage without a plan
%
% The order is the order of import: a stage whose importer reads what
% another's wrote comes after it.
%
% See also: import_rust_run, rust_plan_cfg, h5_tree_read

S = struct('name', {}, 'h5', {}, 'import', {}, 'writes', {}, 'plan_cfg', {});
S(end + 1) = struct('name', 'concept_examples', ...
    'h5', {{'concept_examples/concept_examples.h5'}}, ...
    'import', @rust_import_concept_examples, ...
    'writes', {{'concept_examples/concept_examples.mat'}}, ...
    'plan_cfg', @rust_plan_cfg_concept_examples);
% The sweeps: a folder per ParamSpaceAnalysis2 run, dated, so 'writes' names
% them by pattern. The tau sweep is not run at 'essential', whose run
% folders this entry therefore does not import yet.
S(end + 1) = struct('name', 'sweeps', ...
    'h5', {{'sweeps/sensitivity.h5', 'sweeps/tau.h5', 'sweeps/param_space.h5'}}, ...
    'import', @rust_import_sweeps, ...
    'writes', {{'1D_sensitivity_*/psa_object.mat', 'tau_sensitivity_*/psa_object.mat', 'param_space_*/psa_object.mat'}}, ...
    'plan_cfg', @rust_plan_cfg_sweeps);
S(end + 1) = struct('name', 'uncoupled_reference', ...
    'h5', {{'uncoupled_reference/uncoupled_reference.h5'}}, ...
    'import', @rust_import_uncoupled_reference, ...
    'writes', {{'uncoupled_reference/uncoupled_reference_data.mat', 'uncoupled_reference/uncoupled_reference_*/psa_object.mat'}}, ...
    'plan_cfg', @rust_plan_cfg_uncoupled_reference);

if nargin > 0
    at = strcmp({S.name}, name);
    if ~any(at)
        error('rust_import_stages:Unknown', 'No importer for the stage ''%s''; the registry has %s.', name, ...
            strjoin({S.name}, ', '));
    end
    S = S(at);
end
end
