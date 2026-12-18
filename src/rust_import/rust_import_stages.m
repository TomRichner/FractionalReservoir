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
% The memory stages (Figure 6, S9). memory_capacity's file name carries a
% time and a trial count (MATLAB's figure finds it by pattern).
S(end + 1) = struct('name', 'memory_capacity', ...
    'h5', {{'memory_capacity/memory_capacity.h5'}}, ...
    'import', @rust_import_memory_capacity, ...
    'writes', {{'memory_capacity/MC_*_results.mat'}}, ...
    'plan_cfg', @rust_plan_cfg_memory_capacity);
S(end + 1) = struct('name', 'mc_example', ...
    'h5', {{'mc_example/mc_example.h5'}}, ...
    'import', @rust_import_mc_example, ...
    'writes', {{'mc_example/mc_example_data.mat'}}, ...
    'plan_cfg', @rust_plan_cfg_mc_example);
S(end + 1) = struct('name', 'mc_gain_sweep', ...
    'h5', {{'mc_gain_sweep/selfcoupling.h5', 'mc_gain_sweep/noise1d_wiener.h5'}}, ...
    'import', @rust_import_mc_gain_sweep, ...
    'writes', {{'mc_gain_sweep_selfcoupling/mc_gain_sweep/mc_gain_sweep_results.mat', ...
        'mc_gain_sweep_noise1d_wiener/mc_gain_sweep/mc_gain_sweep_results.mat'}}, ...
    'plan_cfg', @rust_plan_cfg_mc_gain_sweep);

if nargin > 0
    at = strcmp({S.name}, name);
    if ~any(at)
        error('rust_import_stages:Unknown', 'No importer for the stage ''%s''; the registry has %s.', name, ...
            strjoin({S.name}, ', '));
    end
    S = S(at);
end
end
