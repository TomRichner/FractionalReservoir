%% test_rust_import_run.m
% import_rust_run, the entry point of the Rust importer, on the stored
% copy of the crate's tiny concept_examples run
% (fixtures/rust_import/concept_examples/tiny/rust). What the imported
% stage holds is test_rust_import_concept_examples's; here: what the entry
% point records, skips and refuses.
%
% Checks:
%   1. A folder of one stage file and no bundle.json: the stage is
%      imported; run_manifest.mat has the preset and model class from the
%      stage file, backend 'rust', and no conditions_run; rust_import.json
%      lists the stage with the SHA-256 of its HDF5 file and of what was
%      written; resolve_run_dir accepts the folder for the preset.
%   2. Called again: 'unchanged', and the .mat is not rewritten; with
%      'force': imported again; after the HDF5 file changes (an attribute
%      added): imported again.
%   3. With a bundle.json: run_mode, conditions_run and the crate's commit
%      and plan come from it; a stage it records as failed is not imported
%      and is an error when named.
%   4. Refusals: a folder that already holds the stage's .mat and no
%      record of it (a MATLAB run); a run_manifest.mat that is not this
%      importer's; a stage named whose file is missing; an unknown stage;
%      a folder with nothing to import; no folder.
%
% Asserts; prints one PASS line. A few seconds; no simulation, no pool.
% Assumes setup_paths has run.
%
% See also: import_rust_run, rust_import_stages, test_rust_import_concept_examples

root = fileparts(which('setup_paths'));
stored = fullfile(root, 'scripts', 'tests', 'fixtures', 'rust_import', 'concept_examples', 'tiny', 'rust');
assert(isfolder(stored), 'The fixture %s is missing: make_rust_import_reference makes it.', stored);
work = tempname; mkdir(work);
cleanup = onCleanup(@() rmdir(work, 's'));
quiet = {'verbose', 'near-none'};
MAT = fullfile('concept_examples', 'concept_examples.mat');
H5 = fullfile('concept_examples', 'concept_examples.h5');

%% 1. One stage file, no bundle.json
d = fullfile(work, 'plain'); copyfile(stored, d);
evalc('rep = import_rust_run(d);');
assert(strcmp(rep.stages.status{1}, 'imported') && isfile(fullfile(d, MAT)), 'the stage is imported');
M = load(fullfile(d, 'run_manifest.mat'));
m = M.run_manifest;
cfg = mu7chain_AC_config('fastmedium', '3cond');
assert(strcmp(m.preset_name, cfg.preset_name) && strcmp(m.model_class, 'SRNNCellTypePairs'), 'the manifest names the preset and class');
assert(strcmp(m.backend, 'rust') && ~isfield(m, 'conditions_run') && isempty(m.run_mode), 'no bundle.json: no mode, no conditions');
rec = jsondecode(fileread(fullfile(d, 'rust_import.json')));
assert(strcmp(rec.stages.name, 'concept_examples') && strcmp(rec.stages.status, 'imported'), 'the record lists the stage');
assert(strcmp(rec.stages.h5.sha256, rust_import_sha256(fullfile(d, H5))) && ...
    strcmp(rec.stages.files.sha256, rust_import_sha256(fullfile(d, MAT))), 'with the SHA-256 of what was read and written');
assert(strcmp(rec.manifest.file, 'run_manifest.mat'), 'and the manifest');
lastwarn('');
assert(strcmp(resolve_run_dir('run_dir', d, 'preset_name', cfg.preset_name), d) && isempty(lastwarn), ...
    'resolve_run_dir takes the folder for the preset');

%% 2. Again: unchanged; force; a changed HDF5 file
before = dir(fullfile(d, MAT));
pause(1.1);
rep = import_rust_run(d, quiet{:});
after = dir(fullfile(d, MAT));
assert(strcmp(rep.stages.status{1}, 'unchanged') && after.datenum == before.datenum, 'unchanged: not written again');
rep = import_rust_run(d, quiet{:}, 'force', true);
assert(strcmp(rep.stages.status{1}, 'imported'), 'force imports again');
h5writeatt(fullfile(d, H5), '/', 'touched', 1);
rep = import_rust_run(d, quiet{:});
assert(strcmp(rep.stages.status{1}, 'imported'), 'a changed HDF5 file is imported again');

%% 3. With a bundle.json
d = fullfile(work, 'bundle'); copyfile(stored, d);
bundle = struct('mode', 'fastmedium', 'plan', 'plan:tiny', 'preset_name', cfg.preset_name, 'model_class', 'SRNNCellTypePairs', ...
    'conditions', {{'no_adaptation'; 'sfa1_std1'; 'sfa3_stdc2'}}, 'commit', 'abc123', 'dirty', false, 'version', '0.1.0', ...
    'stages', struct('name', 'concept_examples', 'status', 'ok'));
write_json(fullfile(d, 'bundle.json'), bundle);
import_rust_run(d, quiet{:});
M = load(fullfile(d, 'run_manifest.mat'));
m = M.run_manifest;
assert(strcmp(m.run_mode, 'fastmedium') && isequal(m.conditions_run, {'no_adaptation', 'sfa1_std1', 'sfa3_stdc2'}), ...
    'mode and conditions from bundle.json');
assert(strcmp(m.rust_commit, 'abc123') && strcmp(m.rust_plan, 'plan:tiny'), 'and what the crate was');
rec = jsondecode(fileread(fullfile(d, 'rust_import.json')));
assert(strcmp(rec.crate.commit, 'abc123') && strcmp(rec.crate.mode, 'fastmedium') && strcmp(rec.crate.plan, 'plan:tiny'), ...
    'the record carries the crate''s commit, mode and plan');
d = fullfile(work, 'failed'); copyfile(stored, d);
bundle.stages.status = 'failed';
write_json(fullfile(d, 'bundle.json'), bundle);
assert(threw(@() import_rust_run(d, quiet{:}), 'import_rust_run:Nothing'), 'a failed stage is not imported');
assert(threw(@() import_rust_run(d, quiet{:}, 'stages', {'concept_examples'}), 'import_rust_run:StageFailed'), ...
    'and is an error when named');

%% 4. Refusals
d = fullfile(work, 'matlab_run'); copyfile(stored, d);
copyfile(fullfile(root, 'scripts', 'tests', 'fixtures', 'rust_import', 'concept_examples', 'tiny', 'matlab', MAT), fullfile(d, MAT));
assert(threw(@() import_rust_run(d, quiet{:}), 'import_rust_run:NotOurs'), 'a folder holding MATLAB''s stage file is refused');
d = fullfile(work, 'manifest'); copyfile(stored, d);
run_manifest = struct('preset_name', 'x');
save(fullfile(d, 'run_manifest.mat'), 'run_manifest');
assert(threw(@() import_rust_run(d, quiet{:}), 'import_rust_run:NotOurs'), 'a run_manifest.mat of another origin is refused');
d = fullfile(work, 'empty'); mkdir(d);
assert(threw(@() import_rust_run(d, quiet{:}), 'import_rust_run:Nothing'), 'nothing to import');
assert(threw(@() import_rust_run(d, quiet{:}, 'stages', {'concept_examples'}), 'import_rust_run:NoStageFile'), 'a named stage without its file');
assert(threw(@() import_rust_run(d, quiet{:}, 'stages', {'no_such_stage'}), 'import_rust_run:UnknownStage'), 'an unknown stage');
assert(threw(@() import_rust_run(fullfile(work, 'nowhere'), quiet{:}), 'import_rust_run:NoRun'), 'no folder');

fprintf('PASS test_rust_import_run: imports, records, skips what is unchanged, refuses what is not its own\n');

function write_json(file, s)
fid = fopen(file, 'w');
fprintf(fid, '%s', jsonencode(s));
fclose(fid);
end

function tf = threw(fn, id)
tf = false;
try
    fn();
catch err
    tf = strcmp(err.identifier, id);
end
end
