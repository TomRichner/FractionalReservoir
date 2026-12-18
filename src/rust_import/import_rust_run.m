function report = import_rust_run(run_dir, opts)
%IMPORT_RUST_RUN A run folder of the Rust crate (fracres) made readable by MATLAB's figure code.
%
%   report = import_rust_run(run_dir)
%   report = import_rust_run(run_dir, 'stages', {'concept_examples'})
%   report = import_rust_run(run_dir, 'force', true)
%
% The crate (FractionalReservoirRust) runs the paper's analyses and writes
% one HDF5 file per stage, <run_dir>/<stage>/<stage>.h5. This turns the run
% folder into what MATLAB's own stages would have left in it, the .mat
% files in MATLAB's folders, so that make_all_paper_figures and every fig_*
% read it without knowing where the numbers were computed:
%
%   fracres bundle / stage   ->  <run_dir>/<stage>/<stage>.h5        Rust
%   import_rust_run          ->  <run_dir>/<MATLAB's folder>/<MATLAB's file>.mat
%   make_all_paper_figures   ->  the figures, figure code unchanged
%
% THE IMPORTER COMPUTES NOTHING. It reads, reshapes, renames and retypes
% (h5_tree_read). A number a figure needs and the crate does not write is
% added to the crate's stage, never derived here: the analysis is the
% crate's, and what is written here must be checkable against MATLAB's own
% stage leaf by leaf (scripts/tests/test_rust_import_<stage>.m).
%
% WHICH STAGES. Those of the registry (rust_import_stages, in its order)
% whose HDF5 files are all in the folder; with a bundle.json (fracres
% bundle), only those it records as ok or done. 'stages' names a subset;
% a named stage whose files are missing, or that the bundle records as
% failed, is an error.
%
% WHAT IS WRITTEN besides the stages' files:
%   run_manifest.mat   the variable run_manifest that MATLAB's sweeps write
%                      and the figure code reads (resolve_run_dir,
%                      preset_default_values, make_all_paper_figures):
%                      preset_name, model_class, run_mode and
%                      conditions_run, copied from bundle.json (without
%                      one: preset_name, model_class and run_mode from a
%                      stage file's root attributes, and no conditions_run),
%                      and what
%                      made the folder: backend 'rust', rust_commit,
%                      rust_version, rust_plan, importer_commit,
%                      matlab_version, timestamp. Fields of MATLAB's
%                      manifest that no figure reads and the crate does not
%                      state (activation, S_a, S_c, fs, ode_solver, the git
%                      fields of a MATLAB run) are left out, not invented.
%   rust_import.json   the record of the import: the crate's commit,
%                      version, mode and plan; this repository's commit;
%                      and per stage the SHA-256 of each HDF5 file read and
%                      of each file written from it.
%
% CALLED AGAIN, it skips a stage whose HDF5 files have the SHA-256 they
% had and whose written files are still there unchanged ('force' imports
% it anyway), so a run folder that fills up stage by stage is imported
% stage by stage.
%
% A RUN FOLDER IS OF ONE BACKEND. A folder that holds a stage's MATLAB
% files (the registry's 'writes') or a run_manifest.mat that this importer
% did not write, by its record, is REFUSED: it is a MATLAB run, or was
% edited, and overwriting it would mix two runs under one name.
%
% Name-value options
%   stages    names of the registry to import (default: all that ran)
%   force     import although the record says nothing changed (default
%             false)
%   verbose   'minimal' (default): one line per stage
%
% report: a struct with run_dir, a table stages (name, status 'imported' |
% 'unchanged', seconds, files), manifest (the file), record (the file).
% No pool, no simulation.
%
% See also: rust_import_stages, h5_tree_read, make_all_paper_figures

arguments
    run_dir (1,:) char
    opts.stages cell = {}
    opts.force (1,1) logical = false
    opts.verbose (1,:) char = 'minimal'
end
RECORD = 'rust_import.json';
MANIFEST = 'run_manifest.mat';
if ~isfolder(run_dir)
    error('import_rust_run:NoRun', 'No run folder %s.', run_dir);
end
here = dir(run_dir);
run_dir = here(1).folder;                    % absolute, no trailing separator
registry = rust_import_stages();
unknown = setdiff(opts.stages, {registry.name});
if ~isempty(unknown)
    error('import_rust_run:UnknownStage', 'No importer for %s; the registry has %s.', strjoin(unknown, ', '), ...
        strjoin({registry.name}, ', '));
end

%% What the crate recorded, and what an earlier import did
bundle = struct([]);
if isfile(fullfile(run_dir, 'bundle.json'))
    bundle = jsondecode(fileread(fullfile(run_dir, 'bundle.json')));
end
prior = struct('stages', {{}}, 'manifest', struct('file', '', 'sha256', ''));
if isfile(fullfile(run_dir, RECORD))
    old = jsondecode(fileread(fullfile(run_dir, RECORD)));
    if isfield(old, 'stages'); prior.stages = as_cell(old.stages); end
    if isfield(old, 'manifest') && isstruct(old.manifest); prior.manifest = old.manifest; end
end

%% One backend per folder: nothing here that this importer did not write
ours = {};
for k = 1:numel(prior.stages)
    ours = [ours, cellfun(@(f) f.file, as_cell(prior.stages{k}.files), 'UniformOutput', false)]; %#ok<AGROW>
end
foreign = {};
for k = 1:numel(registry)
    for j = 1:numel(registry(k).writes)
        found = files_matching(run_dir, registry(k).writes{j});
        foreign = [foreign, setdiff(found, ours)]; %#ok<AGROW>
    end
end
if isfile(fullfile(run_dir, MANIFEST)) && ~strcmp(prior.manifest.file, MANIFEST)
    foreign{end + 1} = MANIFEST;
end
if ~isempty(foreign)
    error('import_rust_run:NotOurs', ['%s holds stage files that this importer did not write (%s has no record of ' ...
        'them): %s. A run folder is of one backend: this is a MATLAB run, or a file was put here by hand. Import ' ...
        'into the folder the crate wrote, or remove the files.'], run_dir, RECORD, strjoin(foreign, ', '));
end

%% Which stages
selected = false(1, numel(registry));
for k = 1:numel(registry)
    e = registry(k);
    named = ismember(e.name, opts.stages);
    present = all(cellfun(@(f) isfile(fullfile(run_dir, f)), e.h5));
    ran = present;
    if present && ~isempty(bundle)
        status = bundle_status(bundle, e.name);
        ran = ismember(status, {'ok', 'done'});
        if named && ~ran
            error('import_rust_run:StageFailed', 'bundle.json records the stage %s as ''%s'': nothing to import.', e.name, status);
        end
    end
    if named && ~present
        error('import_rust_run:NoStageFile', 'The stage %s was asked for and %s is not in %s.', e.name, ...
            strjoin(e.h5, ', '), run_dir);
    end
    selected(k) = ran && (isempty(opts.stages) || named);
end
if ~any(selected)
    error('import_rust_run:Nothing', ['%s holds no HDF5 file of a stage of the registry (%s) that ran: nothing to ' ...
        'import.'], run_dir, strjoin({registry.name}, ', '));
end

%% The stages, one by one
record_stages = prior.stages;
names = cell(0, 1); statuses = cell(0, 1); seconds = zeros(0, 1); written = cell(0, 1);
for k = find(selected)
    e = registry(k);
    h5 = cellfun(@(f) fullfile(run_dir, f), e.h5, 'UniformOutput', false);
    sums = cellfun(@rust_import_sha256, h5, 'UniformOutput', false);
    at = find(cellfun(@(s) strcmp(s.name, e.name), record_stages), 1);
    t0 = tic;
    if ~opts.force && ~isempty(at) && unchanged(run_dir, record_stages{at}, e.h5, sums)
        status = 'unchanged';
        files = cellfun(@(f) f.file, as_cell(record_stages{at}.files), 'UniformOutput', false);
    else
        % Recorded before it is written, so that what a failed import
        % leaves behind is known as this importer's on the next call.
        entry = struct('name', e.name, 'status', 'importing', 'h5', {listing(run_dir, e.h5, sums)}, ...
            'files', {listing(run_dir, e.writes, {})});
        record_stages = set_stage(record_stages, at, entry);
        write_record(run_dir, RECORD, bundle, record_stages, prior.manifest);
        files = e.import(run_dir, h5);
        entry.status = 'imported';
        entry.files = listing(run_dir, files, cellfun(@(f) rust_import_sha256(fullfile(run_dir, f)), files, 'UniformOutput', false));
        entry.imported = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss'));
        at = find(cellfun(@(s) strcmp(s.name, e.name), record_stages), 1);
        record_stages = set_stage(record_stages, at, entry);
        status = 'imported';
    end
    names{end + 1, 1} = e.name; statuses{end + 1, 1} = status; seconds(end + 1, 1) = toc(t0); %#ok<AGROW>
    written{end + 1, 1} = strjoin(files, ', '); %#ok<AGROW>
    vprintf(opts.verbose, 'minimal', '  import_rust_run: %-22s %-9s %5.1f s  %s\n', e.name, status, seconds(end), written{end});
end

%% run_manifest.mat and the record
manifest = prior.manifest;
if any(strcmp(statuses, 'imported')) || ~isfile(fullfile(run_dir, MANIFEST))
    run_manifest = manifest_of(run_dir, bundle, registry(selected));
    save(fullfile(run_dir, MANIFEST), 'run_manifest', '-v7');
    manifest = struct('file', MANIFEST, 'sha256', rust_import_sha256(fullfile(run_dir, MANIFEST)));
end
write_record(run_dir, RECORD, bundle, record_stages, manifest);
report = struct('run_dir', run_dir, 'stages', table(names, statuses, seconds, written, ...
    'VariableNames', {'name', 'status', 'seconds', 'files'}), 'manifest', fullfile(run_dir, MANIFEST), ...
    'record', fullfile(run_dir, RECORD));
vprintf(opts.verbose, 'near-none', 'import_rust_run: %d stage(s) imported, %d unchanged in %s\n', ...
    nnz(strcmp(statuses, 'imported')), nnz(strcmp(statuses, 'unchanged')), run_dir);
end

%% ------------------------------------------------------------------------
function m = manifest_of(run_dir, bundle, entries)
% run_manifest: copied from what the crate recorded; nothing derived.
m = struct('run_mode', '', 'preset_name', '', 'model_class', '');
crate = crate_record(bundle);
if ~isempty(bundle)
    m.run_mode = crate.mode;
    if isfield(bundle, 'preset_name'); m.preset_name = char(bundle.preset_name); end
    if isfield(bundle, 'model_class'); m.model_class = char(bundle.model_class); end
    if isfield(bundle, 'conditions') && ~isempty(bundle.conditions)
        m.conditions_run = reshape(cellstr(bundle.conditions), 1, []);
    end
end
if isempty(m.preset_name)
    % A folder of single stages (fracres stage): the stage files say it.
    for k = 1:numel(entries)
        f = fullfile(run_dir, entries(k).h5{1});
        names = {h5info(f, '/').Attributes.Name};
        if all(ismember({'preset_name', 'model_class'}, names))
            m.preset_name = char(string(h5readatt(f, '/', 'preset_name')));
            m.model_class = char(string(h5readatt(f, '/', 'model_class')));
            % The run mode: the stamp every stage file carries.
            if isempty(m.run_mode) && ismember('fracres_mode', names)
                m.run_mode = char(string(h5readatt(f, '/', 'fracres_mode')));
            end
            break
        end
    end
end
if isempty(m.preset_name)
    error('import_rust_run:NoPreset', ['Neither bundle.json nor a stage file of %s names the preset (preset_name, ' ...
        'model_class): it was written by a crate older than this importer.'], run_dir);
end
m.backend = 'rust';
m.rust_commit = crate.commit;
m.rust_version = crate.version;
m.rust_plan = crate.plan;
m.importer_commit = importer_commit();
m.matlab_version = version;
m.timestamp = char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss'));
end

function c = crate_record(bundle)
c = struct('commit', '', 'dirty', [], 'version', '', 'mode', '', 'plan', '');
if isempty(bundle); return; end
for f = {'commit', 'version', 'mode', 'plan'}
    if isfield(bundle, f{1}) && ~isempty(bundle.(f{1})); c.(f{1}) = char(bundle.(f{1})); end
end
if isfield(bundle, 'dirty'); c.dirty = bundle.dirty; end
end

function write_record(run_dir, name, bundle, stages, manifest)
importer = struct('commit', importer_commit(), 'matlab_release', version('-release'));
rec = struct('format', 'fractional_reservoir/rust_import/v1', 'crate', crate_record(bundle), 'importer', importer, ...
    'written', char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm:ss')), 'stages', {stages}, 'manifest', manifest);
tmp = fullfile(run_dir, [name '.part']);
fid = fopen(tmp, 'w');
if fid < 0; error('import_rust_run:NoWrite', 'Cannot write into %s.', run_dir); end
fprintf(fid, '%s\n', jsonencode(rec, 'PrettyPrint', true));
fclose(fid);
movefile(tmp, fullfile(run_dir, name), 'f');
end

function commit = importer_commit()
% This repository's commit, with '+' when the checkout has changes.
root = fileparts(which('setup_paths'));
[s1, commit] = system(sprintf('git -C "%s" rev-parse HEAD', root));
[s2, changes] = system(sprintf('git -C "%s" status --porcelain', root));
if s1 ~= 0; commit = 'unknown'; return; end
commit = strtrim(commit);
if s2 == 0 && ~isempty(strtrim(changes)); commit = [commit '+']; end
end

function tf = unchanged(run_dir, rec, h5, sums)
% The record is of these HDF5 files as they are now, and what was written
% from them is still there as written.
tf = false;
if ~isfield(rec, 'status') || ~strcmp(rec.status, 'imported'); return; end
old = as_cell(rec.h5);
if numel(old) ~= numel(h5); return; end
for k = 1:numel(h5)
    if ~strcmp(old{k}.file, h5{k}) || ~strcmp(old{k}.sha256, sums{k}); return; end
end
out = as_cell(rec.files);
for k = 1:numel(out)
    f = fullfile(run_dir, out{k}.file);
    if ~isfile(f) || ~strcmp(rust_import_sha256(f), out{k}.sha256); return; end
end
tf = true;
end

function L = listing(run_dir, files, sums)
% {file, sha256} per file, as a cell of structs (so that one file and
% several are the same JSON shape); patterns are listed as what they match.
L = {};
for k = 1:numel(files)
    found = files(k);
    if any(files{k} == '*'); found = files_matching(run_dir, files{k}); end
    for j = 1:numel(found)
        s = '';
        if ~isempty(sums); s = sums{k}; end
        L{end + 1} = struct('file', strrep(found{j}, '\', '/'), 'sha256', s); %#ok<AGROW>
    end
    if isempty(found) && ~any(files{k} == '*')
        L{end + 1} = struct('file', strrep(files{k}, '\', '/'), 'sha256', ''); %#ok<AGROW>
    end
end
end

function found = files_matching(run_dir, pattern)
% Files and folders of run_dir that a registry 'writes' entry names
% (relative, '/' between folders, '*' allowed), relative to run_dir.
found = {};
d = dir(fullfile(run_dir, pattern));
d = d(~ismember({d.name}, {'.', '..'}));
for k = 1:numel(d)
    full = fullfile(d(k).folder, d(k).name);
    found{end + 1} = strrep(full(numel(run_dir) + 2:end), '\', '/'); %#ok<AGROW>
end
end

function stages = set_stage(stages, at, entry)
if isempty(at); stages{end + 1} = entry; else; stages{at} = entry; end
end

function status = bundle_status(bundle, name)
status = 'not in bundle.json';
stages = as_cell(bundle.stages);
for k = 1:numel(stages)
    if strcmp(stages{k}.name, name); status = char(stages{k}.status); return; end
end
end

function c = as_cell(v)
% jsondecode gives a struct array for objects of one shape and a cell
% otherwise; an empty list is [].
if isempty(v); c = {}; elseif iscell(v); c = reshape(v, 1, []); else; c = reshape(num2cell(v), 1, []); end
end
