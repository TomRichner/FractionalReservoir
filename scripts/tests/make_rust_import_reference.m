function info = make_rust_import_reference(stage, opts)
%MAKE_RUST_IMPORT_REFERENCE MATLAB's own stage on a plan file, kept as the reference the Rust importer is tested against.
%
%   make_rust_import_reference('concept_examples', 'work_root', w)
%   make_rust_import_reference('concept_examples', 'plan_file', f, 'work_root', w)
%   make_rust_import_reference('concept_examples', 'only', 'rust', 'work_root', w)
%
% A FIXTURE GENERATOR, not a test (as make_preset_golden is). For one stage
% and one plan file of the Rust crate (FractionalReservoirRust,
% plans/tiny/<stage>.json; rust_plan_read) it makes the two things test T4
% of the crate's docs/Rust_Analyses_Plan.md compares:
%
%   matlab   MATLAB's OWN stage run on the plan (the bundle's config of the
%            plan's mode with the plan's settings laid over it,
%            rust_plan_cfg), and the files it wrote kept EXACTLY as written.
%            Also, where the stage has one, the crate's regression fixture
%            refreshed from the same run (the crate's
%            matlab/export_stage_<stage>.m, 'from_run'), so that the crate's
%            own test against MATLAB and the importer's test are of one run.
%   rust     the crate's stage run on the same plan (fracres stage <name>
%            --plan <file>) and its HDF5 file(s) kept: the stored copy that
%            test_rust_import_<stage> imports on a machine without the
%            binary.
%
% THE FIXTURE, scripts/tests/fixtures/rust_import/<stage>/<plan name>/
% (force-added: *.mat is ignored):
%   plan.json        the plan file, copied (what both sides ran)
%   matlab/...       MATLAB's files, at their paths under a run folder
%   rust/...         the crate's files, at their paths under a run folder
%   reference.json   what made them: this repository's commit, the MATLAB
%                    release, the crate's commit and version, the date,
%                    and the SHA-256 of every file
%
% A REFERENCE IS REPLACED ONLY DELIBERATELY. The matlab part is refused
% when the fixture already has one: delete the fixture's matlab folder,
% run this from a clean tree, and say in the commit why MATLAB's values
% moved. The rust part is a stored copy of what the crate writes today, not
% a reference: 'only', 'rust' replaces it (with 'refresh_rust', true when
% there is one already), and the test that reads it runs the binary
% instead wherever it finds one.
%
% A STAGE ADDS ITSELF with one local function below, run_<stage>(cfg,
% run_dir, plan), listed in MAKERS: it runs MATLAB's stage functions into
% run_dir, checks what the plan expects (plan.expect) and returns the
% files written, relative to run_dir. Everything else here is shared.
%
% Name-value options
%   plan_file     the plan (default: plans/tiny/<stage>.json of the crate,
%                 rust_repo_dir)
%   work_root     where the stage runs (REQUIRED in practice on a machine
%                 whose system disk is small; default: a temporary folder,
%                 removed afterwards). Never this repository's data/.
%   only          'both' (default), 'matlab' or 'rust'
%   refresh_rust  replace a stored rust copy (default false)
%   rust_fixture  also refresh the crate's regression fixture from
%                 MATLAB's run (default true when the crate's exporter is
%                 on the path)
%   fixture_root  default scripts/tests/fixtures/rust_import of this
%                 checkout
%   mode          the bundle's run mode when the plan names none
%                 (default 'fastmedium')
%
% No pool: the stages' tiny plans run in the client. Assumes setup_paths
% has run, with the crate's matlab/ folder on the path for rust_fixture.
%
% See also: rust_plan_read, rust_plan_cfg, import_rust_run,
%           test_rust_import_concept_examples

arguments
    stage (1,:) char
    opts.plan_file (1,:) char = ''
    opts.work_root (1,:) char = ''
    opts.only (1,:) char {mustBeMember(opts.only, {'both', 'matlab', 'rust'})} = 'both'
    opts.refresh_rust (1,1) logical = false
    opts.rust_fixture logical {mustBeScalarOrEmpty} = []
    opts.fixture_root (1,:) char = ''
    opts.mode (1,:) char = 'fastmedium'
end

MAKERS = struct('concept_examples', @run_concept_examples);
% The memory stages (Figure 6, S9).
MAKERS.memory_capacity = @run_memory_capacity;
MAKERS.mc_example = @run_mc_example;
MAKERS.mc_gain_sweep = @run_mc_gain_sweep;

entry = rust_import_stages(stage);
if ~isfield(MAKERS, stage)
    error('make_rust_import_reference:NoMaker', 'No reference maker for the stage ''%s'' yet (MAKERS has %s).', stage, ...
        strjoin(fieldnames(MAKERS)', ', '));
end
root = fileparts(which('setup_paths'));
[rust_repo, rust_bin] = rust_repo_dir();
if isempty(opts.plan_file)
    if isempty(rust_repo)
        error('make_rust_import_reference:NoPlan', 'Give plan_file: the Rust crate was not found (rust_repo_dir).');
    end
    opts.plan_file = fullfile(rust_repo, 'plans', 'tiny', [stage '.json']);
end
plan = rust_plan_read(opts.plan_file);
if ~strcmp(plan.stage, stage)
    error('make_rust_import_reference:Stage', '%s is a plan of the stage ''%s'', not ''%s''.', opts.plan_file, plan.stage, stage);
end
if isempty(opts.fixture_root); opts.fixture_root = fullfile(root, 'scripts', 'tests', 'fixtures', 'rust_import'); end
% Whether the code that runs is the commit's: asked before anything is
% written, and without the fixtures themselves (the plan and the files
% this call and earlier ones put there are not code).
tree_dirty = ~isempty(git_text(root, 'status --porcelain -- . ":(exclude)scripts/tests/fixtures/rust_import"'));
fixture = fullfile(opts.fixture_root, stage, plan.name);
remove_work = isempty(opts.work_root);
if remove_work; opts.work_root = tempname; end
work = fullfile(opts.work_root, [stage '_' plan.name]);
if isfolder(work); rmdir(work, 's'); end
mkdir(work);
if remove_work; cleanup = onCleanup(@() rmdir(opts.work_root, 's')); end

info = read_json(fullfile(fixture, 'reference.json'));
do_matlab = ismember(opts.only, {'both', 'matlab'});
do_rust = ismember(opts.only, {'both', 'rust'});
if do_matlab && isfolder(fullfile(fixture, 'matlab'))
    error('make_rust_import_reference:Exists', ['%s already holds MATLAB''s reference. A reference is replaced only ' ...
        'deliberately: delete that folder, run this from a clean tree, and say in the commit why the values moved ' ...
        '(or pass ''only'', ''rust'' to refresh the crate''s stored copy alone).'], fullfile(fixture, 'matlab'));
end
if do_rust && isfolder(fullfile(fixture, 'rust')) && ~opts.refresh_rust
    error('make_rust_import_reference:RustExists', ['%s already holds a copy of the crate''s files: pass ' ...
        '''refresh_rust'', true to replace it.'], fullfile(fixture, 'rust'));
end
if do_rust && isempty(rust_bin)
    error('make_rust_import_reference:NoBinary', ['No fracres binary (the environment variable FRACRES_BIN, else ' ...
        'target/release/fracres of the crate): build it, or pass ''only'', ''matlab''.']);
end
if ~isfolder(fixture); mkdir(fixture); end
if isfile(fullfile(fixture, 'plan.json')) && ~strcmp(fileread(fullfile(fixture, 'plan.json')), plan.text)
    if ~(do_matlab && do_rust)
        error('make_rust_import_reference:PlanMoved', ['%s differs from %s: the two halves of a fixture are of one ' ...
            'plan. Remake both.'], fullfile(fixture, 'plan.json'), opts.plan_file);
    end
end
copyfile(opts.plan_file, fullfile(fixture, 'plan.json'));
info.stage = stage;
info.plan = plan.name;
info.plan_sha256 = rust_import_sha256(fullfile(fixture, 'plan.json'));

%% MATLAB's stage
if do_matlab
    mode = plan.mode;
    if isempty(mode); mode = opts.mode; end
    cfg = mu7chain_AC_config(mode, '3cond');
    cfg.verbose = 'near-none';
    cfg = rust_plan_cfg(plan, cfg);
    run_dir = fullfile(work, 'matlab');
    mkdir(run_dir);
    cfg.run_dir = run_dir;                      % never the bundle's data/ folder
    t0 = tic;
    files = MAKERS.(stage)(cfg, run_dir, plan);
    seconds = toc(t0);
    info.matlab = struct('mode', mode, 'seconds', seconds, 'release', version('-release'), ...
        'commit', git_text(root, 'rev-parse HEAD'), 'dirty', tree_dirty, ...
        'made', char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm')), 'files', {keep(run_dir, files, fullfile(fixture, 'matlab'))});
    fprintf('make_rust_import_reference: %s on plan ''%s'': MATLAB''s stage in %.1f s, %d file(s), %.0f kB\n', stage, ...
        plan.name, seconds, numel(files), sum([info.matlab.files.bytes]) / 1e3);
    exporter = ['export_stage_' stage];
    want = opts.rust_fixture;
    if isempty(want); want = ~isempty(which(exporter)); end
    if want
        if isempty(which(exporter))
            error('make_rust_import_reference:NoExporter', ['%s is not on the path (the crate''s matlab/ folder): ' ...
                'the crate''s regression fixture cannot be refreshed.'], exporter);
        end
        feval(exporter, 'plans', {opts.plan_file}, 'from_run', run_dir);
        info.matlab.rust_fixture = exporter;
    end
end

%% The crate's stage
if do_rust
    run_dir = fullfile(work, 'rust');
    mkdir(run_dir);
    mode_args = '';
    if ~isempty(plan.mode); mode_args = sprintf(' --mode %s', plan.mode); end
    cmd = sprintf('"%s" stage %s --plan "%s"%s --out "%s"', rust_bin, stage, fullfile(fixture, 'plan.json'), mode_args, run_dir);
    t0 = tic;
    [status, text] = system(cmd);
    seconds = toc(t0);
    if status ~= 0
        error('make_rust_import_reference:Fracres', 'fracres failed (%d):\n  %s\n%s', status, cmd, text);
    end
    [~, version_text] = system(sprintf('"%s" --version', rust_bin));
    crate_commit = '';
    if ~isempty(rust_repo); crate_commit = git_text(rust_repo, 'rev-parse HEAD'); end
    if isfolder(fullfile(fixture, 'rust')); rmdir(fullfile(fixture, 'rust'), 's'); end
    info.rust = struct('seconds', seconds, 'version', strtrim(version_text), 'binary', rust_bin, 'commit', crate_commit, ...
        'made', char(datetime('now', 'Format', 'yyyy-MM-dd HH:mm')), 'files', {keep(run_dir, entry.h5, fullfile(fixture, 'rust'))});
    fprintf('make_rust_import_reference: %s on plan ''%s'': fracres in %.1f s, %.0f kB\n', stage, plan.name, seconds, ...
        sum([info.rust.files.bytes]) / 1e3);
end

fid = fopen(fullfile(fixture, 'reference.json'), 'w');
fprintf(fid, '%s\n', jsonencode(info, 'PrettyPrint', true));
fclose(fid);
fprintf('make_rust_import_reference: %s\n', fixture);
end

%% ------------------------------------------------------------------------
% One function per stage: run MATLAB's own stage on cfg into run_dir, check
% what the plan expects, return the files written (relative to run_dir).

function files = run_concept_examples(cfg, run_dir, plan)
stage_plan = concept_examples_stage_plan(cfg);
run_concept_examples_stage(cfg, run_dir, stage_plan);
files = {fullfile(stage_plan.folder, stage_plan.file)};
C = cx_load(run_dir);
stable = {};
if isfield(plan.expect, 'stable'); stable = cellstr(plan.expect.stable); end
runs = num2cell(C.examples);
if ~isempty(C.kicked); runs{end + 1} = C.kicked; end
for k = 1:numel(runs)
    r = runs{k};
    if ismember(r.key, stable) && ~(r.LLE < 0)
        error('make_rust_import_reference:NotStable', ['The plan expects ''%s'' to be stable and MATLAB found ' ...
            'lambda_1 = %+.3f per second: a point-by-point comparison of it would pass or fail by luck.'], r.key, r.LLE);
    end
end
missing = setdiff(stable, {C.examples.key});
if ~isempty(missing)
    error('make_rust_import_reference:Expect', 'expect.stable names %s, which the plan does not run.', strjoin(missing, ', '));
end
end

%% ------------------------------------------------------------------------
% The memory stages. run_memory_capacity and run_memory_capacity_example
% take no network size and no task length: their lines at the plan's sizes
% are rust_import_ref_memory_capacity and rust_import_ref_mc_example
% (scripts/tests/regression, which say what is copied), called with what
% run_all_paper_analyses passes the stages (cfg.mc_preset, the run mode, the
% bundle's conditions, integrator and rate, cfg.mc_lean). mc_gain_sweep is
% MATLAB's own stage on the plan's cfg.mc_gain_sweep.

function files = run_memory_capacity(cfg, run_dir, plan) %#ok<INUSD>
[solver, conditions] = memory_stage_args(cfg);
mat = rust_import_ref_memory_capacity(run_dir, 'preset_name', cfg.mc_preset, 'run_mode', cfg.run_mode, ...
    'conditions', conditions, 'ode_solver', solver, 'lean', memory_lean(cfg), 'fs', cfg.fs, ...
    'plan', cfg.rust_plan.memory_capacity);
[~, name, ext] = fileparts(mat);
files = {['memory_capacity/' name ext]};
end

function files = run_mc_example(cfg, run_dir, plan) %#ok<INUSD>
[solver, conditions] = memory_stage_args(cfg);
rust_import_ref_mc_example(fullfile(run_dir, 'mc_example'), 'preset_name', cfg.mc_preset, 'run_mode', cfg.run_mode, ...
    'conditions', conditions, 'ode_solver', solver, 'lean', memory_lean(cfg), 'fs', cfg.fs, ...
    'plan', cfg.rust_plan.mc_example);
files = {'mc_example/mc_example_data.mat'};
end

function files = run_mc_gain_sweep(cfg, run_dir, plan)
stage_plan = mc_gain_sweep_stage_plan(cfg);
run_mc_gain_sweep_stage(cfg, run_dir, stage_plan);
files = cellfun(@(f) [f '/mc_gain_sweep/mc_gain_sweep_results.mat'], {stage_plan.runs.folder}, 'UniformOutput', false);
stable = {};
if isfield(plan.expect, 'stable'); stable = cellstr(plan.expect.stable); end
missing = setdiff(stable, {stage_plan.runs.grid});
if ~isempty(missing)
    error('make_rust_import_reference:Expect', 'expect.stable names %s, which the plan does not run.', strjoin(missing, ', '));
end
for k = 1:numel(stage_plan.runs)
    if ~ismember(stage_plan.runs(k).grid, stable); continue; end
    L = load(fullfile(run_dir, files{k}), 'T');
    worst = max([L.T.lle_input; L.T.lle_noinput]);
    if any(L.T.failed) || ~(worst < 0)
        error('make_rust_import_reference:NotStable', ['The plan expects every run of the grid ''%s'' to be stable ' ...
            'and MATLAB found lambda_1 up to %+.3f per second (%d failed): a point-by-point comparison would pass ' ...
            'or fail by luck.'], stage_plan.runs(k).grid, worst, nnz(L.T.failed));
    end
end
end

function [solver, conditions] = memory_stage_args(cfg)
% The integrator and conditions run_all_paper_analyses gives the memory stages.
solver = '';
if isfield(cfg, 'ode_solver'); solver = stage_solver(cfg.ode_solver, '', 'make_rust_import_reference'); end
if isfield(cfg, 'mc_ode_solver') && ~isempty(cfg.mc_ode_solver); solver = cfg.mc_ode_solver; end
conditions = bundle_run_conditions(cfg);
end

function tf = memory_lean(cfg)
tf = isfield(cfg, 'mc_lean') && ~isempty(cfg.mc_lean) && logical(cfg.mc_lean);
end

%% ------------------------------------------------------------------------
function listed = keep(run_dir, files, dest)
% Copy files (relative to run_dir) to the same paths under dest, unchanged.
listed = struct('file', {}, 'bytes', {}, 'sha256', {});
for k = 1:numel(files)
    src = fullfile(run_dir, files{k});
    if ~isfile(src); error('make_rust_import_reference:NoOutput', 'The stage did not write %s.', src); end
    to = fullfile(dest, files{k});
    if ~isfolder(fileparts(to)); mkdir(fileparts(to)); end
    copyfile(src, to);
    d = dir(to);
    listed(end + 1) = struct('file', strrep(files{k}, '\', '/'), 'bytes', d.bytes, 'sha256', rust_import_sha256(to)); %#ok<AGROW>
end
end

function text = git_text(folder, args)
[status, text] = system(sprintf('git -C "%s" %s', folder, args));
if status ~= 0; text = ''; end
text = strtrim(text);
end

function s = read_json(file)
s = struct();
if isfile(file); s = jsondecode(fileread(file)); end
end
