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
% A STAGE ADDS ITSELF with one local function below, ref_<stage>(cfg,
% run_dir, plan), listed in MAKERS (the prefix ref_ and never run_ or
% make_: a local function named like a stage function, run_memory_capacity
% for one, shadows it in this file): it runs MATLAB's stage functions into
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
% No pool is needed: the stages' tiny plans run in the client (the sweeps'
% parfor is then serial, about a minute and a half; with a pool held by the
% session, pool_set, it uses it, and the values differ from a serial run's
% at rounding, far inside the profile's tolerances). Assumes setup_paths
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

MAKERS = struct('concept_examples', @ref_concept_examples, 'sweeps', @ref_sweeps, ...
    'uncoupled_reference', @ref_uncoupled_reference);
% The outlier group (outlier_spectra, outlier_structures, and the two stages that read outlier_spectra's files).
MAKERS.outlier_spectra = @ref_outlier_spectra;
MAKERS.outlier_structures = @ref_outlier_structures;
MAKERS.eigenvalue_density = @ref_eigenvalue_density;
MAKERS.frequency_response = @ref_frequency_response;
% The stimulation bundle (ied_stim_config): the plan is laid over its cfg.sim and cfg.burst_mode_stage.
MAKERS.ied_stim_blocks = @ref_ied_stim_blocks;
MAKERS.burst_mode = @ref_burst_mode;
% The illustrations and numerics group: stages that take no sizes, run as copies (rust_stage_copy).
MAKERS.paper_illustrations = @ref_paper_illustrations;
MAKERS.numerics = @ref_numerics;
% A stage that reads another's files: the fixture of the SAME plan name of
% each stage named here is copied into the run folder first, MATLAB's half
% before MATLAB's stage and the crate's half before fracres, so that the
% stage reads the kept reference itself and nothing is simulated twice.
NEEDS = struct();
NEEDS.eigenvalue_density = {'outlier_spectra'};
NEEDS.frequency_response = {'outlier_spectra', 'eigenvalue_density'};
% The memory stages (Figure 6, S9).
MAKERS.memory_capacity = @ref_memory_capacity;
MAKERS.mc_example = @ref_mc_example;
MAKERS.mc_gain_sweep = @ref_mc_gain_sweep;
% The transient group (Figure 5).
MAKERS.eig_heatmap = @ref_eig_heatmap;
MAKERS.transient_gain = @ref_transient_gain;
MAKERS.local_lyapunov = @ref_local_lyapunov;
MAKERS.switch_boundary = @ref_switch_boundary;
NEEDS.local_lyapunov = {'transient_gain'};
NEEDS.switch_boundary = {'transient_gain', 'local_lyapunov'};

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
    % MATLAB's factory format for a plain save (-v7), whatever this
    % machine's preference is (the Mac mini's is -v7.3, which makes
    % psa_object.mat five times the size): a reference does not depend on
    % a preference, and the stage's own '-v7.3' calls are untouched.
    save_format = settings().matlab.general.matfile.SaveFormat;
    save_format.TemporaryValue = 'v7';
    restore_format = onCleanup(@() clearTemporaryValue(save_format));
    if isfield(NEEDS, stage); needed_fixtures(NEEDS.(stage), opts.fixture_root, plan.name, 'matlab', run_dir); end
    t0 = tic;
    files = MAKERS.(stage)(cfg, run_dir, plan);
    seconds = toc(t0);
    clear restore_format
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
    if isfield(NEEDS, stage); needed_fixtures(NEEDS.(stage), opts.fixture_root, plan.name, 'rust', run_dir); end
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

function files = ref_concept_examples(cfg, run_dir, plan)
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

function files = ref_sweeps(cfg, run_dir, plan)
% MATLAB's sweeps take no sizes (run_all_analyses reads them from the
% run-mode table and fixes the range of n), so a plan cannot go through
% run_all_analyses itself. What runs here:
%   run_manifest.mat   run_all_analyses ITSELF, called with no sweep
%                      ('sweeps', {}): its own save_manifest, with the
%                      bundle's conditions, rate and integrator. It records
%                      sweeps_run and sweeps_skipped for that reason, which
%                      a full run does not.
%   sensitivity,       the drivers set up by rust_sweeps_setup (the set-up
%   param_space        lines of run_sensitivity_analysis and
%                      run_param_space_analysis, copied there, on the run
%                      context with the plan's sizes) and run by
%                      ParamSpaceAnalysis2.run
%   tau                run_tau_sensitivity_analysis ITSELF on the same
%                      context with the plan's sizes (it reads every size
%                      from the context), so also its tau_levels.mat
% KEPT, to hold the fixture to a few hundred kB (the -v7.3 files are mostly
% headers: 100 kB for six jobs): of every sweep folder psa_object.mat, the
% object with its results inline, which is what every figure loads; of the
% FIRST 1-D folder in dir order and of the tau folder also
% param_space_summary.mat (the two summaries a figure reads:
% preset_default_values and fig_supp_leading_grouped); of the tau folder
% also its per-condition result file, tau_levels.mat and tau_levels.md; and
% run_manifest.mat. The summaries and per-condition files left out repeat
% the object (save_summary, consolidate): test_rust_import_sweeps holds the
% imported ones to the imported object instead. Not kept either: the copied
% .m file of the tau function, figures, git_provenance.txt and parameters.md
% (no figure reads them; properties of the run).
guard = with_graphics_defaults('DefaultFigureVisible', 'off'); %#ok<NASGU>
args = {'output_dir', run_dir, 'save_figs', false, 'assemble', false, 'verbose', cfg.verbose, 'sweeps', {}, ...
    'conditions', bundle_run_conditions(cfg), 'fs', cfg.fs, 'ode_solver', cfg.ode_solver};
if isfield(cfg, 'param_space_seed'); args = [args, {'param_space_seed', cfg.param_space_seed}]; end
args = [args, stage_tau_d_args(bundle_tau_d_spread(cfg, 'sweeps'), 'make_rust_import_reference')];   % {} when off
run_all_analyses(cfg.preset_name, cfg.run_mode, args{:});
S = rust_sweeps_setup(cfg, run_dir, 'sensitivity');
for k = 1:numel(S); S(k).psa.run(); end
T = rust_sweeps_setup(cfg, run_dir, 'tau');
run_tau_sensitivity_analysis(T.ctx);
P = rust_sweeps_setup(cfg, run_dir, 'param_space');
P.psa.run();
close all hidden
entries = [S, T, P];
files = {'run_manifest.mat'};
lle = [];
for k = 1:numel(entries)
    found = dir(fullfile(run_dir, entries(k).pattern));
    assert(isscalar(found), 'make_rust_import_reference:Folder', 'One folder %s expected, %d found.', entries(k).pattern, numel(found));
    first_1d = dir(fullfile(run_dir, '1D_sensitivity_*'));
    is_tau = strcmp(entries(k).name, 'tau');
    files = [files, psa_files(run_dir, found.name, is_tau || strcmp(found.name, first_1d(1).name), is_tau)]; %#ok<AGROW>
    psa = ParamSpaceAnalysis2.from_dir(fullfile(run_dir, found.name));
    names = fieldnames(psa.results);
    for c = 1:numel(names)
        R = psa.results.(names{c});
        R = R(~cellfun(@isempty, R));
        assert(all(cellfun(@(r) r.success, R)), 'make_rust_import_reference:Failed', ...
            'A job of %s (%s) failed in MATLAB: a tiny plan has no failed job.', found.name, names{c});
        lle = [lle; cellfun(@(r) r.LLE, R(:))]; %#ok<AGROW>
    end
end
fprintf('make_rust_import_reference: sweeps: %d jobs, %d contracting, %d not\n', numel(lle), nnz(lle < 0), nnz(~(lle < 0)));
for f = {'contracting_jobs_min', 'expanding_jobs_min'}
    if ~isfield(plan.expect, f{1}); continue; end
    have = nnz(lle < 0);
    if strcmp(f{1}, 'expanding_jobs_min'); have = nnz(~(lle < 0)); end
    if have < plan.expect.(f{1})
        error('make_rust_import_reference:Expect', 'The plan expects %s = %d and MATLAB found %d.', f{1}, plan.expect.(f{1}), have);
    end
end
end

function files = ref_uncoupled_reference(cfg, run_dir, plan)
% MATLAB's own plan and stage (they take sizes: cfg.uncoupled_reference).
stage_plan = uncoupled_reference_stage_plan(cfg);
run_uncoupled_reference_stage(cfg, run_dir, stage_plan);
U = load(fullfile(run_dir, stage_plan.folder, 'uncoupled_reference_data.mat'));
[~, name] = fileparts(U.settings.psa_dir);
% Kept: the stage's data file, and of its sweep folder the object and the
% summary (the per-condition files repeat the object: see run_sweeps).
files = [{[stage_plan.folder '/uncoupled_reference_data.mat']}, psa_files(run_dir, [stage_plan.folder '/' name], true, false)];
stable = {};
if isfield(plan.expect, 'stable'); stable = cellstr(plan.expect.stable); end
missing = setdiff(stable, {U.ref.name});
if ~isempty(missing)
    error('make_rust_import_reference:Expect', 'expect.stable names %s, which the plan does not run.', strjoin(missing, ', '));
end
for c = 1:numel(U.ref)
    r = U.ref(c);
    if ismember(r.name, stable) && ~all(r.lambda_1(:) < 0)
        error('make_rust_import_reference:NotStable', ['The plan expects every run of ''%s'' to be stable and MATLAB ' ...
            'found lambda_1 up to %+.3f per second.'], r.name, max(r.lambda_1(:)));
    end
end
end

function files = psa_files(run_dir, folder, summary, results)
% What is kept of one ParamSpaceAnalysis2 folder, relative to run_dir:
% psa_object.mat; with SUMMARY param_space_summary.mat; with RESULTS the
% per-condition result files and tau_levels.mat and .md where they are.
files = {[folder '/psa_object.mat']};
if summary; files{end + 1} = [folder '/param_space_summary.mat']; end
if results
    d = [dir(fullfile(run_dir, folder, '*', 'param_space_results_*.mat')); dir(fullfile(run_dir, folder, 'tau_levels.*'))];
    root = dir(run_dir); root = root(1).folder;
    for k = 1:numel(d)
        full = fullfile(d(k).folder, d(k).name);
        files{end + 1} = strrep(full(numel(root) + 2:end), '\', '/'); %#ok<AGROW>
    end
end
end

%% ------------------------------------------------------------------------
% The outlier group.

function files = ref_outlier_spectra(cfg, run_dir, plan)
stage_plan = outlier_spectra_stage_plan(cfg);
run_outlier_spectra_stage(cfg, run_dir, stage_plan);
files = [{[stage_plan.folder '/ospec_index.mat']}, strcat([stage_plan.folder '/'], {stage_plan.runs.file})];
expect_stable_runs(run_dir, stage_plan.folder, plan);
end

function files = ref_outlier_structures(cfg, run_dir, plan)
stage_plan = outlier_structures_stage_plan(cfg);
run_outlier_structures_stage(cfg, run_dir, stage_plan);
S = ostruct_load(run_dir, 'measures', false);
files = [{[stage_plan.folder '/ostruct_index.mat'], [stage_plan.folder '/ospec_index.mat']}, ...
    strcat([stage_plan.folder '/'], S.runs.file(S.runs.ok)')];
expect_stable_runs(run_dir, stage_plan.folder, plan);
end

function files = ref_eigenvalue_density(cfg, run_dir, ~)
% Reads outlier_spectra's files of the same plan name (NEEDS).
cfg.stages = {'outlier_spectra', 'eigenvalue_density'};
stage_plan = eigenvalue_density_stage_plan(cfg);
run_eigenvalue_density_stage(cfg, run_dir, stage_plan);
files = {[stage_plan.folder '/' stage_plan.data_file]};
end

function files = ref_frequency_response(cfg, run_dir, ~)
% Reads outlier_spectra's files of the same plan name (NEEDS).
cfg.stages = {'outlier_spectra', 'frequency_response'};
stage_plan = frequency_response_stage_plan(cfg);
run_frequency_response_stage(cfg, run_dir, stage_plan);
files = {[stage_plan.folder '/' stage_plan.file]};
end

%% ------------------------------------------------------------------------
% The transient group: each stage called as
% run_all_paper_analyses calls it, with the size arguments of the plan
% (cfg.<stage>_<name>, rust_plan_cfg_<stage>) that the bundle does not pass.

function files = ref_eig_heatmap(cfg, run_dir, plan)
args = [stage_args(cfg, 'eig_heatmap_', {'n_override', 'n_samples', 'n_samples_examples'}), ...
    condition_args(cfg, 'eig_heatmap_'), {'fs', cfg.fs, 'ode_solver', cfg.ode_solver}, tau_d_args(cfg, 'eig_heatmap')];
if isfield(cfg, 'eig_heatmap_examples') && ~isempty(cfg.eig_heatmap_examples)
    args = [args, {'examples', cfg.eig_heatmap_examples}];
end
run_eig_heatmap('preset_name', cfg.preset_name, 'run_mode', cfg.run_mode, 'verbose', cfg.verbose, ...
    'out_dir', fullfile(run_dir, 'eig_heatmap'), args{:});
files = {'eig_heatmap/eig_heatmap_data.mat'};
D = load(fullfile(run_dir, files{1}), 'examples', 'cond_names');
for e = 1:numel(D.examples)                     % expect.stable names conditions, in every example
    expect_stable_lle(plan, cell2struct(num2cell(D.examples(e).lle_by_cond(:)), D.cond_names(:), 1), ...
        ['eig_heatmap (' D.examples(e).label ')']);
end
end

function files = ref_transient_gain(cfg, run_dir, ~)
args = [stage_args(cfg, 'transient_gain_', {'duration_s', 'horizon_s', 'n_override', 'n_seeds', 'n_regular', ...
    'n_excursion', 'report_dt'}), condition_args(cfg, 'transient_gain_'), {'fs', cfg.fs, 'ode_solver', cfg.ode_solver}, ...
    tau_d_args(cfg, 'transient_gain')];
run_transient_gain('preset_name', cfg.preset_name, 'run_mode', cfg.run_mode, 'verbose', cfg.verbose, ...
    'out_dir', fullfile(run_dir, 'transient_gain'), args{:});
files = {'transient_gain/transient_gain_data.mat', 'transient_gain/transient_gain_trials.mat'};
end

function files = ref_local_lyapunov(cfg, run_dir, plan)
% run_all_paper_analyses' ll_args: an empty worst-case source with a worst_case step is this run folder's
% transient_gain file (NEEDS copies MATLAB's reference of it here first).
fields = {'K', 'T', 'step_duration_s', 'accumulation_start_s', 'warmup_s', 'simulation_start_s', 'spectra_n_samples', ...
    'spectra_start_s', 'n_override', 'input_directions', 'input_worst_case', 'input_direction_norm'};
args = {};
for j = 1:numel(fields)
    key = ['local_lyapunov_' fields{j}];
    if ~isfield(cfg, key); continue; end
    value = cfg.(key);
    if strcmp(fields{j}, 'input_worst_case') && isempty(value) && any(strcmp(cfg.local_lyapunov_input_directions, 'worst_case'))
        value = fullfile(run_dir, 'transient_gain', 'transient_gain_data.mat');
    end
    args = [args, {fields{j}, value}]; %#ok<AGROW>
end
args = [args, condition_args(cfg, 'local_lyapunov_'), {'fs', cfg.fs, 'ode_solver', cfg.ode_solver}, tau_d_args(cfg, 'local_lyapunov')];
run_local_lyapunov('preset_name', cfg.local_lyapunov_preset, 'run_mode', cfg.run_mode, 'verbose', cfg.verbose, ...
    'out_dir', fullfile(run_dir, 'local_lyapunov'), args{:});
files = {'local_lyapunov/local_lyapunov_data.mat', 'local_lyapunov/local_lyapunov_spectra.mat'};
D = load(fullfile(run_dir, files{1}), 'results');
lle = struct();
for k = 1:numel(D.results); lle.(D.results(k).name) = D.results(k).topk.LLE; end
expect_stable_lle(plan, lle, 'local_lyapunov');
end

function files = ref_switch_boundary(cfg, run_dir, ~)
% Reads local_lyapunov's spectra file and transient_gain's file of the same plan name (NEEDS).
if isfield(cfg, 'local_lyapunov_conditions'); cfg.run_conditions = cfg.local_lyapunov_conditions; end
stage_plan = switch_boundary_stage_plan(cfg);
run_switch_boundary_stage(cfg, run_dir, stage_plan);
files = {[stage_plan.folder '/switch_boundary_data.mat']};
D = load(fullfile(run_dir, files{1}), 'results');
for k = 1:numel(D.results)
    if ~D.results(k).match.checked
        error('make_rust_import_reference:NotChecked', ['switch_boundary did not check its run against ' ...
            'local_lyapunov''s spectra (%s): the reference would not be of the chain.'], D.results(k).name);
    end
end
end

function args = stage_args(cfg, prefix, names)
% The fields cfg.<prefix><name> that are set, as name-value arguments.
args = {};
for j = 1:numel(names)
    key = [prefix names{j}];
    if isfield(cfg, key); args = [args, {names{j}, cfg.(key)}]; end %#ok<AGROW>
end
end

function args = tau_d_args(cfg, stage)
% The bundle's per-neuron spread of tau_d as the stage's argument (run_all_paper_analyses' tau_d_args): {} when off.
args = stage_tau_d_args(bundle_tau_d_spread(cfg, stage), 'make_rust_import_reference');
end

function args = condition_args(cfg, prefix)
% The stage's conditions: the plan's, else the bundle's run_conditions (run_all_paper_analyses' cond_args).
args = {};
if isfield(cfg, [prefix 'conditions'])
    args = {'conditions', cfg.([prefix 'conditions'])};
elseif isfield(cfg, 'run_conditions') && ~isempty(cfg.run_conditions)
    args = {'conditions', cfg.run_conditions};
end
end

function expect_stable_lle(plan, lle, stage)
% expect.stable of a plan of this group names conditions; each must have lambda_1 < 0 (lle: a struct by name).
if ~isfield(plan.expect, 'stable'); return; end
names = cellstr(plan.expect.stable);
for k = 1:numel(names)
    if ~isfield(lle, names{k})
        error('make_rust_import_reference:Expect', 'expect.stable names %s, which %s did not run.', names{k}, stage);
    end
    if ~(lle.(names{k}) < 0)
        error('make_rust_import_reference:NotStable', ['The plan expects ''%s'' of %s to be stable and MATLAB found ' ...
            'lambda_1 = %+.3f per second.'], names{k}, stage, lle.(names{k}));
    end
end
end

function expect_stable_runs(run_dir, folder, plan)
% expect.stable of an outlier plan names runs by their file name without
% the extension; each must have lambda_1 < 0.
if ~isfield(plan.expect, 'stable'); return; end
names = cellstr(plan.expect.stable);
for k = 1:numel(names)
    file = fullfile(run_dir, folder, [names{k} '.mat']);
    if ~isfile(file)
        error('make_rust_import_reference:Expect', 'expect.stable names %s, which the plan does not run.', names{k});
    end
    L = load(file, 'R');
    if ~(isfield(L.R.lya, 'LLE') && L.R.lya.LLE < 0)
        error('make_rust_import_reference:NotStable', 'The plan expects ''%s'' to be stable and MATLAB did not find lambda_1 < 0.', names{k});
    end
end
end

function needed_fixtures(stages, fixture_root, plan_name, half, run_dir)
% Copy one half ('matlab' or 'rust') of the fixtures of the stages a stage
% reads into its run folder.
for k = 1:numel(stages)
    from = fullfile(fixture_root, stages{k}, plan_name, half);
    if ~isfolder(from)
        error('make_rust_import_reference:Needs', ['The stage reads the files of ''%s'': make that stage''s reference ' ...
            'first (%s is not there).'], stages{k}, from);
    end
    copyfile(from, run_dir);
end
end

%% ------------------------------------------------------------------------
% The stimulation bundle. Its stages take the plan through the stimulation
% bundle's config (ied_stim_config of the plan's mode): rust_plan_cfg lays
% the plan over cfg.sim and cfg.burst_mode_stage, which a main-bundle cfg
% is given first (rust_plan_cfg_ied_stim_blocks, rust_plan_cfg_burst_mode).

function files = ref_ied_stim_blocks(cfg, run_dir, ~)
% ied_stim_blocks ITSELF, called as ied_stim_run calls it (every field of
% cfg.sim as a name-value argument), into run_dir: summary.mat,
% summary.csv, run_settings.mat and one -v7.3 file per block, the signals
% of the whole block in each. KEPT, to hold the fixture to a few hundred
% kB: the three summaries and the block files of the example network (the
% first seed), which are the ones fig_ied_stim_blocks reads; the other
% networks' block files differ from them only in their numbers, which
% summary.mat holds too (the signals apart, which the crate writes for the
% example network only: test_rust_import_ied_stim_blocks says so).
args = namedargs2cell(cfg.sim);
ied_stim_blocks('data_dir', run_dir, args{:});
L = load(fullfile(run_dir, 'summary.mat'), 'rows');
example = L.rows.seed(1);
blocks = L.rows.block(L.rows.seed == example);
files = [{'summary.mat', 'summary.csv', 'run_settings.mat'}, ...
    arrayfun(@(b) sprintf('seed%03d_block%d.mat', example, b), blocks(:)', 'UniformOutput', false)];
end

function files = ref_burst_mode(cfg, run_dir, ~)
% The stage ITSELF on the bundle's config of it: burst_mode_stage_plan,
% run_burst_mode_stage (no pool: its networks run in the client).
stage_plan = burst_mode_stage_plan(cfg.burst_mode_stage);
run_burst_mode_stage(cfg.burst_mode_stage, run_dir, stage_plan);
files = [{[stage_plan.folder '/burst_mode_index.mat']}, strcat([stage_plan.folder '/'], {stage_plan.runs.file})];
end

% The illustrations and numerics group. Neither stage takes its sizes as
% arguments, so each runs as a COPY of its file with one-line edits
% (rust_stage_copy, which requires each edited line to occur exactly once);
% everything else that runs is MATLAB's stage, and the files it writes are
% kept as written.

function files = ref_paper_illustrations(cfg, run_dir, plan)
% run_paper_illustrations' network is the preset's and its run starts at
% -15 s. The copy's two edits read the plan's n_override and T_start
% (rust_plan_cfg_paper_illustrations keeps them on cfg):
%   1. 'T_range',[-15 cfg.illustration_display_window(2)]
%      -> the start cfg.illustration_T_start (-15 when the plan has none);
%   2. after the line that sets the network's noise (j == 1 only),
%      noise_args gains cfg.illustration_size_args: 'n', n, 'indegree',
%      max(2, round(0.2 n)), 'F_tracks_network', true for n_override > 0
%      (local_lyapunov_run_setup's rule), nothing otherwise.
% Kept: both files the stage writes, whole.
if ~isfield(cfg, 'illustration_T_start'); cfg.illustration_T_start = -15; end
cfg.illustration_size_args = {};
if isfield(cfg, 'illustration_n_override') && cfg.illustration_n_override > 0
    n = cfg.illustration_n_override;
    cfg.illustration_size_args = {'n', n, 'indegree', max(2, round(0.2 * n)), 'F_tracks_network', true};
end
noise_line = 'if ~isempty(sigma_u), noise_args={''sigma_u_noise'',sigma_u}; end';
edits = { ...
    '''T_range'',[-15 cfg.illustration_display_window(2)]', ...
    '''T_range'',[cfg.illustration_T_start cfg.illustration_display_window(2)]'; ...
    noise_line, [noise_line '; noise_args=[noise_args, cfg.illustration_size_args];']};
[stage, cleanup] = rust_stage_copy('run_paper_illustrations', edits); %#ok<ASGLU>
stage(cfg, run_dir);
files = {'representative_dynamics/representative_dynamics_data.mat', 'single_neuron/single_neuron_data.mat'};
D = load(fullfile(run_dir, files{1}), 'results');
fprintf('make_rust_import_reference: paper_illustrations: lambda_1 %s\n', strjoin(arrayfun(@(r) sprintf('%s %+.4f', ...
    r.name, r.LLE), D.results, 'UniformOutput', false), ', '));
expect_stable_results(D.results, plan);
end

function files = ref_numerics(cfg, run_dir, plan)
% run_numerics_verification takes no run lengths and no network size. The
% copy's edits are those of the crate's matlab/export_stage_numerics.m:
%   1. after the line that ends the run-mode table, T_free, T_lle,
%      T_noisy, n_small, T_small and max_restarts are the plan's where it
%      names them (from appdata: the copy's arguments block is MATLAB's);
%   2. in build_probe, the name-value pairs of the full network's size
%      ('n', n, 'indegree', max(2, round(0.2 n)), 'F_tracks_network',
%      true) go between the condition's and the call's, so the reduced
%      network's own overrides still come after them;
%   3. in jacobian_trial the state of each check is kept (Jc(k).state):
%      the crate's regression test makes the check again at MATLAB's state
%      (its errors are rounding noise of a central difference, a function
%      of the last bits of the state). A field MATLAB's stage does not
%      write: test_rust_import_numerics excludes it by name.
% The stage's own arguments (conditions, trials, Jacobian states) are
% passed as arguments. No pool: with the session's allocation 0 its parfor
% loops run serially in the client.
sizes = struct();
for f = {'T_free', 'T_lle', 'T_noisy', 'n_small', 'T_small', 'max_restarts'}
    if isfield(cfg, ['numerics_' f{1}]); sizes.(f{1}) = cfg.(['numerics_' f{1}]); end
end
model_args = {};
if isfield(cfg, 'numerics_n_override') && cfg.numerics_n_override > 0
    n = cfg.numerics_n_override;
    model_args = {'n', n, 'indegree', max(2, round(0.2 * n)), 'F_tracks_network', true};
end
setappdata(0, 'rust_numerics_sizes', sizes);
setappdata(0, 'rust_numerics_model_args', model_args);
clear_appdata = onCleanup(@() cellfun(@(k) rmappdata(0, k), {'rust_numerics_sizes', 'rust_numerics_model_args'}));
size_line = 'if cfg.n_jac_time_points > 0; n_jac_time_points = cfg.n_jac_time_points; end';
take = ['ov = getappdata(0, ''rust_numerics_sizes'');' newline ...
    'if isfield(ov, ''T_free''); T_free = ov.T_free; end; if isfield(ov, ''T_lle''); T_lle = ov.T_lle; end; ' ...
    'if isfield(ov, ''T_noisy''); T_noisy = ov.T_noisy; end; if isfield(ov, ''n_small''); n_small = ov.n_small; end; ' ...
    'if isfield(ov, ''T_small''); T_small = ov.T_small; end; ' ...
    'if isfield(ov, ''max_restarts''); max_restarts = ov.max_restarts; end'];
probe_line = 'args  = [struct2namevalue(preset), struct2namevalue(cond), varargin];';
edits = { ...
    size_line, [size_line newline take]; ...
    probe_line, strrep(probe_line, 'varargin]', 'getappdata(0, ''rust_numerics_model_args''), varargin]'); ...
    'Jc(k).seconds = toc(t0);', ['Jc(k).seconds = toc(t0);' newline '    Jc(k).state = S'';']};
[stage, cleanup] = rust_stage_copy('run_numerics_verification', edits); %#ok<ASGLU>
conditions = bundle_run_conditions(cfg);
if isfield(cfg, 'numerics_conditions'); conditions = cfg.numerics_conditions; end
args = {};
for f = {'n_trials_reshoot', 'n_trials_lle', 'n_jac_time_points'}
    if isfield(cfg, ['numerics_' f{1}]); args = [args, {f{1}, cfg.(['numerics_' f{1}])}]; end %#ok<AGROW>
end
stage('preset_name', cfg.preset_name, 'run_mode', cfg.run_mode, 'verbose', cfg.verbose, ...
    'out_dir', fullfile(run_dir, 'numerics_verification'), 'conditions', conditions, args{:});
files = {'numerics_verification/numerics_verification_data.mat'};
D = load(fullfile(run_dir, files{1}), 'results');
for i = 1:numel(D.results)
    S = D.results(i).summary;
    fprintf('make_rust_import_reference: numerics: %s lambda_1 ode45 %s, reduced %s\n', D.results(i).name, ...
        mat2str(S.lle_ode45, 4), mat2str(S.qr_benettin, 4));
end
if isfield(plan.expect, 'stable')
    error('make_rust_import_reference:Expect', ['numerics classes each trial by what MATLAB found (lambda_1 < 0 or ' ...
        'not), as the crate''s test does: its plan names no stable run.']);
end
end

function expect_stable_results(results, plan)
% expect.stable of paper_illustrations names conditions of the network.
if ~isfield(plan.expect, 'stable'); return; end
names = cellstr(plan.expect.stable);
missing = setdiff(names, {results.name});
if ~isempty(missing)
    error('make_rust_import_reference:Expect', 'expect.stable names %s, which the plan does not run.', strjoin(missing, ', '));
end
for k = 1:numel(results)
    if ismember(results(k).name, names) && ~(results(k).LLE < 0)
        error('make_rust_import_reference:NotStable', 'The plan expects ''%s'' to be stable and MATLAB found lambda_1 = %+.3f.', ...
            results(k).name, results(k).LLE);
    end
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

function files = ref_memory_capacity(cfg, run_dir, plan) %#ok<INUSD>
[solver, conditions] = memory_stage_args(cfg);
tau_d = tau_d_args(cfg, 'memory_capacity');   % {} when off
mat = rust_import_ref_memory_capacity(run_dir, 'preset_name', cfg.mc_preset, 'run_mode', cfg.run_mode, ...
    'conditions', conditions, 'ode_solver', solver, 'lean', memory_lean(cfg), 'fs', cfg.fs, ...
    'plan', cfg.rust_plan.memory_capacity, tau_d{:});
[~, name, ext] = fileparts(mat);
files = {['memory_capacity/' name ext]};
end

function files = ref_mc_example(cfg, run_dir, plan) %#ok<INUSD>
[solver, conditions] = memory_stage_args(cfg);
tau_d = tau_d_args(cfg, 'mc_example');   % {} when off
rust_import_ref_mc_example(fullfile(run_dir, 'mc_example'), 'preset_name', cfg.mc_preset, 'run_mode', cfg.run_mode, ...
    'conditions', conditions, 'ode_solver', solver, 'lean', memory_lean(cfg), 'fs', cfg.fs, ...
    'plan', cfg.rust_plan.mc_example, tau_d{:});
files = {'mc_example/mc_example_data.mat'};
end

function files = ref_mc_gain_sweep(cfg, run_dir, plan)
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
