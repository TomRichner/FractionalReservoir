function P = rust_import_tol_settings(stage)
%RUST_IMPORT_TOL_SETTINGS The Rust-against-MATLAB profile of the tolerance tier: how close an imported Rust stage must be to MATLAB's own, in one place.
%
%   P = rust_import_tol_settings()          the classes, and every stage's rows
%   P = rust_import_tol_settings(stage)     P.stage is that stage's alone
%
% WHAT IS COMPARED. test_rust_import_<stage> imports the crate's file for a
% plan (import_rust_run) and compares the result with the .mat MATLAB's own
% stage wrote for the same plan, EVERY LEAF, through regression_tol_compare
% and its rule (regression_tol_settings: an element passes when it moved
% by no more than rtol times the largest magnitude in its leaf). This file
% holds what that comparison is given: the tolerance of each leaf, and the
% leaves left out.
%
% THE RULE OF THIS PROFILE: A LEAF IS COMPARED EXACTLY UNLESS A ROW BELOW
% GIVES IT A CLASS. Text, sizes, classes, integers and logicals are exact
% in any case; so is every floating-point leaf no row names (a setting, a
% seed, a count, an index, a share of samples, a time grid). A new field of
% a stage therefore fails until someone has said what it is.
%
% THE CLASSES (P.class) mirror, by name and value, the named constants at
% the top of the crate's tests/regression.rs (FractionalReservoirRust),
% where each has its reason at length; the crate's own tests hold its
% stages to MATLAB's by the same numbers. The two sides cannot agree to the
% bit: MATLAB's exp, log, eig and QR and the crate's differ in the last
% place, and what a class allows is that difference carried through the
% computation, and no more. A class is added here when a stage's importer
% first needs it, with the crate's value. NONE IS WIDENED TO MAKE A CASE
% PASS: a failure is a defect to look for first (in the crate's port, in
% the importer, in the plan), as with every tolerance of the tier.
%
%   STATE_STABLE   1e-9   a state, a rate or a mean of them over a run with
%                         lambda_1 < 0: a rounding difference decays
%   STATE_CHAOTIC  1e-6   the same of a run of a few seconds that does not
%                         contract (or was not checked to): a difference
%                         grows as exp(lambda_1 t)
%   EXPONENT       1e-9   a Lyapunov exponent
%   WEIGHT         1e-12  a weight, or a mean, variance, density or radius
%                         computed from a block of weights
%   EIGENVALUE     1e-9   an eigenvalue of a nonsymmetric matrix, relative
%                         to the extent of its spectrum (the leaf's largest
%                         modulus, which is this tier's rule)
%   MEASURE_STABLE  1e-9  a measure a sweep keeps of a job that contracts
%                         (lambda_1 < 0 in MATLAB): an exponent, a function
%                         of the spectrum, a share of the leading vector, a
%                         mean rate, a local rate; and a median or extreme
%                         of those over jobs
%   MEASURE_CHAOTIC 1e-6  the same of a job that does not contract: the
%                         sweeps cross into chaos, and over the 4 s of a
%                         tiny job a rounding difference grows by
%                         exp(4 lambda_1)
%   RATIO_OF_COUNTS 1e-12 a ratio of two counts (the share of intervals
%                         with a positive local rate, the mean length of
%                         its positive runs)
%   GRID_TIME      1e-9   a time of a grid formed by two arithmetics (the
%                         start of each interval of the Lyapunov window)
% The crate measures some classes against max(|value|, 1) and this tier
% against the leaf's largest magnitude; for the leaves below the two differ
% by less than a factor of ten either way, far inside the margins seen
% (differences of 1e-15 to 1e-12).
%
% THE UNIT OF A MEASURE (P.unit_one). The crate holds MEASURE_STABLE and
% MEASURE_CHAOTIC relative to the LARGER OF THE VALUE AND 1 (per second, or
% a share): a measure of a job is a rate of order one, and some are zero up
% to rounding (the gap between two equal exponents of a silent network:
% 1.8e-15 on one side, 0 on the other). The tier's rule takes the leaf's
% own magnitude as the unit, under which such a scalar differs by a hundred
% percent of itself. For the classes named in unit_one, rust_import_compare
% therefore also passes a leaf whose largest absolute difference is within
% the class's tolerance: the crate's rule, for a leaf smaller than 1. It is
% the same number, 1e-9 or 1e-6, of the same unit as in the crate's own
% test; a leaf larger than 1 is unaffected.
%
% A STAGE'S ROWS (P.stage.<name>):
%   classes   n x 2 cell {pattern, class}: a leaf whose key matches the
%             regular expression takes that class's tolerance (first match
%             wins). The class 'STATE' is STATE_STABLE under a run the plan
%             expects to be stable and STATE_CHAOTIC under any other;
%             rust_import_compare is told which runs are stable. The class
%             'MEASURE' is split the same way, by job (MEASURE_STABLE,
%             MEASURE_CHAOTIC). A STATE
%             pattern begins at a field ('\.x_trace$'), so that it can be
%             read below a run's key.
%   spectra   cell of patterns: leaves that are the eigenvalues of one
%             matrix. Two correct routines return them in different orders,
%             so the imported ones are matched to MATLAB's, nearest first,
%             before the comparison (they are compared as a set).
%   excluded  n x 2 cell {pattern, reason}: leaves that are a property of
%             the run that made the file, not a result. Not compared,
%             whichever side has them; counted and printed with the reason.
% Keys are regression_tol_compare's: 'examples(2).sample.W',
% 'kicked.kick.idx', 'settings.T'.
%
% A STAGE ADDS ITS ROWS in a local function below and one line of STAGES.
%
% See also: rust_import_compare, regression_tol_compare, regression_tol_settings,
%           import_rust_run

P = struct();
P.class = struct('STATE_STABLE', 1e-9, 'STATE_CHAOTIC', 1e-6, 'EXPONENT', 1e-9, 'WEIGHT', 1e-12, 'EIGENVALUE', 1e-9, ...
    'MEASURE_STABLE', 1e-9, 'MEASURE_CHAOTIC', 1e-6, 'RATIO_OF_COUNTS', 1e-12, 'GRID_TIME', 1e-9);
P.unit_one = {'MEASURE_STABLE', 'MEASURE_CHAOTIC'};
STAGES = struct('concept_examples', @concept_examples, 'sweeps', @sweeps, 'uncoupled_reference', @uncoupled_reference);
if nargin > 0
    if ~isfield(STAGES, stage)
        error('rust_import_tol_settings:NoStage', 'No rows for the stage ''%s'' (it has %s).', stage, ...
            strjoin(fieldnames(STAGES)', ', '));
    end
    P.stage = STAGES.(stage)();
else
    names = fieldnames(STAGES);
    for k = 1:numel(names); P.stage.(names{k}) = STAGES.(names{k})(); end
end
end

%% ------------------------------------------------------------------------
function S = concept_examples()
% concept_examples.mat: examples, gallery, kicked, settings (cx_load).
S.classes = { ...
    ... % The run of an example and of the kicked run: kept traces, population rates, their late means.
    '\.(x_trace|rate_trace|rate_E|rate_I|mean_rate_E|mean_rate_I|x_sd)$', 'STATE'; ...
    '\.LLE$', 'EXPONENT'; ...
    ... % The equal-gain spectrum, the structural mean matrix's eigenvalues, the rightmost eigenvalue.
    '\.(ev|K_eig_rate|rightmost)$', 'EIGENVALUE'; ...
    ... % The weights and what is computed from blocks of them (a low-rank addition passes through a QR
    ... % and two matrix products); the setpoints of the kept neurons.
    ['\.(alpha|tau_d|center|R_struct|R_rate|R_theory_rate|mu|s2|density|nz_mean|nz_sd|K_struct|lowrank_rate|' ...
        'S_c_trace)$'], 'WEIGHT'; ...
    '\.sample\.(W|density|density_all|block_mean|block_sd)$', 'WEIGHT'; ...
    '\.added_part\.(W|base_W|delta_mu|max_abs)$', 'WEIGHT'};
S.spectra = {'\.ev$', '\.K_eig_rate$'};
S.excluded = { ...
    '^settings\.verbose$', ['how much MATLAB''s stage printed (cfg.verbose): a property of the run, which the ' ...
        'crate has no counterpart of and the importer does not write']};
end

function S = sweeps()
% One struct per sweep folder (rust_import_psa_tree: psa, the object as its
% saveobj struct; summary; results_<condition>; tau_levels) and
% run_manifest. A job is results.<condition>{config_idx}.
S = psa_rows();
S.excluded = [S.excluded; { ...
    ... % run_manifest.mat: what import_rust_run records of a Rust run, and what run_all_analyses records of MATLAB's.
    '^run_manifest\.(backend|rust_commit|rust_version|rust_plan|importer_commit)$', ['what made an imported folder ' ...
        '(the crate, its plan, the importer): MATLAB''s own manifest has no such field']; ...
    '^run_manifest\.(git_commit|git_commit_short|git_branch|git_dirty|matlab_version|timestamp|master_save_figs)$', ...
        'a property of the run that made the file (its checkout, release, date, whether figures were saved)'; ...
    '^run_manifest\.(activation|S_a|S_c|fs|ode_solver)$', ['MATLAB''s manifest repeats these of the preset and the ' ...
        'bundle; no figure reads them and import_rust_run writes only what the crate recorded']; ...
    '^run_manifest\.conditions_run', ['the bundle''s conditions: from bundle.json, which a folder of single stages ' ...
        '(fracres stage) does not have. test_rust_import_figures draws from a bundle and needs them']; ...
    '^run_manifest\.(sweeps_run|sweeps_skipped)', ['the reference''s manifest was written by run_all_analyses called ' ...
        'with no sweep (its sweeps take no sizes; make_rust_import_reference), which it records']}];
end

function S = uncoupled_reference()
% data: uncoupled_reference_data.mat (ref, settings); sweep: the stage's
% ParamSpaceAnalysis2 folder.
S = psa_rows();
S.classes = [S.classes; { ...
    ... % ref: per run (with lead_frac_x and mean_rate, classed with the jobs' above) and per gain.
    '\.(lambda_1|lambda_1_median|lambda_1_min|lambda_1_max|reference)$', 'MEASURE'}];
S.excluded = [S.excluded; { ...
    '^data\.settings\.psa_dir$', 'where the sweep''s folder is: a path of the run'; ...
    '^data\.settings\.minutes$', ['how long MATLAB''s stage took: a property of the run, which the importer does not ' ...
        'write']}];
end

function S = psa_rows()
% The leaves of a ParamSpaceAnalysis2 folder. The grid, the levels, the
% order of the points, the seeds, the conditions and the model defaults are
% made by MATLAB's code on both sides and are EXACT (no row); what the
% crate computed is each job's result.
S.classes = { ...
    ['\.(LLE|lambda_2|lambda_gap|h_KS_bits|D_KY|cond_max|lambda_1_drift|p95_finite_0p2s|lead_frac_x|lead_frac_sfa|' ...
        'lead_frac_std|lead_frac_stf|mean_rate|mean_synaptic_output|local_rate_lead)$'], 'MEASURE'; ...
    '\.(frac_local_positive|mean_positive_excursion_s)$', 'RATIO_OF_COUNTS'; ...
    '\.t_lya_lead$', 'GRID_TIME'};
S.spectra = {};
S.excluded = { ...
    '\.run_duration$', 'the wall time of a job'; ...
    '\.(analysis_start_time|analysis_completed)$', 'when the run began and ended'; ...
    '\.output_dir$', 'where the run folder is'; ...
    '\.orth_defect_max$', ['the rounding left by a QR factorization, the routine''s and not the model''s (MATLAB''s ' ...
        'Householder and the crate''s differ, both a few 1e-15): the tests hold each side''s below 1e-12 instead']};
end
