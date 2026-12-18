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
% THE UNIT OF A MEASURE (a stage's unit_one, below). The crate holds a
% sweep's MEASURE_STABLE and MEASURE_CHAOTIC relative to the LARGER OF THE
% VALUE AND 1 (per second, or a share): a measure of a job is a rate of
% order one, and some are zero up to rounding (the gap between two equal
% exponents of a silent network: 1.8e-15 on one side, 0 on the other). The
% tier's rule takes the leaf's own magnitude as the unit, under which such
% a scalar differs by a hundred percent of itself. For the classes a stage
% names in unit_one, rust_import_compare therefore also passes a leaf whose
% largest absolute difference is within the class's tolerance: the crate's
% rule, for a leaf smaller than 1. It is the same number, 1e-9 or 1e-6, of
% the same unit as in the crate's own test of the stage; a leaf larger than
% 1 is unaffected, and so is every stage that does not name the class.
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
%   unit_one  (optional) cell of class names measured against the larger
%             of the value and 1 (above). The sweeps name their measures.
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
STAGES = struct('concept_examples', @concept_examples, 'sweeps', @sweeps, 'uncoupled_reference', @uncoupled_reference);
% The outlier group. Its classes, by the crate's names and values (src/tolerance.rs; tests/regression/ospec.rs
% says which quantity of a run is of which):
%   MEASURE_STABLE   1e-9   a gain, a rate, a radius, a statistic of those, of a run with lambda_1 < 0
%   MEASURE_CHAOTIC  1e-6   the same, and an eigenvalue, of a run that does not contract
%   EIGENVECTOR      1e-6   a number read off an eigenvector of a nonsymmetric matrix (an overlap, a share, a
%                           participation), and an entry of such a vector once its phase is MATLAB's
%   SINGLE_KEPT      1e-6   a number MATLAB keeps in single precision
%   RADIAL_THEORY    1e-8   a share of eigenvalues given by the radial law (a fixed-point iteration to 1e-10)
%   ROOT_RESIDUAL    1e-8   a residual of the frequency response's checks that is zero at a root
P.class.MEASURE_STABLE = 1e-9;
P.class.MEASURE_CHAOTIC = 1e-6;
P.class.EIGENVECTOR = 1e-6;
P.class.SINGLE_KEPT = 1e-6;
P.class.RADIAL_THEORY = 1e-8;
P.class.ROOT_RESIDUAL = 1e-8;
P.class.GRID_POINT = 1e-12;       % a point of a grid both sides make for themselves (logspace): rounding, and no more
% A run file of either outlier stage (the variable R), by whether MATLAB found the run to contract; the two
% indexes; the two stages that read outlier_spectra's file.
STAGES.outlier_run_stable = @() outlier_run(true);
STAGES.outlier_run_chaotic = @() outlier_run(false);
STAGES.outlier_spectra = @outlier_spectra_index;
STAGES.outlier_structures = @outlier_structures_index;
STAGES.eigenvalue_density = @eigenvalue_density;
STAGES.frequency_response = @frequency_response;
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
S.unit_one = {'MEASURE_STABLE', 'MEASURE_CHAOTIC'};
S.excluded = { ...
    '\.run_duration$', 'the wall time of a job'; ...
    '\.(analysis_start_time|analysis_completed)$', 'when the run began and ended'; ...
    '\.output_dir$', 'where the run folder is'; ...
    '\.orth_defect_max$', ['the rounding left by a QR factorization, the routine''s and not the model''s (MATLAB''s ' ...
        'Householder and the crate''s differ, both a few 1e-15): the tests hold each side''s below 1e-12 instead']};
end

%% ------------------------------------------------------------------------
% The outlier group.

function S = outlier_run(stable)
% One run of outlier_spectra or outlier_structures: R, as ospec_load_run documents it, after
% rust_import_ospec_align (spectra in MATLAB's order, eigenvectors in MATLAB's phase). A run MATLAB found to
% contract (lambda_1 < 0) is held to the stable classes; any other to the chaotic ones, where a state, a measure
% and an eigenvalue of the frozen-gain matrix are all functions of a trajectory that has parted at 1e-6.
if stable
    state = 'STATE_STABLE'; measure = 'MEASURE_STABLE'; eigenvalue = 'EIGENVALUE';
else
    state = 'STATE_CHAOTIC'; measure = 'MEASURE_CHAOTIC'; eigenvalue = 'MEASURE_CHAOTIC';
end
S.classes = { ...
    ... % Kept in single precision by MATLAB: the eigenvectors of the rightmost modes, the dense spectra.
    '^R\.V_top$', 'SINGLE_KEPT'; ...
    '^R\.dense\(\d+\)\.(lam|ov|xfrac)$', 'SINGLE_KEPT'; ...
    ... % The states at the calibration times.
    '^R\.cal\.S$', state; ...
    ... % Read off eigenvectors: coherences, participations, shares, overlaps, the mode's carriers.
    '^R\.(coh)$', 'EIGENVECTOR'; ...
    '^R\.full\.(xfrac|pr|coh)$', 'EIGENVECTOR'; ...
    '^R\.ref\.(r0|l0|p|pr|coh|cond|p_type)$', 'EIGENVECTOR'; ...
    '^R\.mode\.(ov|lam_pred|shift_pred|gain_w|gain_ratio|on_top|on_rest|gain_top|gain_rest)$', 'EIGENVECTOR'; ...
    '^R\.dense\(\d+\)\.(cont_ov|cont_xfrac|mode_ov_M|mode_cont_ov|mode_cont_xfrac)$', 'EIGENVECTOR'; ...
    ... % Eigenvalues: of the frozen-gain matrix and its nulls, of W, of the full Jacobian, of the block means.
    '^R\.(ev_top|re_keep|abs_keep|K_eig)$', eigenvalue; ...
    '^R\.cal\.(ev_M|ev_uniform)$', eigenvalue; ...
    '^R\.null\(\d+\)\.(ev_M|ev_null|ev_uniform|null_re|null_abs|q95_re|q95_abs|med_re|med_abs|obs_re|shuf_re|typemean_re|uniform_re|uniform_mean_re)$', eigenvalue; ...
    '^R\.full\.(lam|net|abscissa|bound|kin_edge)$', eigenvalue; ...
    '^R\.dense\(\d+\)\.(net|abscissa|kin_edge|cont|lam1_M|rate1_M|mode_lam_M|mode_cont)$', eigenvalue; ...
    '^R\.mode\.(lam|lam_right|shift_obs)$', eigenvalue; ...
    '^R\.ref\.(lam0|ev_W|target_value|R_struct|bulk_ratio|re_ratio)$', 'EIGENVALUE'; ...
    '^R\.structural\.(K_eig_realized|lambda_O|R|R_realized)$', 'EIGENVALUE'; ...
    ... % Gains, rates, radii and what is computed from them; the Lyapunov summary.
    '^R\.(R_eff|K_eff|dbar|drms|rate|frac_on|rate_top|ratio_theory|kappa|kappa_abs|agree_re|agree_abs|res)$', measure; ...
    '^R\.cal\.(gain|gain_route|slope|u|rate|R_eff)$', measure; ...
    '^R\.null\(\d+\)\.(R_eff|obs_pct_in_shuffle)$', measure; ...
    '^R\.mode\.(d_rms|d_mean)$', measure; ...
    '^R\.lya\.', measure};
S.spectra = {};                                 % rust_import_ospec_align orders them, with what is carried along
S.excluded = { ...
    '^R\.(net|net_args|added|build|opts)(\.|\{|#|$)', ['the records MATLAB rebuilds a model from (name-value cells, the ' ...
        'options of ospec_run with a machine''s path): the crate rebuilds from the name, the condition and the ' ...
        'seeds and writes none; no figure reads them']; ...
    '^R\.seconds\.', 'wall-clock time of a pass: a property of the run that made the file'; ...
    '^R\.(dense\(\d+\)|full)\.seconds$', 'wall-clock time per state: a property of the run that made the file'; ...
    '^R\.structural\.mu_tilde_relative$', ['the block means the name asks for, a setting of the network that the ' ...
        'crate holds in its configuration and does not write; no figure reads it']; ...
    '^R\.lya\.(local_rate_lead|t_lya_lead)$', ['the series of the leading local rate: the crate keeps the summary of ' ...
        'the Lyapunov estimate in a run''s record and not the series; no figure reads it']};
end

function S = outlier_spectra_index()
% ospec_index.mat of outlier_spectra: runs (the table, compared as a struct of columns) and settings.
S.classes = cell(0, 2);
S.spectra = {};
S.excluded = index_excluded();
end

function S = outlier_structures_index()
% ostruct_index.mat (runs_table, checks, settings, networks) and the folder's ospec_index.mat (runs, settings).
S.classes = { ...
    '^checks\.(lam0_re_R|lam0_im_R|expect_re|expect_im|rel_err|R_struct|R_theory)$', 'EIGENVALUE'; ...
    '^checks\.(coh|pr|cond)$', 'EIGENVECTOR'};
S.spectra = {};
S.excluded = index_excluded();
end

function X = index_excluded()
X = { ...
    '(^|\.)runs\.seconds$', ['the wall-clock time of each run: a property of the run that made the file (the crate ' ...
        'times its passes, R.seconds, and the importer writes NaN here)']; ...
    '(^|\.)settings\.(chunk_s|verbose|n_workers|minutes)$', ['a property of a MATLAB run (the seconds integrated per ' ...
        'piece, how much was printed, the pool, the time taken), which the crate has no counterpart of and the ' ...
        'importer does not write']};
end

function S = eigenvalue_density()
% eigenvalue_density_data.mat: runs, networks, settings.
S.classes = { ...
    '^runs\(\d+\)\.(R_eff|R_eff_saved|R_eff_example|p0|cv_nz|pr|mean_gain|rms_gain|gain_by_type|lambda_1)$', 'MEASURE_CHAOTIC'; ...
    '^runs\(\d+\)\.gains$', 'SINGLE_KEPT'; ...
    '^runs\(\d+\)\.(cdf_theory|dens_theory|theory_gap|m_theory)$', 'RADIAL_THEORY'; ...
    '^runs\(\d+\)\.(m_M|m_null|m_uniform|m_unigain)$', 'MEASURE_CHAOTIC'; ...
    '^runs\(\d+\)\.ev_example$', 'MEASURE_CHAOTIC'; ...
    '^networks\(\d+\)\.(s2|mu|R_struct)$', 'WEIGHT'; ...
    '^networks\(\d+\)\.harris\.', 'WEIGHT'};
S.spectra = {'^runs\(\d+\)\.ev_example$'};
S.excluded = { ...
    '^runs\(\d+\)\.(seconds|file)$', 'the wall-clock time of a run and the path of the file it read: properties of the run'; ...
    '^settings\.(seconds|seconds_per_run|created|input_index)$', 'wall-clock times, the date and a machine''s path: properties of the run'};
end

function S = frequency_response()
% frequency_response_data.mat: settings, runs, matched.
S.classes = { ...
    '^runs\(\d+\)\.(R\.|R_inf|R_zero\.|max_re|max_re_inf|edge|K_eig|K_inf|K_zero|cont)', 'MEASURE_CHAOTIC'; ...
    '^runs\(\d+\)\.pop\.', 'MEASURE_CHAOTIC'; ...
    '^runs\(\d+\)\.structural\.', 'EIGENVALUE'; ...
    '^runs\(\d+\)\.plane\(\d+\)\.(lam|R)$', 'SINGLE_KEPT'; ...
    '^runs\(\d+\)\.plane\(\d+\)\.(abscissa|R_inf|edge|cont|root|K_inf1)$', 'MEASURE_CHAOTIC'; ...
    '^runs\(\d+\)\.exact\(\d+\)\.(abscissa|z)$', 'MEASURE_CHAOTIC'; ...
    '^runs\(\d+\)\.single\(\d+\)\.', 'MEASURE_CHAOTIC'; ...
    '^matched\(\d+\)\.G\.', 'SINGLE_KEPT'; ...
    ... % The frequency grids: logspace on each side (MATLAB's 10.^x and the crate's powf differ in a last place).
    '^settings\.(f|f_single)$', 'GRID_POINT'; ...
    '^(runs|matched)\(\d+\)\.f$', 'GRID_POINT'; ...
    ... % The distance of a tested eigenvalue from the slow blocks' own; the residuals above 1e-8 on either side.
    '^runs\(\d+\)\.exact\(\d+\)\.(dslow|sigma|eigd|closed_diff|offdiag)$', 'MEASURE_CHAOTIC'; ...
    '^matched\(\d+\)\.(F|G0\.)', 'MEASURE_CHAOTIC'};
S.spectra = {};                                 % rust_import_fresp_align orders them, column by column
S.excluded = { ...
    '^runs\(\d+\)\.seconds\.', 'wall-clock time of a part of a run: a property of the run'; ...
    '^runs\(\d+\)\.exact\(\d+\)\.seconds$', 'wall-clock time of a check: a property of the run'; ...
    '^settings\.(seconds|input)$', 'the wall-clock time and a machine''s path: properties of the run'};
end
