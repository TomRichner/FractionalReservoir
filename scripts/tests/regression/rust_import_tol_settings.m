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
% The crate measures some classes against max(|value|, 1) and this tier
% against the leaf's largest magnitude; for the leaves below the two differ
% by less than a factor of ten either way, far inside the margins seen
% (differences of 1e-15 to 1e-12).
%
% A STAGE'S ROWS (P.stage.<name>):
%   classes   n x 2 cell {pattern, class}: a leaf whose key matches the
%             regular expression takes that class's tolerance (first match
%             wins). The class 'STATE' is STATE_STABLE under a run the plan
%             expects to be stable and STATE_CHAOTIC under any other;
%             rust_import_compare is told which runs are stable. A STATE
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
P.class = struct('STATE_STABLE', 1e-9, 'STATE_CHAOTIC', 1e-6, 'EXPONENT', 1e-9, 'WEIGHT', 1e-12, 'EIGENVALUE', 1e-9);
STAGES = struct('concept_examples', @concept_examples);
% The memory stages: their classes, with the crate's values (tests/regression.rs).
%   READOUT_SCORE    1e-6   a score of a ridge readout (R^2, memory capacity)
%                           and what is computed from scores; the readout is
%                           a regularized least-squares solve of the run's
%                           states, which the two sides factor differently
%   HORIZON          1e-12  a memory horizon: a delay of the grid, none but
%                           the grid's rounding
%   MEASURE_STABLE   1e-9   a mean rate of a run that contracts
%   RATIO_OF_COUNTS  1e-12  a count, or a ratio of two counts (a p-value of
%                           an exact or drawn sign-flip test, a share of
%                           neurons)
P.class.READOUT_SCORE = 1e-6;
P.class.HORIZON = 1e-12;
P.class.MEASURE_STABLE = 1e-9;
P.class.RATIO_OF_COUNTS = 1e-12;
STAGES.memory_capacity = @memory_capacity;
STAGES.mc_example = @mc_example;
STAGES.mc_gain_sweep = @mc_gain_sweep;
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

%% ------------------------------------------------------------------------
% The memory stages. A pattern that names a field that may hold a cell or a
% struct ends in (\.|\(|\{|#|$), so that it covers what lies below it and
% its #size (alternatives, not a bracket set: see rust_import_compare).

function S = memory_capacity()
% MC_<time>_trials<N>_results.mat: results_all (run_memory_capacity).
S.classes = { ...
    ... % Scores of the readout, and the statistics of the scores over the trials (bootstrap intervals
    ... % included: the same draws on both sides, of numbers that agree to a score's tolerance).
    '^results_all\.(MC_trials|R2_trials)$', 'READOUT_SCORE'; ...
    '^results_all\.summary\.(MC_mean|MC_sem|R2_mean)$', 'READOUT_SCORE'; ...
    '^results_all\.summary\.(MC_ci95|R2_ci95)\.(lo|hi)$', 'READOUT_SCORE'; ...
    '^results_all\.summary\.stats\(\d+\)\.(mean_diff|cohens_dz)$', 'READOUT_SCORE'; ...
    '^results_all\.summary\.stats\(\d+\)\.p_perm$', 'RATIO_OF_COUNTS'; ...
    ... % The horizons: delays of the grid, and their means, spreads and intervals.
    '^results_all\.H_trials$', 'HORIZON'; ...
    '^results_all\.summary\.(H_mean|H_sem)$', 'HORIZON'; ...
    '^results_all\.summary\.H_ci95\.(lo|hi)$', 'HORIZON'};
S.spectra = {};
S.excluded = { ...
    '^results_all\.(run_tag|timestamp)$', ['the time MATLAB''s stage saved (and the file''s name carries): a ' ...
        'property of the run; the importer takes the crate''s file''s time']; ...
    '^results_all\.settings\.(f|tau_d|S_c|S_a|activation|std_zero_floor|cell_type_names|c|tau_a|synapse_config)(\.|\(|\{|#|$)', ...
        ['the probe reservoir''s description of the preset (MATLAB''s object properties), which the crate''s ' ...
        'file names by preset_name and does not restate; no figure reads it']};
end

function S = mc_example()
% mc_example_data.mat (run_memory_capacity_example).
S.classes = { ...
    '^results\{\d+\}\.predictions\(\d+\)\.y_pred$', 'READOUT_SCORE'; ...
    '^results\{\d+\}\.(R2_d|MC)$', 'READOUT_SCORE'; ...
    '^(MC|R2\{\d+\})$', 'READOUT_SCORE'};
S.spectra = {};
S.excluded = { ...
    '^(base_args|condition_args)(\.|\(|\{|#|$)', ['the name-value cells of the whole preset and of each ' ...
        'condition that MATLAB''s stage was built from; the crate''s file names the preset (settings.preset_name) ' ...
        'and the conditions instead, and no figure reads them']};
end

function S = mc_gain_sweep()
% mc_gain_sweep_<grid>/mc_gain_sweep/mc_gain_sweep_results.mat, per grid: T and settings
% (run_mc_gain_sweep_set). The test compares T column by column (<grid>.T.<column>).
S.classes = { ...
    '\.T\.(mc_total|R2_delay)$', 'READOUT_SCORE'; ...
    '\.T\.horizon$', 'HORIZON'; ...
    '\.T\.(lle_input|lle_noinput)$', 'EXPONENT'; ...
    '\.T\.(rate_E|rate_I)$', 'MEASURE_STABLE'; ...
    '\.T\.(frac_pinned|frac_silent)$', 'RATIO_OF_COUNTS'};
S.spectra = {};
S.excluded = { ...
    '\.T\.seconds$', 'the wall time of a run: a property of the machine'; ...
    '\.settings\.(n_run|n_workers|minutes|git)(\.|\(|\{|#|$)', ['how MATLAB''s run was made (jobs run in that ' ...
        'call, workers, minutes, its commit), not what it found']};
end
