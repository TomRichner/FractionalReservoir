function C = cx_load(run_dir, data_file, who)
%CX_LOAD What the concept_examples stage saved, from a run directory or the file itself.
%
%   C = cx_load(run_dir)
%   C = cx_load('', data_file)
%   C = cx_load(run_dir, '', who)     who names the caller in the error
%
%   C.examples   1 x m struct, one per column of Figure 1A
%   C.gallery    1 x k struct, the structures of S3 (may be empty)
%   C.settings   the stage's plan without its lists
%   C.kicked     the kicked run of one example (below), or [] when the
%                file has none (written before 2026-12-01, or kick_example
%                'none')
%   C.file       the file read
%
% FIELDS OF EVERY NETWORK (both lists)
%   key, name, label, target, level_of_chaos, seed, n, n_E, n_I, alpha,
%   tau_d
%   ev           n x 1 complex: (eig(W) - 1) / tau_d, the Jacobian's
%                eigenvalues with every gain 1, in 1/s
%   center       -1 / tau_d; R_rate = R_struct / tau_d, the bulk circle;
%                R_theory_rate, the class's ensemble radius over tau_d
%   rightmost    the eigenvalue with the largest real part (1/s)
%   mu, s2       realized block mean and variance, zeros included
%                (post, pre)
%   density, nz_mean, nz_sd   per block: fraction of nonzero entries, and
%                mean and SD of the nonzero entries
%   K_struct, K_eig_rate      the structural mean matrix and its
%                eigenvalues as rates
%   lowrank_rate where the added low-rank structure was built to put its
%                eigenvalue (1/s; NaN when nothing was added)
%   sample       weight_image_sample's struct (W, idx, type, density, ...)
%   added_part   what the structure added to the balanced matrix of its own
%                draw, from the construction (run_concept_examples_stage):
%                kind ('none', 'blockmean', 'lowrank'), W (the added matrix
%                on the piece's neurons), base_W (the balanced matrix on
%                them, sample.W - W), delta_mu (2 x 2, post x pre: the shift
%                of every connection of a block), max_abs (over the whole
%                network). Files written before 2026-11-22 lack it.
% AND OF EVERY EXAMPLE
%   t (1 x nt), trace_idx, trace_type (1 E, 2 I), x_trace, rate_trace,
%   S_c_trace, S_a, activation, rate_E, rate_I (population means over
%   time), mean_rate_E, mean_rate_I, frac_floor, frac_ceiling, x_sd (over
%   the second half), LLE and lya_interval
% THE KICKED RUN (C.kicked): one example run again with one input pulse
%   key, name, label, level_of_chaos, seed, n   the example's
%   kick         struct: t_on, duration (s), amplitude (units of the input
%                u), fraction, seed, idx (the neurons kicked), n_E, n_I
%                (how many of each type)
%   trace_kicked logical per kept neuron: did it get the pulse
%   and the run's fields of an example (t, trace_idx, ..., LLE), by the
%   same code; the summaries over the second half of the run are after
%   the pulse
%
% Errors through resolve_data_file when the stage has not run.
%
% See also: run_concept_examples_stage, concept_examples_stage_plan

arguments
    run_dir (1,:) char
    data_file (1,:) char = ''
    who (1,:) char = 'cx_load'
end
if isempty(data_file) && isempty(run_dir)
    error([who ':NoData'], 'Give the run directory that holds the concept_examples stage, or its file.');
end
f = resolve_data_file(data_file, run_dir, {fullfile(run_dir, 'concept_examples')}, 'concept_examples.mat', ...
    'the opt-in stage ''concept_examples'' (concept_examples_stage_plan, run_concept_examples_stage)');
L = load(f, 'examples', 'gallery', 'settings');
kicked = [];
in_file = whos('-file', f);                 % (who is this function's third argument)
if ismember('kicked', {in_file.name})
    K = load(f, 'kicked');
    if ~isempty(K.kicked); kicked = K.kicked; end
end
C = struct('examples', L.examples, 'gallery', L.gallery, 'settings', L.settings, 'kicked', kicked, 'file', f);
end
