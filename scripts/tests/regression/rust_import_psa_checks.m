function n = rust_import_psa_checks(folder, h5_file, group)
%RUST_IMPORT_PSA_CHECKS What the T4 tests ask of every imported ParamSpaceAnalysis2 folder beyond the comparison of leaves.
%
%   n = rust_import_psa_checks(folder, h5_file, group)
%
%   folder    an imported sweep folder (rust_import_psa wrote it)
%   h5_file   the crate's file the sweep came from
%   group     the sweep's group in it ('/n', '/tau', '/param_space', '/sweep')
%   n         how many networks were rebuilt
%
% Asserts:
%   1. THE FILES OF THE FOLDER REPEAT ITS OBJECT, as MATLAB's consolidate
%      and save_summary make them: every per-condition result file is the
%      object's inline results, and the summary's fields are the object's.
%      (A reference keeps the object of every sweep and only some of the
%      other files; this is what holds the rest.)
%   2. from_dir loads the folder as a run that has run, and every scheduled
%      point has a result under every condition.
%   3. THE NETWORK MATLAB REBUILDS FROM A JOB'S SEEDS IS THE ONE THE CRATE
%      SIMULATED: ei_weight_fraction(psa, result), which rebuilds each
%      network through psa.rebuild_model and build() as the figures do, and
%      takes |S_E| / (|S_E| + |S_I|) of its column sums, against the same
%      number the crate wrote for the job from the weights it ran
%      (<condition>/ei_weight_fraction), within WEIGHT of
%      rust_import_tol_settings. Every scheduled point, every condition.
%   4. the rounding residual of the job's QR factorizations
%      (orth_defect_max, left out of the comparison of leaves) is below
%      1e-12 on this side.
% No simulation.
%
% See also: test_rust_import_sweeps, test_rust_import_uncoupled_reference,
%           ei_weight_fraction, rust_import_psa

arguments
    folder (1,:) char
    h5_file (1,:) char
    group (1,:) char
end
P = rust_import_tol_settings();
T = rust_import_psa_tree(folder);
s = T.psa;
conditions = cellfun(@(c) c.name, s.conditions, 'UniformOutput', false);

% 1. The files repeat the object.
for f = {'grid_params', 'param_ranges', 'param_vectors', 'n_levels', 'num_combinations', 'conditions', 'model_class', ...
        'model_defaults', 'resolved_defaults', 'shuffled_indices', 'subset_fraction'}
    assert(isequaln(T.summary.(f{1}), s.(f{1})), '%s: the summary''s %s is not the object''s', folder, f{1});
end
assert(T.summary.num_run == numel(s.shuffled_indices), '%s: num_run', folder);
for c = 1:numel(conditions)
    name = ['results_' conditions{c}];
    assert(isfield(T, name) && isequaln(T.(name), s.results.(conditions{c})), ...
        '%s: the result file of %s is not the object''s results', folder, conditions{c});
    st = T.summary.stats.(conditions{c});
    assert(st.n_total == numel(s.shuffled_indices) && st.n_grid_points == s.num_combinations, '%s: stats', folder);
end

% 2. What the figures call.
psa = ParamSpaceAnalysis2.from_dir(folder);
assert(psa.has_run && isequal(fieldnames(psa.results), conditions(:)), '%s: from_dir', folder);
schedule = psa.shuffled_indices;
assert(isequal(reshape(schedule, [], 1), h5read(h5_file, [group '/config']) + 1), '%s: the schedule', folder);

% 3 and 4. The rebuilt networks, and the residuals.
n = 0;
for c = 1:numel(conditions)
    crate = h5read(h5_file, sprintf('%s/%s/ei_weight_fraction', group, conditions{c}));
    R = psa.results.(conditions{c});
    for k = 1:numel(schedule)
        res = R{schedule(k)};
        assert(isstruct(res), '%s: no result of %s at point %d', folder, conditions{c}, schedule(k));
        if ~res.success; continue; end
        v = ei_weight_fraction(psa, res);          % memoized over the conditions of a point
        n = n + (c == 1);
        assert(abs(v - crate(k)) <= P.class.WEIGHT * max(1, abs(v)), ['%s, %s, point %d: the network MATLAB rebuilds ' ...
            'has the E:I weight balance %.15g and the one the crate simulated %.15g'], folder, conditions{c}, schedule(k), v, crate(k));
        assert(res.orth_defect_max < 1e-12, '%s: orth_defect_max %g', folder, res.orth_defect_max);
    end
end
end
