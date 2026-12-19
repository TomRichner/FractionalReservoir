function R = rust_import_ospec_run(h5_file, name, root)
%RUST_IMPORT_OSPEC_RUN One run of the crate's outlier stages as the struct R that ospec_run saves.
%
%   R = rust_import_ospec_run(h5_file, name, root)
%
%   h5_file   the crate's outlier_spectra.h5 or outlier_structures.h5
%   name      the run's group under /runs: MATLAB's file name without its
%             extension, ospec_<network>_<condition>_s<a>-<b>
%   root      the file's root attributes (h5_group_attrs(h5_file, '/')):
%             the settings every run shares
%   R         the run, field for field as the header of ospec_load_run
%             documents it, in ospec_run's order
%
% The two outlier stages write the same runs (the crate's
% outlier_spectra::record), so rust_import_outlier_spectra and
% rust_import_outlier_structures both call this.
%
% NOTHING IS COMPUTED HERE. Every number is the crate's; what changes is
% where it sits and how it is typed:
%   - the crate's arrays are [state][...] (the outer index first) and
%     MATLAB's ... x n_s: the dimensions are turned (a transpose or a
%     permute), never the values;
%   - a complex array is the crate's two, <name>_re and <name>_im. Those
%     MATLAB builds with complex() or fills into a complex array stay
%     complex (ALWAYS_COMPLEX below); the others are real where every
%     imaginary part is zero, as MATLAB's eig and arithmetic return them;
%   - V_top is the crate's float32 pairs [vector][mode][neuron][re, im]:
%     single complex n x n_top x n_v. dense.lam, dense.ov and dense.xfrac
%     are single, as ospec_dense_spectrum keeps them (the crate holds them
%     in double: a retyping, which rounds to the nearest single);
%   - places in a series, cell types and neuron numbers count from 1 (the
%     crate's from 0);
%   - flags are logical;
%   - the scalars the crate packs into vectors (size, structural,
%     kappa_saved, ref/scalars, lya) are the fields they are of;
%   - null and dense are 1 x n_cal struct arrays, one element per
%     calibration state; dense and full are [] for a run without those
%     passes; mode is a struct with t alone when nothing was followed; lya
%     is struct() when no exponent was asked for.
%
% WHAT THE CRATE DOES NOT HAVE and is left out (no figure reads it):
% net, net_args, added, build, opts (the records from which MATLAB
% rebuilds a model: name-value cells and a machine's path; the crate
% rebuilds from the name, the condition and the seeds), structural.
% mu_tilde_relative, lya.local_rate_lead and lya.t_lya_lead, the wall-clock
% seconds of the dense and full states. R.seconds holds the five passes
% the crate timed, without their sum.
%
% See also: rust_import_outlier_spectra, rust_import_outlier_structures,
%           ospec_load_run, ospec_run, h5_tree_read

arguments
    h5_file (1,:) char
    name (1,:) char
    root (1,1) struct
end
ROW = {'^(t|n_unstable|R_eff|rate_top|rate_edge|ratio_theory|vec_t|n_per_type|seed)$', '^cal/(t|idx|R_eff)$', '^full/', '^mode/', ...
    '^ref/p_type$', '^null/(q95_re|q95_abs|med_re|med_abs|obs_re|obs_pct_in_shuffle|typemean_re|uniform_re|uniform_mean_re)$', ...
    '^dense/[^/]+$'};
INDEX = {'^cal/(idx|cell_type)$', '^ref/top$'};
G = h5_tree_read(h5_file, ['/runs/' name], 'complex', {'^V_top$'}, 'row', ROW, 'index', INDEX);

n_cal = numel(G.cal.t);
R = struct();
R.stage_version = 1;                       % the format written here: ospec_run's
R.network = G.network;
R.condition = G.condition;
R.seed = G.seed;
R.rng_seeds = G.seed;
R.preset_name = root.preset_name;
R.window_s = G.size(6);
R.has_full_series = isfield(G, 'full') && isstruct(G.full);   % the group; the attribute of that name is a flag
R.has_dense = isfield(G, 'dense');
R.n = G.size(1);
R.N = G.size(2);
R.tau_d = G.size(3);
R.n_per_type = G.n_per_type;
R.cell_type_names = reshape(cellstr(root.cell_type_names), 1, []);
R.S_a = G.size(4);
R.structural = struct('R', G.structural(1), 'lambda_O', cplx(G.lambda_O_re, G.lambda_O_im, false), ...
    'R_realized', G.structural(2), 'K_eig_realized', cplx(G.K_eig_realized_re, G.K_eig_realized_im, true));
R.lya = struct();
if root.lya_K > 0
    names = cellstr(root.lya_measures);
    for k = 1:numel(names); R.lya.(names{k}) = G.lya(k); end
end
R.t = G.t;
R.dt = G.size(5);
R.ev_top = cplx(G.ev_top_re, G.ev_top_im, true).';
R.res = G.res.';
R.coh = G.coh.';
R.re_keep = G.re_keep.';
R.abs_keep = G.abs_keep.';
R.n_unstable = G.n_unstable;
R.R_eff = G.R_eff;
R.K_eig = cplx(G.K_eig_re, G.K_eig_im, true).';
R.K_eff = permute(G.K_eff, [2 3 1]);
R.dbar = permute(G.dbar, [2 3 1]);
R.drms = permute(G.drms, [2 3 1]);
R.rate = G.rate.';
R.frac_on = G.frac_on.';
R.rate_top = G.rate_top;
R.ratio_theory = G.ratio_theory;
per_neuron = isfield(G, 'tau_d_vector');      % a dendritic time constant per neuron (ospec_run's _tau twins)
if per_neuron
    R.ev_top_tau = cplx(G.ev_top_tau_re, G.ev_top_tau_im, true).';
    R.rate_edge = G.rate_edge;
end
R.vec_t = G.vec_t;
R.V_top = complex(permute(G.V_top, [3 2 1]));
R.kappa = G.kappa_saved(1);
R.kappa_abs = G.kappa_saved(2);
R.agree_re = G.kappa_saved(3);
R.agree_abs = G.kappa_saved(4);

C = G.cal;
R.cal = struct('t', C.t, 'idx', C.idx, 'S', C.state, 'gain', C.gain.', 'gain_route', permute(C.gain_route, [2 3 1]), ...
    'slope', C.slope.', 'u', C.u.', 'rate', C.rate.', 'cell_type', C.cell_type, 'S_c', C.S_c, ...
    'ev_M', cplx(C.ev_M_re, C.ev_M_im, true).', 'ev_uniform', cplx(C.ev_uniform_re, C.ev_uniform_im, true).', ...
    'R_eff', C.R_eff);
if per_neuron
    R.cal.ev_M_tau = cplx(C.ev_M_tau_re, C.ev_M_tau_im, true).';
end

U = G.null;
null = cell(1, n_cal);
for k = 1:n_cal
    null{k} = struct('R_eff', C.R_eff(k), 'null_re', U.null_re(k, :).', 'null_abs', U.null_abs(k, :).', ...
        'q95_re', U.q95_re(k), 'q95_abs', U.q95_abs(k), 'med_re', U.med_re(k), 'med_abs', U.med_abs(k), ...
        'obs_re', U.obs_re(k), 'shuf_re', U.shuf_re(k, :).', 'obs_pct_in_shuffle', U.obs_pct_in_shuffle(k), ...
        'typemean_re', U.typemean_re(k), 'uniform_re', U.uniform_re(k), 'uniform_mean_re', U.uniform_mean_re(k), ...
        'ev_M', R.cal.ev_M(:, k), ...
        'ev_null', permute(cplx(U.ev_null_re(k, :, :), U.ev_null_im(k, :, :), true), [3 2 1]), ...
        'ev_uniform', R.cal.ev_uniform(:, k));
    if per_neuron
        null{k}.ev_M_tau = R.cal.ev_M_tau(:, k);
        null{k}.ev_null_tau = permute(cplx(U.ev_null_tau_re(k, :, :), U.ev_null_tau_im(k, :, :), true), [3 2 1]);
    end
end
R.null = [null{:}];

R.dense = [];
if R.has_dense
    D = G.dense;
    dense = cell(1, n_cal);
    for k = 1:n_cal
        dense{k} = struct('lam', single(cplx(D.lam_re(k, :).', D.lam_im(k, :).', true)), 'ov', single(D.ov(k, :).'), ...
            'xfrac', single(D.xfrac(k, :).'), 'n_pos', D.n_pos(k), 'abscissa', D.abscissa(k), ...
            'net', cplx(D.net_re(k), D.net_im(k), true), 'net_rank', D.net_rank(k), 'kin_edge', D.kin_edge(k), ...
            'cont', cplx(D.cont_re(k), D.cont_im(k), true), 'cont_ov', D.cont_ov(k), 'cont_xfrac', D.cont_xfrac(k), ...
            'lam1_M', cplx(D.lam1_M_re(k), D.lam1_M_im(k), false), 'rate1_M', D.rate1_M(k), ...
            'mode_lam_M', cplx(D.mode_lam_M_re(k), D.mode_lam_M_im(k), true), 'mode_ov_M', D.mode_ov_M(k), ...
            'mode_is_rightmost', logical(D.mode_is_rightmost(k)), ...
            'mode_cont', cplx(D.mode_cont_re(k), D.mode_cont_im(k), true), 'mode_cont_ov', D.mode_cont_ov(k), ...
            'mode_cont_xfrac', D.mode_cont_xfrac(k));
        if per_neuron
            dense{k}.mode_lam_M_tau = cplx(D.mode_lam_M_tau_re(k), D.mode_lam_M_tau_im(k), true);
            dense{k}.lam1_M_tau = cplx(D.lam1_M_tau_re(k), D.lam1_M_tau_im(k), false);
        end
    end
    R.dense = [dense{:}];
end

R.full = [];
if R.has_full_series
    F = G.full;
    R.full = struct('t', F.t, 'dt', F.dt, 'lam', cplx(F.lam_re, F.lam_im, true).', 'xfrac', F.xfrac.', 'pr', F.pr.', ...
        'coh', F.coh.', 'n_converged', F.n_converged, 'abscissa', F.abscissa, 'net', cplx(F.net_re, F.net_im, true), ...
        'net_found', logical(F.net_found), 'bound', F.bound, 'kin_edge', F.kin_edge, 'x_thr', root.x_thr, ...
        'k', size(F.lam_re, 2));
end

Q = G.ref;
target_value = [];
if ~isnan(Q.scalars(10)); target_value = cplx(Q.scalars(10), Q.scalars(11), false); end
R.ref = struct('lam0', cplx(Q.scalars(1), Q.scalars(2), false), 'r0', cplx(Q.r0_re, Q.r0_im, false), ...
    'l0', cplx(Q.l0_re, Q.l0_im, false), 'p', cplx(Q.p_re, Q.p_im, false), 'top', Q.top, 'pr', Q.scalars(3), ...
    'coh', Q.scalars(4), 'cond', Q.scalars(5), 'p_type', Q.p_type, 'target', G.ref_target, ...
    'target_value', target_value, 'R_struct', Q.scalars(6), 'bulk_ratio', Q.scalars(7), 're_ratio', Q.scalars(8), ...
    'is_rightmost', logical(Q.scalars(9)), 'ev_W', cplx(Q.ev_W_re, Q.ev_W_im, true));
if per_neuron
    R.ref.ev_W_tau = cplx(Q.ev_W_tau_re, Q.ev_W_tau_im, true);
    R.ref.lam0_tau = cplx(Q.lam0_tau_re, Q.lam0_tau_im, true);
end

if isfield(G, 'mode')
    M = G.mode;
    R.mode = struct('lam', cplx(M.lam_re, M.lam_im, true), 'ov', M.ov, 'is_rightmost', logical(M.is_rightmost), ...
        'lam_right', cplx(M.lam_right_re, M.lam_right_im, true), 'lam_pred', cplx(M.lam_pred_re, M.lam_pred_im, false), ...
        'd_rms', M.d_rms, 'd_mean', M.d_mean, 'gain_w', M.gain_w, 'gain_ratio', M.gain_ratio, ...
        'shift_obs', cplx(M.shift_obs_re, M.shift_obs_im, false), 'shift_pred', cplx(M.shift_pred_re, M.shift_pred_im, false), ...
        'on_top', M.on_top, 'on_rest', M.on_rest, 'gain_top', M.gain_top, 'gain_rest', M.gain_rest);
    if per_neuron; R.mode.lam_tau = cplx(M.lam_tau_re, M.lam_tau_im, true); end
    R.mode.t = M.t;
else
    R.mode = struct('t', zeros(1, 0));
end
if per_neuron; R.tau_d_vector = G.tau_d_vector(:); end
R.seconds = struct('sim', G.seconds(1), 'fast', G.seconds(2), 'null', G.seconds(3), 'full', G.seconds(4), ...
    'dense', G.seconds(5));
end

%% ------------------------------------------------------------------------
function z = cplx(re, im, always)
% The crate's pair as MATLAB holds it: complex where MATLAB's own array is
% (built with complex(), or filled into one), else real where every
% imaginary part is zero, as eig and arithmetic return it.
if always || any(im(:))
    z = complex(re, im);
else
    z = re;
end
end
