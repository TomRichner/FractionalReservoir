function T = speed_test_fig2(varargin)
% SPEED_TEST_FIG2 Time the network part of the paper_illustrations stage
% (Figure 2) at the fastmedium settings, split into build, integration and
% the top-K Lyapunov estimate, for a speed comparison with the Rust port
% (FractionalReservoirRust, examples/fig2_timing.rs, which times the same
% three steps).
%
%   T = speed_test_fig2()                      % MATLAB's default threads
%   T = speed_test_fig2('threads', 1)          % one computational thread
%   T = speed_test_fig2('conditions', {'no_adaptation'})
%
% Each condition is built and run exactly as run_paper_illustrations builds
% and runs it (mu7chain, 500 neurons, -15 to 20 s at 500 Hz, SRA1, input
% step of 0.25 over [20/3, 40/3] s, seeds [1 2], top-K with K = 15,
% lya_dt 0.05 s, accumulated over [0, 20] s after 10 s of alignment).
%
% The model's run() integrates and then estimates in one call, so each
% condition is run twice from the same build settings:
%   run_none  lya_method 'none': integration (and decimation for plotting)
%   run_topk  lya_method 'topk': integration, the estimate, decimation
% The estimate's time is run_topk - run_none. The stage itself costs
% build + run_topk per condition. A short run first takes MATLAB's
% first-call overhead (JIT, class loading) out of the timings.
%
% Created 2026-12-01 by Claude (Opus 5.5) for Tom; it reads and writes
% nothing in the repository and changes no setting.

p = inputParser;
p.addParameter('threads', [], @(x) isempty(x) || (isscalar(x) && x >= 1));
p.addParameter('conditions', {}, @iscell);
p.parse(varargin{:});
opt = p.Results;

setup_paths();
cfg = mu7chain_config('fastmedium');
if isempty(opt.conditions)
    [~, ~, conds] = preset_with_conditions(cfg.preset_name, bundle_run_conditions(cfg));
    names = cellfun(@(c) c.name, conds, 'UniformOutput', false);
else
    names = opt.conditions;
end

threads_before = maxNumCompThreads;
if ~isempty(opt.threads), maxNumCompThreads(opt.threads); end
cleanup = onCleanup(@() maxNumCompThreads(threads_before));
fprintf('speed_test_fig2: %s, %d computational threads, MATLAB %s\n', ...
    cfg.preset_name, maxNumCompThreads, version);

% The stage's settings (run_paper_illustrations, j = 1).
win = cfg.illustration_display_window;
input = struct('intrinsic_drive', 0, 'step_time', cfg.illustration_step_window(1), ...
    'step_off', cfg.illustration_step_window(2), 'amplitude', cfg.illustration_step_amp, ...
    'generator', @paper_midpoint_input);
T_range = [-15 win(2)];
lya_dt = .05;
common = {'input_config', input, 'fs', cfg.fs, 'rng_seeds', [1 2], 'plot_deci', 2, ...
    'verbose', 'near-none', 'ode_solver', cfg.ode_solver};
topk = {'lya_method', 'topk', 'lya_K', 15, 'lya_K_auto', false, 'lya_dt', lya_dt, ...
    'lya_T_interval', [cfg.illustration_lya_start_s T_range(2)], ...
    'lya_warmup', cfg.illustration_lya_warmup_s};
none = {'lya_method', 'none'};

% Warm-up: one short run with the estimate.
m = build_from_preset(cfg.preset_name, names{1}, 'T_range', [-1.5 1], common{:}, ...
    'lya_method', 'topk', 'lya_K', 15, 'lya_K_auto', false, 'lya_dt', lya_dt, ...
    'lya_T_interval', [0 1], 'lya_warmup', 1);
m.run(); clear m

n = numel(names);
[build_s, integrate_s, run_topk_s, lyapunov_s, lle] = deal(nan(n, 1));
for c = 1:n
    t0 = tic;
    m = build_from_preset(cfg.preset_name, names{c}, 'T_range', T_range, common{:}, none{:});
    build_s(c) = toc(t0);
    t0 = tic; m.run(); integrate_s(c) = toc(t0);
    n_state = numel(m.S0); clear m

    m = build_from_preset(cfg.preset_name, names{c}, 'T_range', T_range, common{:}, topk{:});
    t0 = tic; m.run(); run_topk_s(c) = toc(t0);
    lle(c) = m.lya_results.LLE; clear m
    lyapunov_s(c) = run_topk_s(c) - integrate_s(c);
    fprintf('  %-14s %5d states  build %6.2f s  integrate %7.2f s  run with top-K %7.2f s  (estimate %7.2f s)  lambda_1 %+.10f\n', ...
        names{c}, n_state, build_s(c), integrate_s(c), run_topk_s(c), lyapunov_s(c), lle(c));
end
condition = names(:);
T = table(condition, build_s, integrate_s, lyapunov_s, run_topk_s, lle);
fprintf('  total: build %.1f s, integrate %.1f s, estimate %.1f s; the stage (build + run with top-K) %.1f s\n', ...
    sum(build_s), sum(integrate_s), sum(lyapunov_s), sum(build_s) + sum(run_topk_s));
end
