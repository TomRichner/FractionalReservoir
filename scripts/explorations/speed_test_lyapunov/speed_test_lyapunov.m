function T = speed_test_lyapunov(varargin)
% SPEED_TEST_LYAPUNOV Time Benettin's method against the top-K estimate at
% several K, each split from the integration it reads, for a speed
% comparison with the Rust port (FractionalReservoirRust,
% examples/lyapunov_timing.rs, which times the same estimates on the same
% models).
%
%   T = speed_test_lyapunov()                     % parts 1 and 2
%   T = speed_test_lyapunov('parts', 1)
%   T = speed_test_lyapunov('parts', 2, 't_end', 120)
%   T = speed_test_lyapunov('check', false)       % skip the split check
%
% Part 1 is Figure 2's network as run_paper_illustrations builds it
% (mu7chain_config('fastmedium'), 500 neurons, -15 to 20 s at 500 Hz,
% SRA1, the input step, seeds [1 2]), conditions no_adaptation and
% sfa3_stdc2. Every estimate uses the stage's window: lya_dt 0.05 s,
% accumulated over [0, 20] s after 10 s of alignment. Top-K at K = 1, 2,
% 4, 8 and 15, lya_K_auto false.
%
% Part 2 is a data-generation size: small_network_model('sfa3_stdc2')
% resized to 48 neurons at connection probability 0.25 (n 48, indegree
% 12, F_ref_n 48, F_ref_indegree 12), seeds [8 1008], 1000 Hz, -50 s to
% t_end (default 120 s), every state stored: what the Rust port's
% `fracres config --n 48 --density 0.25 --fs 1000 --t-start -50 --seed 8`
% builds. The estimates use lya_dt 0.1 s over [0, t_end] after 5 s of
% alignment (the class default); top-K at K = 1, 2, 4, 8.
%
% THE SPLIT. Each model is built once with lya_method 'none' and
% store_full_state true and run once: that run is the integration (no
% decimation for plotting: store_decimated_state is false). Then for each
% estimate the Lyapunov properties are set and compute_lyapunov() is
% called on the stored trajectory and timed alone, as run() would call it.
% Two things are put back first so each call sees what run() would give
% it: the global random stream as the build left it (Benettin's start is a
% randn draw from it) and the noise increments (run() drops them at its
% end; build_noise() regenerates them from noise_seed, and Benettin
% re-integrates against them). With 'check' true (the default), the first
% condition of each part is also built and run with lya_method 'benettin'
% in one run() call, and its lambda_1 and its run time minus the
% integration are printed beside the split's, as speed_test_fig2 measures.
% A short run first takes MATLAB's first-call overhead out of the timings.
%
% Created 2026-12-01 by Claude (Opus 5.5) for Tom; it writes nothing and
% changes no setting.

p = inputParser;
p.addParameter('parts', [1 2], @isnumeric);
p.addParameter('t_end', 120, @(x) isscalar(x) && x > 5);
p.addParameter('check', true, @islogical);
p.parse(varargin{:});
opt = p.Results;

setup_paths();
fprintf('speed_test_lyapunov: %d computational threads, MATLAB %s\n', ...
    maxNumCompThreads, version);

cfg = mu7chain_config('fastmedium');
win = cfg.illustration_display_window;
input = struct('intrinsic_drive', 0, 'step_time', cfg.illustration_step_window(1), ...
    'step_off', cfg.illustration_step_window(2), 'amplitude', cfg.illustration_step_amp, ...
    'generator', @paper_midpoint_input);
fig2_common = {'input_config', input, 'fs', cfg.fs, 'rng_seeds', [1 2], ...
    'verbose', 'near-none', 'ode_solver', cfg.ode_solver, ...
    'store_full_state', true, 'store_decimated_state', false};

% Warm-up: a short run with each estimate.
m = build_from_preset(cfg.preset_name, 'no_adaptation', 'T_range', [-1.5 1], ...
    fig2_common{:}, 'lya_method', 'none');
m.run();
time_estimates(m, struct('dt', 0.05, 'interval', [0 1], 'warmup', 1), [1 2], rng);
clear m

T = table();
if any(opt.parts == 1)
    w = struct('dt', .05, 'interval', [cfg.illustration_lya_start_s win(2)], ...
        'warmup', cfg.illustration_lya_warmup_s);
    names = {'no_adaptation', 'sfa3_stdc2'};
    for c = 1:numel(names)
        build = @(method) build_from_preset(cfg.preset_name, names{c}, ...
            'T_range', [-15 win(2)], fig2_common{:}, 'lya_method', method, ...
            'lya_dt', w.dt, 'lya_T_interval', w.interval, 'lya_warmup', w.warmup);
        T = [T; time_model(sprintf('part 1, %s', names{c}), build, w, ...
            [1 2 4 8 15], opt.check && c == 1)]; %#ok<AGROW>
    end
end
if any(opt.parts == 2)
    w = struct('dt', 0.1, 'interval', [0 opt.t_end], 'warmup', 5);
    size_args = {'n', 48, 'indegree', 12, 'F_ref_n', 48, 'F_ref_indegree', 12, ...
        'verbose', 'near-none', 'store_full_state', true, 'store_decimated_state', false};
    build = @(method) small_network_model('sfa3_stdc2', 'seed', [8 1008], ...
        'T_range', [-50 opt.t_end], 'fs', 1000, 'model_args', ...
        [size_args, {'lya_method', method, 'lya_dt', w.dt, ...
        'lya_T_interval', w.interval, 'lya_warmup', w.warmup}]);
    T = [T; time_model(sprintf('part 2, n = 48, -50 to %g s at 1000 Hz', opt.t_end), ...
        build, w, [1 2 4 8], opt.check)];
end
end

function T = time_model(label, build, w, ks, check)
% Build with lya_method 'none', integrate once, then time each estimate.
t0 = tic;
m = build('none');
build_s = toc(t0);
stream = rng;  % the global stream as the build left it
t0 = tic;
m.run();
integrate_s = toc(t0);
fprintf('%s: %d states, %d steps, build %.2f s\n', label, numel(m.S0), numel(m.t_out), build_s);
fprintf('  %-12s %9s %9s %15s\n', '', 'seconds', 'ratio', 'lambda_1');
fprintf('  %-12s %9.2f %9.2f\n', 'integration', integrate_s, 1);
[est, seconds, lle] = time_estimates(m, w, ks, stream);
for i = 1:numel(est)
    fprintf('  %-12s %9.2f %9.2f %+15.10f\n', est{i}, seconds(i), seconds(i) / integrate_s, lle(i));
end
clear m
if check
    % One run() with Benettin from a fresh build: what speed_test_fig2's
    % difference would report.
    m = build('benettin');
    t0 = tic;
    m.run();
    run_s = toc(t0);
    fprintf('  check: run() with Benettin %.2f s, minus the integration %.2f s; lambda_1 %+.10f (split %+.10f)\n', ...
        run_s, run_s - integrate_s, m.lya_results.LLE, lle(1));
    clear m
end
model = repmat({label}, numel(est) + 1, 1);
estimate = [{'integration'}; est(:)];
seconds = [integrate_s; seconds(:)];
ratio = seconds / integrate_s;
lambda_1 = [nan; lle(:)];
T = table(model, estimate, seconds, ratio, lambda_1);
end

function [est, seconds, lle] = time_estimates(m, w, ks, stream)
% Benettin, then top-K at each K, on the trajectory stored on m.
methods = [{'benettin'}, repmat({'topk'}, 1, numel(ks))];
kk = [nan, ks];
n = numel(methods);
[est, seconds, lle] = deal(cell(n, 1), nan(n, 1), nan(n, 1));
for i = 1:n
    m.lya_method = methods{i};
    m.lya_dt = w.dt;
    m.lya_T_interval = w.interval;
    m.lya_warmup = w.warmup;
    if strcmp(methods{i}, 'topk')
        m.lya_K = kk(i);
        m.lya_K_auto = false;
        m.lya_K_max = kk(i);
        est{i} = sprintf('top-K K=%d', kk(i));
    else
        est{i} = 'Benettin';
    end
    m.build_noise();
    rng(stream);
    t0 = tic;
    m.compute_lyapunov();
    seconds(i) = toc(t0);
    lle(i) = m.lya_results.LLE;
end
end
