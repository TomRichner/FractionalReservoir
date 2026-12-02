function registry = paper_opt_in_stages()
% PAPER_OPT_IN_STAGES The stages run_all_paper_analyses runs only for a bundle that names them.
%
%   registry = PAPER_OPT_IN_STAGES()
%
% A struct array, one element per opt-in stage, in run order:
%   name   the stage's name, as a bundle writes it in cfg.stages
%   plan   @(cfg) -> plan. Validates the bundle's settings for this stage
%          and returns whatever its run needs. No compute and no file
%          access: the entry point calls it in its pre-flight, before the
%          run directory exists, so a bad setting fails in milliseconds.
%   run    @(cfg, run_dir, plan) -> char. Runs the stage into run_dir and
%          returns a one-line description of what it wrote. It throws on
%          failure; the entry point wraps it like every stage.
%
% WHY OPT-IN. A stage that only some bundles want (block C's sweep is hours
% of compute) must not start running in every bundle that names no stages.
% So "every stage" means paper_stage_names' first list, and the stages here
% run only when cfg.stages names them, after the others.
%
% ADDING ONE is a row here and its two functions. paper_stage_names,
% paper_stage_plan and run_all_paper_analyses read this list and name no
% opt-in stage themselves.
%
% See also: paper_stage_names, paper_stage_plan, run_all_paper_analyses

% lyapunov_spectrum_n80  the top-240 Lyapunov spectrum of the 80-neuron
%                network per condition (FD-032; Tom, 2026-11-19). First,
%                so in a bundle that also runs block C it follows block A's
%                stages rather than hours of gain sweeps.
% outlier_spectra     frozen-gain and full-Jacobian spectra along settled
%                runs of the bundle's network and of copies with a stronger
%                E-to-E mean, per condition and seed (FD-040). The input of
%                the two stages after it, so it runs before them.
% frequency_response  the network frequency response at outlier_spectra's
%                calibration states (FD-041); simulates nothing
% eigenvalue_density  the radial eigenvalue density of the frozen-gain
%                connectivity at those states (FD-042); simulates nothing.
%                The plans of these two refuse a bundle whose cfg.stages
%                names them without outlier_spectra. The three follow the
%                80-neuron spectrum and come before block C's sweep.
% outlier_structures  fifteen networks with an intended eigenvalue outside
%                the bulk (added low-rank structure, local outliers, block
%                means), each followed by its eigenvector (FD-043). Its
%                runs are outlier_spectra's run code, but it reads nothing
%                of that stage's output and has a folder of its own; it
%                follows eigenvalue_density so the spectral stages stay
%                together, before block C's sweep.
% mc_gain_sweep  block C: memory capacity over gain and a second axis
% noise_switch   copies of one network that share the noise, then stop
%                sharing it (run_noise_switch_rollouts; Tom, 2026-11-14)
% concept_examples  the four example networks of Figure 1 and the
%                connectivity gallery S3, at equal gains, with a short
%                unadapted run of the four (Plan 2, package B); minutes
% uncoupled_reference  the growth rate of the bundle's network with its
%                recurrent weights scaled to near zero, the dotted line of
%                Figure 4C (Plan 2, package C); minutes. Both follow the
%                80-neuron spectrum, before the spectral stages and well
%                before block C's sweep.
% switch_boundary  the predicted edge of the bulk at the states the
%                local_lyapunov stage samples along its switching run,
%                drawn over panel C of the merged transients figure
%                (fig_main_transients; Plan 4, FD-059). It rebuilds that
%                run from local_lyapunov's settings and checks its states
%                against that stage's saved spectra, so it must follow it:
%                every opt-in stage runs after the stages of
%                paper_stage_names, local_lyapunov among them. Minutes.
% (The stimulation bundle's burst_mode stage is NOT here: ied_stim_run runs
% it into that bundle's own run directory, so stimulation stays in one
% bundle; see ied_stim_run.)
registry = struct( ...
    'name', {'lyapunov_spectrum_n80', 'concept_examples', 'uncoupled_reference', 'switch_boundary', ...
             'outlier_spectra', 'frequency_response', 'eigenvalue_density', 'outlier_structures', ...
             'mc_gain_sweep', 'noise_switch'}, ...
    'plan', {@lyapunov_spectrum_n80_stage_plan, @concept_examples_stage_plan, @uncoupled_reference_stage_plan, ...
             @switch_boundary_stage_plan, @outlier_spectra_stage_plan, @frequency_response_stage_plan, ...
             @eigenvalue_density_stage_plan, @outlier_structures_stage_plan, @mc_gain_sweep_stage_plan, ...
             @noise_switch_stage_plan}, ...
    'run',  {@run_lyapunov_spectrum_n80_stage, @run_concept_examples_stage, @run_uncoupled_reference_stage, ...
             @run_switch_boundary_stage, @run_outlier_spectra_stage, @run_frequency_response_stage, ...
             @run_eigenvalue_density_stage, @run_outlier_structures_stage, @run_mc_gain_sweep_stage, ...
             @run_noise_switch_stage});
end
