function [u_ex, t_ex] = cx_kick_input(params, T, fs, rng_seed, config)
%CX_KICK_INPUT The model's own external input plus one brief pulse (the kick of the concept_examples stage); an input_config.generator.
%
%   [u_ex, t_ex] = cx_kick_input(params, T, fs, rng_seed, config)
%
% The signature of SRNNCellTypePairs' input_config.generator. config is the
% model's input_config with two more fields:
%   generator   this function
%   kick        struct: t_on (s), duration (s), amplitude (units of u),
%               idx (the neurons kicked, row numbers of the network)
% The input WITHOUT the kick is the class's own for the rest of config
% (SRNNCellTypePairs.generate_external_input, same seed), so a run with
% this generator has the input of the run without it, to the bit, at every
% sample outside the pulse. The pulse adds kick.amplitude to the input of
% the neurons kick.idx on the samples t_on <= t < t_on + duration (the
% sample at t_on + duration is back at the base input; the integrators read
% the input by linear interpolation between samples).
%
% See also: cx_kick_neurons, run_concept_examples_stage, concept_examples_stage_plan

k = config.kick;
base = rmfield(config, {'generator', 'kick'});
[u_ex, t_ex] = SRNNCellTypePairs.generate_external_input(params, T, fs, rng_seed, base);
on = t_ex >= k.t_on - 0.5 / fs & t_ex < k.t_on + k.duration - 0.5 / fs;
u_ex(k.idx, on) = u_ex(k.idx, on) + k.amplitude;
end
