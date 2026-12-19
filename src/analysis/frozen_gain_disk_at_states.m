function disk = frozen_gain_disk_at_states(model, idx, per_neuron)
% FROZEN_GAIN_DISK_AT_STATES The frozen gains at stored states of a run, for the uniform-disk reference.
%
%   disk = FROZEN_GAIN_DISK_AT_STATES(model, idx)
%   disk = FROZEN_GAIN_DISK_AT_STATES(model, idx, 'nan')
%
% model has run with store_full_state; idx are rows of its S_out. Shared by
% run_eig_heatmap (the baseline run; its disk_by_cond) and run_local_lyapunov
% (the switching run, FD-034), so the two stages save one definition.
%
% disk has the network size n, tau_d, the theoretical bulk radius R of W
% (the class's R), the times t of the states, and per state rms_gain: the
% root mean square over neurons of the frozen gain d_j (the class's
% frozen_gain: the slope of the nonlinearity times the route's output
% factor). The dendritic block of the Jacobian is (-I + W diag(d)) / tau_d,
% so a uniform disk of center -1/tau_d and radius R rms(d) / tau_d is what
% a random W would give (fig_eig_real_histogram draws its projection).
%
% A PER-NEURON tau_d (tau_d_spread, tau_d_values). The disk has ONE
% center, -1 / tau_d, and what replaces it with a time constant per neuron
% is a definition that is not made (item 12 of
% docs/TAU_D_SPREAD_DEFINITIONS.md, FractionalReservoirRust: the spike of
% pinned neurons becomes a band, and whether the reference stays at the
% nominal value is Tom's to say). Two behaviors, by the third argument:
%   'refuse' (default)  the error SRNNCellTypePairs:PerNeuronTauDUnsupported,
%                       as since the feature was built
%   'nan'               for a stage whose other results are defined
%                       whatever the time constants are (run_eig_heatmap,
%                       run_local_lyapunov): disk.tau_d is NaN and
%                       disk.tau_d_undefined says why. n, R, t and
%                       rms_gain hold no tau_d and are what they would be.
% With one time constant the two are the same call and the struct has the
% five fields it always had.
%
% See also: run_eig_heatmap, run_local_lyapunov, fig_eig_real_histogram,
%           jacobian_spectra_at_states, tau_d_spread_stage_table
if nargin < 3; per_neuron = 'refuse'; end
assert(ismember(per_neuron, {'refuse', 'nan'}), 'frozen_gain_disk_at_states:BadOption', ...
    'The third argument is ''refuse'' or ''nan''.');
params = model.get_params();
tau_d = params.tau_d;
undefined = '';
if strcmp(per_neuron, 'nan') && ~isscalar(tau_d)
    tau_d = NaN;
    undefined = ['The network has a dendritic time constant per neuron (tau_d_spread): the center -1/tau_d and the ' ...
        'radius R rms(d)/tau_d of the uniform-disk reference are a definition that is Tom''s to make (item 12 of ' ...
        'docs/TAU_D_SPREAD_DEFINITIONS.md, FractionalReservoirRust). Not computed; no mean or nominal value is used.'];
else
    % The disk has ONE center, -1 / tau_d: a per-neuron tau_d is refused.
    SRNNCellTypePairs.require_scalar_tau_d(tau_d, 'frozen_gain_disk_at_states');
end
t_used = model.t_out(idx);
rms_gain = zeros(numel(idx), 1);
for k = 1:numel(idx)
    d = feval([class(model) '.frozen_gain'], model.S_out(idx(k), :)', params);
    rms_gain(k) = sqrt(mean(d .^ 2));
end
disk = struct('n', model.n, 'tau_d', tau_d, 'R', model.R, 'rms_gain', rms_gain, 't', t_used(:));
if ~isempty(undefined); disk.tau_d_undefined = undefined; end   % only then: one time constant saves what it always did
end
