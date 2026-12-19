function disk = frozen_gain_disk_at_states(model, idx, per_neuron)
% FROZEN_GAIN_DISK_AT_STATES The frozen gains at stored states of a run, for the uniform-disk reference.
%
%   disk = FROZEN_GAIN_DISK_AT_STATES(model, idx)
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
% A PER-NEURON tau_d (tau_d_spread, tau_d_values). Item 12 of
% docs/TAU_D_SPREAD_DEFINITIONS.md (FractionalReservoirRust), decided by Tom
% on 2026-12-18 as proposed: the reference stays a uniform disk AT THE
% NOMINAL tau_d (the class's scalar tau_d, which the per-neuron values are
% drawn about), labelled as such. The full Jacobian itself needs nothing:
% a neuron whose gain is zero gives the exact eigenvalue -1/tau_i, so the
% spike of pinned neurons at -1/tau_d becomes a band of -1/tau_i about it,
% and the histogram shows that band. disk.tau_d is then the nominal value
% and disk.tau_d_nominal says so (a text, saved only with a per-neuron
% tau_d); fig_eig_real_histogram puts "nominal" in its table and caption
% from it. share_outside and positive_expected keep their definitions
% against that nominal disk. n, R, t and rms_gain hold no tau_d.
% With one time constant the struct has the five fields it always had.
%
% A third argument ('refuse' or 'nan', the two behaviors before the
% decision) is accepted and ignored, so a caller written then still runs;
% it no longer changes anything.
%
% See also: run_eig_heatmap, run_local_lyapunov, fig_eig_real_histogram,
%           jacobian_spectra_at_states, tau_d_spread_stage_table
if nargin >= 3
    assert(ismember(per_neuron, {'refuse', 'nan'}), 'frozen_gain_disk_at_states:BadOption', ...
        'The third argument is ''refuse'' or ''nan'' (both obsolete: the nominal disk is saved).');
end
params = model.get_params();
tau_d = params.tau_d;
nominal_note = '';
if ~isscalar(tau_d)
    tau_d = model.tau_d;    % the nominal value (item 12)
    nominal_note = ['The network has a dendritic time constant per neuron (tau_d_spread or tau_d_values): ' ...
        'the uniform-disk reference is centered at -1/tau_d and has radius R rms(d)/tau_d for the NOMINAL ' ...
        'tau_d saved here (item 12 of docs/TAU_D_SPREAD_DEFINITIONS.md, FractionalReservoirRust, decided ' ...
        '2026-12-18). The eigenvalues of pinned neurons are -1/tau_i, a band about -1/tau_d.'];
end
t_used = model.t_out(idx);
rms_gain = zeros(numel(idx), 1);
for k = 1:numel(idx)
    d = feval([class(model) '.frozen_gain'], model.S_out(idx(k), :)', params);
    rms_gain(k) = sqrt(mean(d .^ 2));
end
disk = struct('n', model.n, 'tau_d', tau_d, 'R', model.R, 'rms_gain', rms_gain, 't', t_used(:));
if ~isempty(nominal_note); disk.tau_d_nominal = nominal_note; end   % only then: one time constant saves what it always did
end
