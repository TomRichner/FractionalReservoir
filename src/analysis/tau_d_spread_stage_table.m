function T = tau_d_spread_stage_table()
% TAU_D_SPREAD_STAGE_TABLE Which stages run on a network with a per-neuron dendritic time constant, and why the others do not.
%
%   T = TAU_D_SPREAD_STAGE_TABLE()
%
% THE ONE LIST. A struct array, one element per stage of the bundles
% (paper_stage_names, its opt-in stages, and the stimulation bundle's
% burst_mode and ied_stim_blocks):
%
%   name     the stage
%   opened   true: the stage takes the bundle's cfg.tau_d_spread and runs
%            the network with it (bundle_tau_d_spread, stage_tau_d_args)
%   items    for a stage that is not opened: the items of
%            docs/TAU_D_SPREAD_DEFINITIONS.md (FractionalReservoirRust)
%            that its results wait for
%   what     for a stage that is not opened: what it computes with ONE
%            time constant, in a clause that completes "it ..."
%
% WHY A TABLE. SRNNCellTypePairs has a dendritic time constant per neuron
% (tau_d_spread, tau_d_values; docs/notes/Per_neuron_tau_d_design.md). The
% model's own arithmetic is per neuron. Many analyses are not: they turn an
% eigenvalue of W D into a rate with (lambda - 1) / tau_d, draw a circle of
% radius R / tau_d about -1 / tau_d, or compare a radius with
% |1 + tau_d z|. What each of those should be with several time constants
% is a DEFINITION, and the definitions are Tom's to make (the document
% lists 16 items, 11 of them his). Until he has, a stage whose results
% need one is refused on such a network (tau_d_spread_refuse), with the
% item named, and is never given a mean or the nominal value in silence.
%
% OPENED (2026-12-18): the stages whose results are defined whatever the
% time constants are, because they read the model's trajectory, its
% Jacobian or its Jacobian-vector product and nothing else:
% paper_illustrations (the network illustration; the single-neuron one is
% another preset and is not given the spread), sweeps, uncoupled_reference,
% eig_heatmap, transient_gain and local_lyapunov. Two of them save ONE
% quantity that does need a definition, the uniform-disk reference of
% fig_eig_real_histogram (frozen_gain_disk_at_states: item 12): with a
% spread its tau_d is saved as NaN with the reason, and the rest of the
% stage is what it would be.
%
% OPENED with the definitions Tom accepted on 2026-12-18 (Tom: "Accept all
% proposals" of docs/TAU_D_SPREAD_DEFINITIONS.md, scope "As proposed"):
% outlier_spectra and outlier_structures (items 2, 4, 5, 7, 8: the rates are
% the eigenvalues of T^(-1) (M - I) through the rate matrix, ospec_run),
% eigenvalue_density (item 6), frequency_response (items 9, 11:
% taud_filtered_gains) and switch_boundary (item 10: taud_plane,
% taud_real_edge).
%
% A stage that is not opened and whose own arithmetic holds no tau_d
% (numerics, lyapunov_spectrum, dc_lle, noise_switch) waits for item 1:
% which networks carry the spread at all is a decision too.
%
% See also: bundle_tau_d_spread, stage_tau_d_args, tau_d_spread_refuse,
%           require_one_tau_d, run_all_paper_analyses

rows = { ...
  ... name                     opened  items        what
    'sweeps',                  true,   [],          ''; ...
    'paper_illustrations',     true,   [],          ''; ...
    'uncoupled_reference',     true,   [],          ''; ...
    'eig_heatmap',             true,   [],          ''; ...
    'transient_gain',          true,   [],          ''; ...
    'local_lyapunov',          true,   [],          ''; ...
    'memory_capacity',         false,  14,          'runs the reservoir, whose hold time 3 tau_d, input cutoff and release filter read one tau_d'; ...
    'mc_example',              false,  14,          'runs the reservoir, whose hold time 3 tau_d, input cutoff and release filter read one tau_d'; ...
    'mc_gain_sweep',           false,  14,          'runs the reservoir, whose hold time 3 tau_d, input cutoff and release filter read one tau_d'; ...
    'concept_examples',        false,  [1 2 3],     'draws the eigenvalues of W as rates (lambda - 1) / tau_d inside a circle of radius R / tau_d'; ...
    'outlier_spectra',         true,   [],          ''; ...
    'outlier_structures',      true,   [],          ''; ...
    'eigenvalue_density',      true,   [],          ''; ...
    'frequency_response',      true,   [],          ''; ...
    'switch_boundary',         true,   [],          ''; ...
    'burst_mode',              false,  [1 4],       'reads the rightmost frozen-gain rate z1 = (lambda - 1) / tau_d and its zero crossings'; ...
    'numerics',                false,  1,           'holds no tau_d arithmetic of its own, but which networks carry the spread at all is itself undecided, and it is not among the stages opened'; ...
    'lyapunov_spectrum',       false,  1,           'holds no tau_d arithmetic of its own, but which networks carry the spread at all is itself undecided, and it is not among the stages opened'; ...
    'lyapunov_spectrum_n80',   false,  1,           'holds no tau_d arithmetic of its own, but which networks carry the spread at all is itself undecided, and it is not among the stages opened'; ...
    'dc_lle',                  false,  1,           'holds no tau_d arithmetic of its own, but which networks carry the spread at all is itself undecided, and it is not among the stages opened'; ...
    'noise_switch',            false,  1,           'holds no tau_d arithmetic of its own, but which networks carry the spread at all is itself undecided, and it is not among the stages opened'; ...
    'ied_stim_blocks',         false,  1,           'runs the modular stimulation network, which has its own parameter list, and which networks carry the spread at all is undecided'};
T = cell2struct(rows, {'name', 'opened', 'items', 'what'}, 2)';
end
