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
% A stage that is not opened and whose own arithmetic holds no tau_d
% (numerics, lyapunov_spectrum, dc_lle, noise_switch) waits for item 1:
% which networks carry the spread at all is a decision too.
%
% TOM'S DECISIONS OF 2026-12-18 ("Accept all proposals"; item 1 "As
% proposed"). The memory stages (memory_capacity, mc_example,
% mc_gain_sweep) are opened: item 14, the reservoir's hold time, input
% cutoff and release filter at the nominal tau_d, its noise per neuron.
% Item 1, the scope: the reference network family and the memory networks
% carry the spread; the linear illustrations (concept_examples), the
% stimulation networks (burst_mode, ied_stim_blocks) and the numerics
% figure keep ONE time constant. Their rows keep items = 1 and are refused
% with the scope's wording (tau_d_spread_refuse: a decision that is made,
% not one that waits), as are the stages no figure of the paper reads.
% The uniform-disk reference of eig_heatmap and local_lyapunov is at the
% nominal tau_d (item 12).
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
    'memory_capacity',         true,   [],          ''; ...
    'mc_example',              true,   [],          ''; ...
    'mc_gain_sweep',           true,   [],          ''; ...
    'concept_examples',        false,  1,           'illustrates the spectrum of W as rates (lambda - 1) / tau_d inside a circle of radius R / tau_d: the linear illustrations (Figure 1, S1)'; ...
    'outlier_spectra',         false,  [2 4],       'turns the frozen-gain eigenvalues of M = W D into rates (lambda - 1) / tau_d and the bulk edge into (kappa R_eff - 1) / tau_d'; ...
    'outlier_structures',      false,  [2 7 8],     'follows a structural mode through the frozen-gain spectrum and reports its rate as (lambda - 1) / tau_d'; ...
    'eigenvalue_density',      false,  6,           'counts frozen-gain eigenvalues in a band of rates of width 0.2 / tau_d'; ...
    'frequency_response',      false,  [9 11],      'compares the bulk radius R(z) and the outlier with the scalar dendritic factor 1 + tau_d z'; ...
    'switch_boundary',         false,  10,          'draws the predicted edge where R(z) = |1 + tau_d z| and the frozen edge (R_frozen - 1) / tau_d'; ...
    'burst_mode',              false,  1,           'runs the 50-neuron burst network of the stimulation figures (Figure 7, S10), which has zero parameter spreads'; ...
    'numerics',                false,  1,           'verifies the integrators and the Lyapunov estimators (S3), which item 1 leaves at one time constant'; ...
    'lyapunov_spectrum',       false,  1,           'serves no figure of the paper, and item 1 gives the spread only to the networks of the figures it names'; ...
    'lyapunov_spectrum_n80',   false,  1,           'serves no figure of the paper, and item 1 gives the spread only to the networks of the figures it names'; ...
    'dc_lle',                  false,  1,           'serves no figure of the paper, and item 1 gives the spread only to the networks of the figures it names'; ...
    'noise_switch',            false,  1,           'serves no figure of the paper, and item 1 gives the spread only to the networks of the figures it names'; ...
    'ied_stim_blocks',         false,  1,           'runs the modular stimulation network of Figure 7 and S10, which has its own parameter list with one tau_d'};
T = cell2struct(rows, {'name', 'opened', 'items', 'what'}, 2)';
end
