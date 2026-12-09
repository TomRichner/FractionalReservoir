classdef SRNNCellTypePairs < handle
    %SRNNCELLTYPEPAIRS Stable recurrent nonlinear network with arbitrary cell types.
    %
    % Intrinsic parameters are ordered according to cell_type_names. Synaptic
    % dynamics are configured by named presynaptic-to-postsynaptic routes,
    % for example synapse_config.E.PV.std and synapse_config.E.PV.stf.
    %
    % State ordering is timescale-major within each block:
    %   S = [a{1}(:); ...; a{C}(:); b{1,1}(:); ...; b{C,C}(:); ...
    %        g{1,1}(:); ...; g{C,C}(:); x(:)]
    % Pair arrays use (presynaptic type, postsynaptic type) ordering.
    %
    % WHAT A ROUTE'S SYNAPSES DO IS NOT IN THIS CLASS. Each route carries a
    % ROUTE MODEL (src/model/routes; route_model states the interface): a
    % state per presynaptic neuron, driven by that neuron's rate r, and an
    % output factor F, with synaptic output theta = r .* F. A route's state
    % is its b-block followed by its g-block. get_params compiles one entry
    % per route into params.route{pre, post} (the model, its per-neuron
    % parameters P, the route's rows of the state vector), and
    % dynamics_fast, compute_Jacobian_fast, jacobian_times and
    % unpack_and_compute_states call the model through that entry,
    % identically for every model. Depression and facilitation as this
    % class has always had them are the model route_product, and what a
    % route gets unless it asks otherwise. A route that states
    % synapse_config.<pre>.<post>.std.model = 'chain' gets route_pool, the
    % chained vesicle pools (a releasable pool b1 and its reserve b2;
    % theta = r b1), and one that states .stf.model = 'chain' gets the same
    % model with release-coupled facilitation (a release probability g,
    % optionally driven by a calcium trace h; theta = r g b1).
    % compile_route is the one place that choice is made.
    % Every route model keeps its parameters PER PRESYNAPTIC NEURON. They
    % are the configured values replicated unless std_spread / stf_spread
    % give the neurons of a type their own (drawn once per neuron by
    % build(), shared by the neuron's routes); the dynamics and the
    % Jacobians read the per-neuron values either way.
    %
    % Example:
    %   model = SRNNCellTypePairs( ...
    %       'n_cellTypes', 3, 'cell_type_names', {'E','PV','SST'}, ...
    %       'f', [.8 .1 .1], 'mu_tilde', [.08 -.12 -.1], ...
    %       'sigma_tilde', [.02 .02 .02], 'n_a', [3 0 1], ...
    %       'tau_a', {[.25 1 10], [], 2}, ...
    %       'synapse_config', synapse_config);
    %   model.build(); model.run(); model.plot();

    %% Cell types and connectivity
    properties
        n = 300
        indegree = 100
        n_cellTypes
        cell_type_names
        f

        % RMT block statistics in multiples of F = default_val, indexed
        % (POSTsynaptic, PREsynaptic) as in RMTBlocks -- so mu_tilde_relative(1,2)
        % is "type 1 receives from type 2". A 1 x C row is accepted and broadcast
        % down the columns, which is the classical presynaptic-only setting.
        %
        % The absolute mu_tilde / sigma_tilde are Dependent on these; storing the
        % multiplier is what lets them be swept (F depends on n and indegree) and
        % recorded. Dale's law is a COLUMN constraint: signs must stay constant
        % down each column.
        mu_tilde_relative
        sigma_tilde_relative

        % Which network F is computed for. true (default) tracks the current
        % n/indegree, making the bulk radius R independent of n; false pins F to
        % the reference network below. Freezing F does NOT freeze the network --
        % connectivity still tracks n/indegree, only the weight SCALE is pinned.
        F_tracks_network = true
        F_ref_n          = 300
        F_ref_indegree   = 100

        level_of_chaos = 1.0
        % SELF_FEEDBACK Negative self-feedback through the diagonal of the
        % weight matrix: one dimensionless strength k per cell type (1 x C;
        % a scalar is broadcast; [] = zeros = none, the default, and every
        % result is then what it was without this property). The matrix the
        % dynamics read is
        %
        %   W_sim = W - diag(k_i) * R_W,      k_i = self_feedback(type of i)
        %
        % where W is the drawn matrix obj.W (level_of_chaos already in it)
        % with any route `scale` applied, and R_W is the theoretical bulk
        % radius of the drawn matrix AT GAIN 1 (R_gain1 = R / level_of_chaos).
        %   UNITS      multiples of R_W: k = 1 moves every eigenvalue of W
        %              left by one bulk radius.
        %   PLACEMENT  after level_of_chaos and after the route scale, so
        %              neither multiplies it: the gain and the self-feedback
        %              are independent axes (W_sim = g W_drawn - k R_W I).
        %   WHAT IT IS a self-connection W_ii through the neuron's own
        %              synaptic output theta_i of the route (type q -> type
        %              q): it is depressed and facilitated by that route's
        %              pools like any other connection of the route.
        %   DALE'S LAW a negative W_ii on an excitatory neuron breaks it.
        %              That is accepted (Tom, 2026-11-13): the term stands
        %              for self-inhibition, not for an excitatory synapse.
        %   THE DRAWN DIAGONAL is not zero in general (the sparse draw may
        %              place a connection there); the shift ADDS to whatever
        %              is there.
        % obj.W stays the drawn matrix (plot_W, the shared-build check); the
        % shifted diagonal lives only in get_params().W, where the route
        % scale is applied, so the dynamics, both Jacobians and
        % jacobian_times agree by construction. R, lambda_O and
        % rescale_by_abscissa describe the drawn matrix and ignore it.
        %
        % SELF_COUPLING (a Dependent alias, declared with the other aliases
        % below) is the same diagonal term with the opposite sign: the
        % signed self-connection in multiples of R_W,
        %
        %   W_sim = W + diag(s_i) * R_W,      s = -self_feedback
        %
        % so s < 0 is negative and s > 0 positive self-feedback. It stores
        % nothing of its own: setting it writes self_feedback = -s, reading
        % it returns -self_feedback. It exists so a sweep axis can run from
        % negative to positive feedback in the sign a reader expects
        % (Tom's gain-by-self-coupling maps, 2026-11-13). Same units, same
        % placement. Dale's law: positive s on an inhibitory type and
        % negative s on an excitatory type both break it.
        self_feedback = []
        rescale_by_abscissa = false
        zrs_mode = 'none'           % 'none' | 'ZRS' | 'SZRS' | 'Partial_SZRS'
    end

    %% Per-type SFA and pair-specific STD/STF
    properties
        % TAU_A IS THE SINGLE SOURCE OF TRUTH for adaptation: a 1 x C cell, one
        % row of timescales (seconds) per cell type, empty for a type that does
        % not adapt. The COUNT is derived from it (see the Dependent n_a below),
        % exactly as n_b has always been numel(tau_rec) on the synapse side.
        tau_a

        % PER-NEURON SPREAD OF THE SFA LADDER, one dimensionless number per
        % cell type (1 x C; a scalar is broadcast; [] = zeros = every neuron
        % of a type shares tau_a{q} exactly, the default). With a nonzero
        % spread build() draws each neuron its own ladder:
        %
        %   log tau_ik = log tau_k + (1 - w_k) * d_i^fast + w_k * d_i^slow
        %   d_i^fast, d_i^slow ~ N(0, tau_a_spread(q)^2), independent
        %   w_k = (log tau_k - log tau_1) / (log tau_K - log tau_1)
        %
        % i.e. the two ENDS of the ladder are jittered log-normally (median-
        % preserving, so tau stays positive and the nominal row is "the typical
        % neuron") and the interior rungs follow in log space at the nominal's
        % own log position. For a log_ladder nominal that is "jitter the
        % endpoints and re-run logspace"; for any other nominal, sigma = 0
        % reproduces it exactly. K = 2 is the two endpoints. K = 1 TAKES THE
        % FAST DRAW ALONE (w_1 = 0; Plan C, F3, 2026-11-12): on one seed a
        % neuron's single SFA time constant is the fastest rung of the
        % ladder it has in a multiple-timescale condition with the same
        % nominal first rung (where the ordering floor did not move that
        % ladder's ends), as its single depression pool is the releasable
        % pool of the chain. Until then K = 1 took the SLOW draw, so the
        % single- and multiple-timescale conditions of one network differed
        % in which neurons were fast as well as in the number of timescales.
        % The spread is proportional to tau, so +/-10% is
        % +/-0.025 s at 0.25 s and +/-1 s at 10 s.
        %
        % WHY: with every neuron on the same ladder the stable regime has ~n
        % Lyapunov exponents within 0.01 of -1/tau_max, a degenerate band whose
        % individual exponents and directions are not resolvable at finite
        % time (docs/notes/Lyapunov_estimation_methods.md). A spread of a few
        % percent breaks that degeneracy by a stated amount. Note the leading
        % exponent then becomes -1/tau of the SLOWEST drawn neuron -- an
        % extreme-value statistic that moves with n and with the seed.
        %
        % c_eff = c / K is untouched: every a_k still relaxes to r whatever its
        % tau, so the adaptation budget is unchanged; only the timescale
        % STRUCTURE varies. The realised ladders are tau_a_matrix (read-only).
        tau_a_spread = []
        % Seed for the ladder draw. Empty derives it from rng_seeds(1), so a
        % sweep over network seeds also varies the ladders while keeping the
        % draw off the streams that generate W and the setpoints. Pinned to
        % 'twister' so a parallel worker draws what the client draws.
        tau_a_seed = []
        c
        % SYNAPSE_CONFIG The routes' synapse dynamics, by name:
        % synapse_config.<pre>.<post> with fields
        %   std    depression. Product (the default):
        %            struct('tau_rec', [..], 'tau_rel', [..])   plus the
        %            optional 'combine', 'product' | 'geomean'
        %          Chained vesicle pools:
        %            struct('model', 'chain', 'tau_rec', [refill of the
        %            releasable pool, refill of the reserve],
        %            'tau_rel', scalar, 'n2', reserve capacity over
        %            releasable-pool capacity)
        %          std.model is 'product' (also what its absence means) or
        %          'chain'.
        %   stf    facilitation. Output-only (the default; route_product):
        %            struct('tau_dec', [..], 'tau_fac', [..], 'G', [..])
        %          Release-coupled (route_pool): release probability g
        %          multiplies the output AND the rate at which the
        %          releasable pool is used:
        %            struct('model', 'chain', 'tau_dec', scalar,
        %            'tau_fac', scalar, 'G', scalar >= 1)   plus the
        %            optional 'tau_h', the time constant of a calcium
        %            trace h that then drives g in place of the rate
        %          stf.model is 'product' (also what its absence means) or
        %          'chain'. With 'chain' the route's depression is absent,
        %          ONE component (it is the pool b1) or the chain. A chain
        %          route takes no output-only facilitation.
        %   scale  a positive weight multiplier for the route (default 1)
        % The fields of std and stf belong to the route's model
        % (route_product, route_pool), which validates them.
        synapse_config = struct()
        % STD_ZERO_FLOOR Map each product route's depression factor linearly
        % so that its value at the steady state of r = 1 becomes 0
        % (route_product). Refused when any route with depression is a
        % vesicle-pool route (std.model or stf.model = 'chain').
        std_zero_floor = false
        % PER-NEURON SPREAD OF THE SYNAPSE PARAMETERS (FD-015), the
        % counterpart of tau_a_spread for depression and facilitation.
        % One dimensionless number per PRESYNAPTIC cell type (1 x C; a
        % scalar is broadcast; [] = zeros = every neuron of a type shares
        % the configured values exactly, the default, and every result is
        % what it was without these properties).
        %   std_spread  depression: every pool's time constants (tau_rec,
        %               tau_rel of each component; the chain's two refill
        %               times and its release time) and the chain's
        %               reserve size n2
        %   stf_spread  facilitation: tau_dec, tau_fac, the calcium
        %               trace's tau_h, and the ceiling G
        % With a nonzero spread build() draws each neuron ONE row of
        % independent standard normals per mechanism (std_draws,
        % stf_draws, below) and every route of that neuron reads it:
        %   value = nominal * exp(spread * z)        positive; the nominal
        %                                            is the median
        %   G     = 1 + (G_nominal - 1) * exp(spread * z)     so G >= 1
        % The column of z a quantity reads is fixed and the same for
        % every route model (route_model, "THE SPREAD"): tau_rec_1 and
        % tau_rel_1 are columns 1 and 2 whether the route has one
        % depression component, a product of several or the chain. So ON
        % ONE NETWORK SEED a neuron has the same releasable-pool refill
        % and release time in a single-timescale condition, in the chained
        % one and in the product one, and the same standard normal behind
        % its second refill time in the last two. A neuron's routes with
        % the same configuration stay identical (routes_identical, the
        % reservoir's synaptic readout).
        % ORDERING, chain routes only (route_pool): a neuron whose reserve
        % refill comes closer to its releasable-pool refill than a quarter
        % of the nominal log-span has the RESERVE refill raised to that
        % floor; the releasable pool's is never moved. std_clipped counts
        % the neurons moved. Product components and facilitation have no
        % ordering to keep.
        % The realised values are in get_params().route{pre, post}.P, per
        % neuron; the params fields tau_b_rec, tau_b_rel, std_n2,
        % tau_g_dec, tau_g_fac, G and stf_tau_h stay the NOMINAL values.
        std_spread = []
        stf_spread = []
        % Seeds for the two draws. Empty derives each from rng_seeds(1)
        % with its own offset (32452843 and 49979687), so a sweep over
        % network seeds also varies the synapse parameters while the draws
        % stay off the streams that generate W, the setpoints, the SFA
        % ladders and the noise, and off each other. Pinned to 'twister'
        % so a parallel worker draws what the client draws.
        std_seed = []
        stf_seed = []
        % VERBOSE Console verbosity: 'verbose' (every build/run/Lyapunov line),
        % 'minimal' (DEFAULT: the class prints nothing; stages and drivers print
        % one line per step) or 'near-none'. Logical true/false also accepted.
        % Warnings and errors are never gated. See verbose_level.
        verbose = 'minimal'
    end

    properties (Dependent, SetAccess = private)
        % N_A How many SFA timescales each cell type carries. READ-ONLY.
        %
        % n_a and tau_a used to be two settable properties carrying one fact,
        % kept consistent by a validate() check and bridged by an auto-fill that
        % invented timescales from the count:
        %
        %   tau_a{q} = logspace(log10(0.25), log10(10), n_a(q))
        %
        % That is lossy by construction -- a count cannot say WHICH timescales --
        % and MATLAB's logspace(a,b,1) returns 10^b, so asking for one timescale
        % silently produced the SLOW 10 s end. Deriving the count instead makes
        % the pair impossible to desynchronise and the question impossible to
        % ask: callers state the timescales they want.
        %
        % Being read-only also means n_a cannot be a ParamSpaceAnalysis2 grid
        % axis, which it never should have been -- a gridded n_a would silently
        % override every adaptation condition. That was only ever prevented for
        % SRNNModel2's n_a_E, since condition_field_names() lists that class's
        % names alone.
        n_a
    end

    %% Shared dynamics and simulation settings
    properties
        % TAU_D The dendritic time constant: the NOMINAL value, one scalar for
        % the network. Every neuron has it unless a per-neuron time constant
        % is requested through the two properties below; then it is the
        % median of the draw (tau_d_spread) or unused (tau_d_values).
        tau_d = 0.1

        % A DENDRITIC TIME CONSTANT PER NEURON (2026-12-09;
        % docs/notes/Per_neuron_tau_d_design.md). The model is then
        %
        %   tau_i dx_i = (-x_i + u_i + sum_j w_ij theta_j) dt + sigma_u dW_i
        %
        % so row i of the x block of the drift, of the release kick, of the
        % Jacobian and of the noise is divided by its own tau_i. Nothing
        % else in the equations contains tau_d.
        %
        %   tau_d_spread  1 x C, dimensionless ([] = zeros; a scalar is
        %                 broadcast). The standard deviation of log tau_i
        %                 for the neurons of each cell type:
        %                   tau_i = tau_d * exp(tau_d_spread(q) * z_i),
        %                   z_i ~ N(0, 1),
        %                 so tau_d is the median and every value is
        %                 positive. A type with spread 0 has exactly tau_d.
        %   tau_d_values  n x 1, one positive value per neuron in network
        %                 order ([] = none). OVERRIDES the draw: nothing
        %                 is drawn and tau_d_spread is ignored. For a
        %                 different value per cell type, and for tests and
        %                 fixtures that need chosen values.
        %   tau_d_seed    seed of the draw. Empty derives it from
        %                 rng_seeds(1) (+ 67867967), so a sweep over
        %                 network seeds also varies the time constants.
        %
        % build() draws z as ONE randn(n, 1) for all neurons from its own
        % twister stream, the global stream saved and restored, so W, the
        % setpoints, the SFA ladders, the synapse draws, the stimulus and
        % x0 are bit-identical with the spread on or off, and a type's
        % values do not depend on the other types' spreads. The realized
        % vector is tau_d_vector (read-only; EMPTY when neither property
        % asks for anything, and every result is then what it was without
        % this feature, to the last bit).
        %
        % A TIME CONSTANT TOO SHORT FOR THE STEP. With dt = 1/fs, build()
        % errors (TauDTooShort) if any tau_i <= dt and warns (TauDShort)
        % if any tau_i < 5 dt, whatever ode_solver is: the fixed-step
        % schemes are unstable for -x/tau at dt/tau >= 2 (2.79 for rk4),
        % and the top-K Lyapunov propagator is a fixed-step Heun on the
        % stored grid even when the trajectory came from ode45. Nothing
        % is clipped or redrawn. The scalar tau_d alone is not checked.
        %
        % WHAT DOES NOT SUPPORT IT. Code that assumes one time constant
        % raises PerNeuronTauDUnsupported instead of using a mean:
        % plot_W_spectrum, SRNN_ESN_reservoir (at build), compute_J_eff,
        % frozen_gain_disk_at_states (require_scalar_tau_d). The analysis
        % stages and figures that read tau_d are NOT audited: one that
        % reads model.tau_d would get the nominal value.
        tau_d_spread = []
        tau_d_values = []
        tau_d_seed = []

        % The nonlinearity is chosen by NAME and parameterised by S_a / S_c; the
        % activation_function / _derivative handles are Dependent and rebuilt
        % from these, so S_a and S_c always describe the function actually in
        % use. 'logistic' uses S_c only, 'piecewise' uses both, 'tanh' neither.
        % activation_custom = {fn, dfn} overrides the name when non-empty.
        activation = 'logistic'         % 'logistic' | 'piecewise' | 'tanh'
        activation_custom = {}
        S_a = 0.9
        S_c = 0.40                      % matches SRNNModel2's default

        % Per-type setpoints, 1 x C each (a scalar is broadcast to every type).
        % By default every neuron shares the scalar S_c above; give a type a
        % mean and/or a standard deviation here and build() draws a length-n
        % setpoint vector instead:
        %
        %   S_c_i = mu_S_c(q) + sigma_S_c(q) * randn   for each neuron of type q
        %
        % An empty mu_S_c falls back to S_c, so sigma alone adds spread around
        % the shared centre and mu alone gives the types different excitability
        % with no spread. The realized vector is S_c_vec (read-only, empty
        % unless heterogeneity was requested).
        %
        % Only 'logistic' and 'piecewise' take a centre: requesting
        % heterogeneity with 'tanh' or with activation_custom is an error. In
        % heterogeneous mode the activation_function handle is only valid for
        % length-n input.
        mu_S_c = []                     % 1 x C means ([] = use S_c for all types)
        sigma_S_c = []                  % 1 x C std devs ([] = zeros, no spread)

        % Seed for the setpoint draw. Empty derives it from rng_seeds(1), so a
        % sweep over network seeds also varies the setpoints while keeping the
        % draw off the stream that generated W. Set it to pin the draw.
        S_c_seed = []
        fs = 400
        T_range = [0, 50]
        T_plot
        % Integrator chosen by name: 'ode45' | 'ode15s' | 'rk4'. Passing a
        % handle errors. See SRNNModel2.ode_solver.
        ode_solver = 'ode45'
        ode_opts
        x0_std = 0.1
        % Additive Wiener noise on x, input-referred (units of u). Requires a
        % stochastic integrator when > 0; 0 is bit-identical to the ODE path.
        % See SRNNModel2.sigma_u_noise for the full rationale.
        sigma_u_noise = 0
        % Seed for the noise draw; empty derives it from rng_seeds(1).
        noise_seed = []
        % A NOISE SEED THAT CHANGES DURING THE RUN. Empty (the default) is
        % one path from noise_seed for the whole run, bit-identical to a
        % model without this property. Otherwise rows of [t_start, seed]:
        % the Wiener increments of every step that starts at or after
        % t_start come from that seed's path, up to the next row's
        % t_start; before the first row they come from noise_seed. Each
        % seed's path is the one it would give alone, read at the same
        % absolute time index, so copies of a network that share
        % noise_seed are bit-identical up to and including the state at
        % the first t_start and differ only after it, and a schedule
        % naming noise_seed itself reproduces the unscheduled run exactly
        % (wiener_increments has the definition). It is how
        % run_noise_switch_rollouts makes copies share their noise and
        % then stop sharing it. t_start must lie on the time grid,
        % strictly inside the run; times strictly increasing; seeds
        % integers. Ignored when no noise source is on. The release noise
        % below is spliced at the same steps.
        noise_seed_schedule = []
        % RELEASE NOISE (FD-027; route_model, "RELEASE NOISE"): spontaneous
        % synaptic release, a second noise source beside the Wiener term
        % on x. One value per PRESYNAPTIC cell type (1 x C; a scalar is
        % broadcast; [] = zeros = off, the default, and every result is
        % then what it was without these properties).
        %   release_rate   r_s, the mean spontaneous release drive, in the
        %                  units of the rate r
        %   release_sigma  sigma_gamma, its noise amplitude: the variance
        %                  of the release drive per unit time is
        %                  sigma_gamma^2
        % Over a step dt each presynaptic neuron j draws ONE gamma
        % increment dR_j >= 0 with mean r_s dt and variance
        % sigma_gamma^2 dt, independent of the state and shared by all its
        % routes, and its release drive over the step is r_j dt + dR_j
        % wherever a route releases:
        %   synaptic output   dTheta_j = F_j (r_j dt + dR_j), never negative
        %   pools             depleted by the same drive
        %   dendrites         tau_d dx_i = (-x_i + u_i) dt
        %                         + sum_j w_ij dTheta_j + sigma_u dW_i
        % SFA, facilitation and a calcium trace follow the rate r_j alone.
        % The Wiener term stays; either source alone, or both.
        % HOW IT IS INTEGRATED. The mean is in the drift: every route's
        % release drive is rho = r + r_s (a steady leak), so the Jacobian
        % and the top-K Lyapunov spectrum are those of the mean dynamics.
        % The zero-mean rest, dR - r_s dt, is a KICK after each whole
        % step of the integrator (release_kick, sde_fixed_step): pools by
        % the exact solution, so none can go negative, and
        % W dTheta / tau_d onto x with the W the drift uses.
        %   release_sigma = 0, release_rate > 0   the exact leak: no draw
        %       and no kick, on any integrator.
        %   release_sigma > 0   needs release_rate > 0 on that type and a
        %       stochastic integrator ('euler', 'heun', 'sra1'), like
        %       sigma_u_noise > 0.
        % The increments come from the run's noise seed (noise_seed, or
        % rng_seeds(1) + 224737) through release_increments, which draws
        % each step from its own substream: a run integrated in segments
        % consumes what a single pass does, and noise_seed_schedule
        % splices them where it splices the Wiener path. Refused with
        % std_zero_floor on a route with depression (a kick can take the
        % factor below the floor).
        release_rate = []
        release_sigma = []
        input_config
        u_ex_scale = 1.0
        rng_seeds = [1 2]
        reps = 1
        lya_method = 'benettin'
        lya_T_interval
        % Rescaling interval (s). Empty takes the per-method default, 0.02 for
        % 'benettin' and 0.1 for 'qr' and 'topk'. Must be an integer multiple
        % of 1/fs and at least 3/fs. See SRNNModel2.lya_dt.
        lya_dt = []
        % Number of exponents for lya_method = 'topk' (the K largest, by the
        % discrete QR method on an N x K tangent basis; see lyapunov_topk).
        % 0 means all N. Ignored by 'benettin' (always 1) and 'qr' (always N).
        lya_K = 10
        % RETRY ON AN UNRESOLVED DIMENSION. The Kaplan-Yorke dimension needs
        % the cumulative sum of the spectrum to cross zero within the K
        % exponents computed; when it does not (D_KY_resolved false) and
        % lya_K_auto is true, compute_lyapunov doubles K on the SAME stored
        % trajectory until it resolves or K reaches lya_K_max (capped at N).
        % Spectra nest across K, so the retry reproduces the first exponents
        % exactly and appends the rest. The result records K_used, retries
        % and n_positive_at_K (the positive part may be truncated, so h_KS
        % is then only a lower bound). Ignored when lya_K = 0 (all N).
        lya_K_auto = true
        lya_K_max = 30
        % Seconds of Lyapunov iteration before lya_T_interval(1) during which
        % the perturbation (Benettin) or basis Q (QR) aligns with the leading
        % direction without accumulating. Clamped to T_range(1) with a warning
        % when the run does not start early enough. Too short a warmup biases
        % the exponent, and QR needs more of it than Benettin -- see
        % SRNNModel2.lya_warmup for the measured convergence table.
        lya_warmup = 5
        filter_local_lya = false
        lya_filter_order = 2
        lya_filter_cutoff = 0.25
        store_full_state = false
        store_decimated_state = true
        plot_deci
        plot_freq = 10
    end

    properties (Dependent)
        alpha
        default_val                     % F = 1/sqrt(N*alpha*(2-alpha)) (Harris 2023)
        mu_tilde                        % C x C absolute block means    = relative * F
        sigma_tilde                     % C x C absolute block std devs = relative * F
        R                               % Bulk spectral radius (generalizes Harris Eq. 18)
        R_gain1                         % ... at level_of_chaos = 1: the unit of self_feedback
        lambda_O                       % Outlier eigenvalues, descending by magnitude

        % Scalar aliases into mu_tilde_relative / sigma_tilde_relative for the
        % two-type case, named (post, pre) -- mu_EI is "E receives from I".
        % These exist so a single block can be a SWEEP AXIS: ParamSpaceAnalysis2
        % passes each grid parameter as a constructor name-value pair, so the
        % thing being swept has to be a settable property in its own right.
        % Reading or writing one on a model with other than 2 types errors.
        mu_EE_relative
        mu_EI_relative
        mu_IE_relative
        mu_II_relative
        sigma_EE_relative
        sigma_EI_relative
        sigma_IE_relative
        sigma_II_relative

        % Two more aliases for the same reason: a sweep axis has to be a
        % settable property, and f / tau_a are a row and a cell array.
        %   f_E     -- the excitatory fraction as a SCALAR; writing it sets
        %              f = [v, 1-v], so the two types stay a partition. Two-type
        %              only, like the block aliases above.
        %   tau_a_E -- tau_a of the FIRST cell type as a plain numeric row, so
        %              add_vector_parameter can sweep the SFA timescales.
        %              Guarded on the first type actually being named E.
        f_E
        tau_a_E
        %   tau_a_EI -- ONE ladder written to EVERY cell type (2026-09-14). The
        %              paper's sfaEI presets adapt E and I with the same ladder,
        %              and the tau sweep must move both; tau_a_E moves E only.
        %              Reading it asserts the ladders are equal
        %              (SRNNCellTypePairs:TauAMismatch). Two-type only.
        tau_a_EI
        %   self_coupling -- the signed diagonal of W in multiples of R_W
        %              (1 x C): W_ii = +s R_W, s < 0 negative and s > 0
        %              positive feedback. An alias of self_feedback with the
        %              sign reversed (self_feedback = -s); see that property.
        %              Any number of types.
        self_coupling
        %   release_rate_all, release_sigma_all -- ONE spontaneous release
        %              rate, and one release-noise amplitude, for EVERY
        %              cell type, as scalars: a sweep axis has to be a
        %              scalar property, and release_rate / release_sigma
        %              are 1 x C rows. Writing one sets every type;
        %              reading one asserts the types agree
        %              (SRNNCellTypePairs:ReleaseMismatch). Any number of
        %              types.
        release_rate_all
        release_sigma_all
        activation_function             % Built from activation + S_a/S_c
        activation_function_derivative
        sigma_x_raw                     % Raw diffusion coefficient = sigma_u_noise / tau_d (n x 1 with a per-neuron tau_d, after build)
        x_noise_std                     % Nominal stationary std of x from noise alone (n x 1 likewise)
        n_per_type
        type_indices
        cell_indices
        n_b_pairs
        n_g_pairs
        N_sys_eqs
    end

    properties (SetAccess = protected)
        % Realized per-neuron nonlinearity setpoints (n x 1), drawn by
        % build_setpoints() from mu_S_c / sigma_S_c. EMPTY means every neuron
        % shares the scalar S_c, which is the default and keeps every code path
        % on the scalar branch.
        S_c_vec = []

        % Realised per-neuron SFA ladders, drawn by build_tau_a_matrix() from
        % tau_a / tau_a_spread: a 1 x C cell, tau_a_matrix{q} is n_q x n_a(q)
        % (one ROW per neuron of type q, columns in the order of tau_a{q};
        % n_q x 0 for a type without SFA). EMPTY when every spread is zero,
        % which keeps every downstream path on the shared-row branch and the
        % results bit-identical to a model without this feature. The physics
        % never reads this directly: get_params() emits params.tau_a_matrix{q}
        % at that size in both cases (the nominal row replicated when this is
        % empty), so dynamics_fast, compute_Jacobian_fast and jacobian_times
        % have one code path.
        tau_a_matrix = []
        % Per type, how many neurons' end draws were pushed apart to the
        % minimum log-separation floor by the last build (see
        % build_tau_a_matrix). Zeros when no spread was drawn.
        tau_a_clipped = []

        % Realized per-neuron dendritic time constants (n x 1, network
        % order), set by build_tau_d() from tau_d_values or from the draw
        % behind tau_d_spread. EMPTY when neither is requested: every
        % neuron then has the scalar tau_d. The physics never reads this
        % directly: get_params() emits params.tau_d_vec, always n x 1 (the
        % scalar replicated when this is empty).
        tau_d_vector = []

        % What build_synapse_spread() drew for std_spread / stf_spread:
        % the standard normals, n x Q, one ROW PER NEURON (all neurons, in
        % network order) and one column per quantity in the fixed order of
        % route_model ("THE SPREAD"). Every column is drawn for every
        % neuron whatever its routes use, and randn fills column by
        % column, so the leading columns are the same numbers whatever Q
        % is: Q is max(5, 2 M + 1) for depression and max(4, 3 L + 1) for
        % facilitation, M and L the largest numbers of depression and
        % facilitation components on any route of the model (so 5 and 4
        % unless a product route has three or more components, or two or
        % more facilitation components). EMPTY when the mechanism's spread
        % is zero for every type: nothing is drawn.
        std_draws = []
        stf_draws = []
        % Per presynaptic type, how many neurons the chain's ordering rule
        % moved on at least one of the type's routes in the last build.
        % Zeros when nothing was drawn.
        std_clipped = []

        % Pre-generated noise increments for the current run (the Wiener
        % tensors, and the release kick with its increments when the release
        % noise is on; build_noise lists the fields), or empty. Built at the
        % top of run(), kept alive through compute_lyapunov so Benettin
        % sees the same path, then cleared. Regenerable from noise_seed, so it
        % is never saved. See SRNNModel2.noise_increments.
        noise_increments = []

        W
        is_built = false
        t_ex
        u_ex
        u_interpolant
        S0
        cached_params
        t_out
        S_out
        plot_data
        lya_results
        has_run = false
        dead_state_count = 0
    end

    methods
        function obj = SRNNCellTypePairs(varargin)
            obj.set_defaults();
            if mod(numel(varargin), 2) ~= 0
                error('SRNNCellTypePairs:InvalidInput', ...
                    'Constructor arguments must be name-value pairs.');
            end
            supplied = string(varargin(1:2:end));
            required = ["n_cellTypes", "cell_type_names", "f", ...
                "mu_tilde_relative", "sigma_tilde_relative"];
            missing = required(~ismember(required, supplied));
            if ~isempty(missing)
                error('SRNNCellTypePairs:MissingConfig', ...
                    'Required constructor properties: %s.', strjoin(cellstr(missing), ', '));
            end
            % These became Dependent (computed from the settable names given
            % here), so assigning them would raise MATLAB's generic read-only
            % error. isprop() is true for Dependent properties, so check first.
            renamed = struct( ...
                'mu_tilde',    'mu_tilde_relative', ...
                'sigma_tilde', 'sigma_tilde_relative', ...
                'activation_function',            'activation', ...
                'activation_function_derivative', 'activation', ...
                'sigma_x_raw',  'sigma_u_noise', ...
                'x_noise_std',  'sigma_u_noise');
            for k = 1:2:numel(varargin)
                name = varargin{k};
                if ~(ischar(name) || (isstring(name) && isscalar(name)))
                    error('SRNNCellTypePairs:UnknownProperty', ...
                        'Property names must be character vectors or strings.');
                end
                name = char(name);
                if isfield(renamed, name)
                    error('SRNNCellTypePairs:RenamedProperty', ...
                        ['''%s'' is now a computed (Dependent) property; set ''%s'' ' ...
                        'instead. The tildes are held in multiples of ' ...
                        'F = default_val, the nonlinearity is chosen by name, and ' ...
                        'the noise is held input-referred in the units of u.'], ...
                        name, renamed.(name));
                end
                if ~isprop(obj, name)
                    error('SRNNCellTypePairs:UnknownProperty', ...
                        'Unknown property: %s', name);
                end
                if strcmp(name, 'ode_solver')
                    % Fail here rather than at the first solver call, and give
                    % the handle-to-name mapping while the caller can see it.
                    check_ode_solver(varargin{k + 1}, 'SRNNCellTypePairs');
                end
                obj.(name) = varargin{k + 1};
            end
            obj.complete_type_defaults();
            obj.validate();
            if isempty(obj.plot_deci)
                obj.plot_deci = max(1, round(obj.fs / obj.plot_freq));
            end
        end

        function val = get.default_val(obj)
            % F = 1/sqrt(N*alpha*(2-alpha)), the factor that yields R = 1 when
            % every tilde equals 1 (Harris 2023). Unchanged by block or
            % multi-type structure: setting all tildes equal reduces the block
            % radius to Harris Eq. (18).
            %
            % F_tracks_network = false pins F to (F_ref_n, F_ref_indegree) so a
            % sweep over n or indegree leaves the weight distribution fixed.
            % This does NOT freeze the network: build_network still passes the
            % real alpha, so connectivity tracks the current n/indegree.
            if obj.F_tracks_network
                n_F = obj.n;         a_F = obj.alpha;
            else
                n_F = obj.F_ref_n;   a_F = obj.F_ref_indegree / obj.F_ref_n;
            end
            val = 1 / sqrt(n_F * a_F * (2 - a_F));
        end

        function val = get.mu_tilde(obj)
            val = SRNNCellTypePairs.scale_tilde_mat( ...
                obj.expand_block(obj.mu_tilde_relative), obj.default_val);
        end

        function val = get.sigma_tilde(obj)
            val = SRNNCellTypePairs.scale_tilde_mat( ...
                obj.expand_block(obj.sigma_tilde_relative), obj.default_val);
        end

        function val = get.R(obj)
            % Perron root of the block variance matrix V(a,b) = n*f_b*sigma_s_sq,
            % generalizing Harris Eq. (18); see RMTBlocks.R.
            val = obj.R_gain1 * obj.level_of_chaos;
        end

        function val = get.R_gain1(obj)
            % The bulk radius the block statistics give at level_of_chaos = 1.
            % A property of its own because self_feedback is measured in it:
            % the gain must not rescale the self-feedback, and R / level_of_chaos
            % is undefined at gain 0.
            V = obj.n * (obj.f .* obj.block_sigma_s_sq());
            val = sqrt(max(0, max(real(eig(V)))));
        end

        function val = get.lambda_O(obj)
            % Outliers of E[W], descending by MAGNITUDE (in an
            % inhibition-dominated network the dominant one is large and
            % negative). Generalizes Harris Eq. (17); see RMTBlocks.lambda_O.
            K = obj.n * (obj.f .* (obj.alpha * obj.mu_tilde));
            lam = eig(K) * obj.level_of_chaos;
            [~, order] = sort(abs(lam), 'descend');
            val = lam(order);
        end

        % --- Two-type scalar block aliases -----------------------------------
        function v = get.mu_EE_relative(obj),    v = obj.get_block('mu', 1, 1); end
        function v = get.mu_EI_relative(obj),    v = obj.get_block('mu', 1, 2); end
        function v = get.mu_IE_relative(obj),    v = obj.get_block('mu', 2, 1); end
        function v = get.mu_II_relative(obj),    v = obj.get_block('mu', 2, 2); end
        function v = get.sigma_EE_relative(obj), v = obj.get_block('sigma', 1, 1); end
        function v = get.sigma_EI_relative(obj), v = obj.get_block('sigma', 1, 2); end
        function v = get.sigma_IE_relative(obj), v = obj.get_block('sigma', 2, 1); end
        function v = get.sigma_II_relative(obj), v = obj.get_block('sigma', 2, 2); end

        function set.mu_EE_relative(obj, v),    obj.set_block('mu', 1, 1, v); end
        function set.mu_EI_relative(obj, v),    obj.set_block('mu', 1, 2, v); end
        function set.mu_IE_relative(obj, v),    obj.set_block('mu', 2, 1, v); end
        function set.mu_II_relative(obj, v),    obj.set_block('mu', 2, 2, v); end
        function set.sigma_EE_relative(obj, v), obj.set_block('sigma', 1, 1, v); end
        function set.sigma_EI_relative(obj, v), obj.set_block('sigma', 1, 2, v); end
        function set.sigma_IE_relative(obj, v), obj.set_block('sigma', 2, 1, v); end
        function set.sigma_II_relative(obj, v), obj.set_block('sigma', 2, 2, v); end

        % --- Scalar / row aliases for the remaining per-type sweep axes -------
        function v = get.f_E(obj)
            obj.assert_two_types();
            if isempty(obj.f)
                v = [];
            else
                v = obj.f(1);
            end
        end

        function set.f_E(obj, v)
            obj.assert_two_types();
            if ~isscalar(v) || ~isfinite(v) || v <= 0 || v >= 1
                error('SRNNCellTypePairs:InvalidParams', ...
                    'f_E must be a scalar strictly between 0 and 1.');
            end
            obj.f = [v, 1 - v];
        end

        function v = get.tau_a_E(obj)
            obj.assert_first_type_is_E();
            if isempty(obj.tau_a)
                v = [];
            else
                v = obj.tau_a{1};
            end
        end

        function set.tau_a_E(obj, v)
            obj.assert_first_type_is_E();
            % tau_a is completed to a 1 x C cell by complete_type_defaults, which
            % runs AFTER the constructor's name-value loop -- so this setter has
            % to be able to create the cell itself.
            if ~iscell(obj.tau_a) || numel(obj.tau_a) ~= obj.n_cellTypes
                obj.tau_a = cell(1, obj.n_cellTypes);
            end
            obj.tau_a{1} = reshape(v, 1, []);
        end

        function v = get.tau_a_EI(obj)
            obj.assert_first_type_is_E();
            if isempty(obj.tau_a)
                v = [];
                return;
            end
            v = reshape(obj.tau_a{1}, 1, []);
            for q = 2:numel(obj.tau_a)
                if ~isequal(reshape(obj.tau_a{q}, 1, []), v)
                    error('SRNNCellTypePairs:TauAMismatch', ...
                        ['tau_a_EI reads one shared SFA ladder, but tau_a{%d} (%s) differs ' ...
                         'from tau_a{1} (%s). Read tau_a directly.'], q, ...
                        mat2str(obj.tau_a{q}, 4), mat2str(v, 4));
                end
            end
        end

        function set.tau_a_EI(obj, v)
            obj.assert_first_type_is_E();
            if obj.n_cellTypes ~= 2
                error('SRNNCellTypePairs:TwoTypeAliasOnly', ...
                    'tau_a_EI is a two-type alias (E and I); this model has %d cell types.', ...
                    obj.n_cellTypes);
            end
            % Same construction caveat as set.tau_a_E: the cell may not exist yet.
            if ~iscell(obj.tau_a) || numel(obj.tau_a) ~= obj.n_cellTypes
                obj.tau_a = cell(1, obj.n_cellTypes);
            end
            for q = 1:obj.n_cellTypes
                obj.tau_a{q} = reshape(v, 1, []);
            end
        end

        function v = get.self_coupling(obj)
            % The sign reversal of self_feedback. A zero reads as +0, not
            % -0, so a printed default says 0.
            v = -obj.self_feedback;
            v(v == 0) = 0;
        end

        function set.self_coupling(obj, v)
            % Writes self_feedback, which complete_type_defaults broadcasts
            % and validate checks, so the alias takes the same shapes (empty,
            % scalar, 1 x C) and refuses the same values. Non-numeric input
            % is passed through unchanged for validate to reject.
            if isnumeric(v)
                v = -v;
                v(v == 0) = 0;
            end
            obj.self_feedback = v;
        end

        function v = get.release_rate_all(obj)
            v = obj.shared_type_value('release_rate');
        end

        function set.release_rate_all(obj, v)
            obj.release_rate = SRNNCellTypePairs.scalar_for_all_types(v, 'release_rate_all');
        end

        function v = get.release_sigma_all(obj)
            v = obj.shared_type_value('release_sigma');
        end

        function set.release_sigma_all(obj, v)
            obj.release_sigma = SRNNCellTypePairs.scalar_for_all_types(v, 'release_sigma_all');
        end

        function set.verbose(obj, v)
            obj.verbose = verbose_name(v);

        end

        function val = get.activation_function(obj)
            val = obj.build_activation(1);
        end

        function val = get.activation_function_derivative(obj)
            val = obj.build_activation(2);
        end

        function value = get.alpha(obj)
            value = obj.indegree / obj.n;
        end

        function value = get.n_per_type(obj)
            % CUMULATIVE ROUNDING, and it must stay that way: this is the same
            % formula RMTBlocks.get.n_per_type uses, and W is built from the
            % RMTBlocks partition while the whole state vector is indexed by
            % THIS one. The two have to be the same function of (n, f).
            %
            % Until 2026-09-02 this used RMTCellTypes.allocate_counts, which
            % partitions by LARGEST REMAINDER. That agrees with cumulative
            % rounding for every C = 2 model (proven, and 0 divergences in 4000
            % random two-type trials) but disagrees for ~22% of C >= 3 draws --
            % and where it disagreed, the model applied type-q parameters to a
            % neuron whose outgoing synapses W had built as type-q'. At n = 10,
            % f = [1/3 1/3 1/3] the model called neuron 4 excitatory while every
            % weight in its W column was negative. Silent: no error, no warning,
            % a Dale's-law violation visible only by reading the column signs
            % back out of W. See scripts/tests/test_celltype_partition.m.
            if isempty(obj.f) || isempty(obj.n)
                value = [];
            else
                boundaries = round(cumsum(reshape(obj.f, 1, [])) * obj.n);
                boundaries(end) = obj.n;        % guard against rounding drift
                value = diff([0, boundaries]);
            end
        end

        function value = get.type_indices(obj)
            counts = obj.n_per_type;
            if isempty(counts)
                value = {};
                return;
            end
            value = cell(1, numel(counts));
            first = 1;
            for q = 1:numel(counts)
                last = first + counts(q) - 1;
                value{q} = first:last;
                first = last + 1;
            end
        end

        function value = get.cell_indices(obj)
            value = struct();
            if isempty(obj.cell_type_names)
                return;
            end
            indices = obj.type_indices;
            for q = 1:obj.n_cellTypes
                value.(obj.cell_type_names{q}) = indices{q};
            end
        end

        function value = get.sigma_x_raw(obj)
            % Coefficient the integrator multiplies dW by; sigma_u_noise is
            % input-referred and u enters dx/dt divided by tau_d. One
            % coefficient per neuron (n x 1) once build() has realized a
            % per-neuron tau_d: neuron i gets sigma_u_noise / tau_i.
            if isempty(obj.tau_d_vector)
                value = obj.sigma_u_noise / obj.tau_d;
            else
                value = obj.sigma_u_noise ./ obj.tau_d_vector;
            end
        end

        function value = get.x_noise_std(obj)
            % Nominal stationary std of x from noise alone (W = 0, u = 0);
            % n x 1 with a per-neuron tau_d, like sigma_x_raw.
            if isempty(obj.tau_d_vector)
                value = obj.sigma_u_noise / sqrt(2 * obj.tau_d);
            else
                value = obj.sigma_u_noise ./ sqrt(2 .* obj.tau_d_vector);
            end
        end

        function value = get.n_a(obj)
            % Derived from tau_a, which is authoritative. Empty before
            % complete_type_defaults has run, so callers reached during
            % construction still see a sensible [].
            if isempty(obj.tau_a) || ~iscell(obj.tau_a)
                value = [];
            else
                value = cellfun(@numel, obj.tau_a);
            end
        end

        function value = get.N_sys_eqs(obj)
            if isempty(obj.n_a) || isempty(obj.n_cellTypes)
                value = obj.n;
            else
                pair = obj.compile_synapse_config();
                pair_counts = sum(pair.n_b + pair.n_g, 2)';
                value = obj.n + sum(obj.n_per_type .* obj.n_a) + ...
                    sum(obj.n_per_type .* pair_counts);
            end
        end

        function value = get.n_b_pairs(obj)
            value = obj.compile_synapse_config().n_b;
        end

        function value = get.n_g_pairs(obj)
            value = obj.compile_synapse_config().n_g;
        end

        function build(obj)
            obj.complete_type_defaults();
            obj.validate();
            obj.build_network();
            obj.build_stimulus();
            obj.cached_params = obj.get_params();
            obj.is_built = true;
            vprintf(obj.verbose, 'verbose', 'SRNNCellTypePairs built successfully. Ready to run.\n');
        end

        function run(obj)
            if ~obj.is_built
                error('SRNNCellTypePairs:NotBuilt', ...
                    'Model must be built before running. Call build() first.');
            end

            params = obj.cached_params;
            params.u_interpolant = obj.u_interpolant;
            dt = 1 / obj.fs;
            if isempty(obj.ode_opts)
                jacobian = @(~, S) SRNNCellTypePairs.compute_Jacobian_fast(S, params);
                obj.ode_opts = odeset('RelTol', 1e-9, 'AbsTol', 1e-9, ...
                    'MaxStep', dt, 'Jacobian', jacobian);
            end
            rhs = @(t, S) SRNNCellTypePairs.dynamics_fast(t, S, params);

            % Pre-generate the noise increments (a no-op when neither the
            % Wiener term nor the release noise is on) before both the
            % trajectory and compute_lyapunov, since Benettin re-integrates
            % segments against the same increments, through the same
            % solver closure: its perturbed trajectory gets the release
            % kicks of the same steps.
            obj.build_noise();

            vprintf(obj.verbose, 'verbose', 'Integrating SRNNCellTypePairs equations\n');
            tic;
            [t_raw, S_raw] = obj.integrate(rhs, obj.t_ex, obj.S0);
            vprintf(obj.verbose, 'verbose', 'Integration complete in %.2f seconds.\n', toc);
            if numel(t_raw) ~= numel(obj.t_ex) || ...
                    max(abs(t_raw(:) - obj.t_ex(:))) > 1e-9
                error('SRNNCellTypePairs:TimeMismatch', ...
                    'ODE solver output times do not match requested times.');
            end

            obj.t_out = t_raw;
            obj.S_out = S_raw;
            if ~strcmpi(obj.lya_method, 'none')
                obj.compute_lyapunov();
                if obj.filter_local_lya
                    obj.filter_lyapunov();
                end
            else
                obj.lya_results = struct();
            end
            if obj.store_decimated_state
                obj.decimate_and_unpack();
            end
            if ~obj.store_full_state
                obj.S_out = [];
            end
            % The noise tensor has done its job (trajectory + Benettin) and is
            % the largest thing on the object; drop it. Regenerable from
            % noise_seed, so nothing is lost.
            obj.noise_increments = [];
            obj.has_run = true;
            vprintf(obj.verbose, 'verbose', 'Simulation complete.\n');
        end

        function [t_out, S_out] = integrate(obj, rhs, tspan, S0)
            % INTEGRATE Run the trajectory integrator named by ode_solver.
            % Twin of SRNNModel2.integrate; the classes are duck-typed
            % siblings and share no implementation.
            solver = resolve_solver(obj.ode_solver, obj.noise_increments, 'SRNNCellTypePairs');
            [t_out, S_out] = solver(rhs, tspan, S0, obj.ode_opts);
        end

        function build_noise(obj)
            % BUILD_NOISE Pre-generate the noise increments for this run.
            % Twin of SRNNModel2.build_noise for the Wiener term; see there
            % for the reasoning.
            %
            % NOISE IS ON WHEN EITHER SOURCE IS ON: the Wiener term on x
            % (sigma_u_noise > 0) or the release noise (any
            % release_sigma > 0). With both off noise_increments stays
            % empty and the integrator takes its deterministic path. The
            % struct is the one sde_fixed_step reads:
            %   xi1, xi2, t0, fs, sigma, idx   the Wiener term; xi1 and xi2
            %                    are empty and sigma is 0 when it is off
            % and, only when the release noise is on,
            %   kick, kick_steps  the kick applied after each step
            %                    (release_kick with that step's increments)
            %   release          what the kick consumes, for whoever needs
            %                    the realized release afterwards: dRc, the
            %                    centered increments dR - r_s dt, n x n_steps
            %                    (zero rows for a type without release
            %                    noise), and the seed they were drawn from.
            obj.noise_increments = [];
            wiener_on = obj.sigma_u_noise ~= 0;
            release_on = any(obj.release_sigma > 0);
            if ~wiener_on && ~release_on
                return;
            end

            seed = obj.noise_base_seed();

            % The draw, and the splice when noise_seed_schedule names later
            % seeds, is wiener_increments; with no schedule it is the draw
            % this method always made (xi1 then xi2 from one twister
            % stream, the global stream restored).
            n_steps = numel(obj.t_ex) - 1;
            xi1 = [];
            xi2 = [];
            if wiener_on
                [xi1, xi2] = wiener_increments(obj.n, n_steps, seed, ...
                    obj.noise_seed_schedule, obj.t_ex(1), obj.fs, 'SRNNCellTypePairs');
            end

            % layout.x names the dendritic block directly, so unlike
            % SRNNModel2 this class does not have to derive it from N_sys_eqs.
            obj.noise_increments = struct( ...
                'xi1', xi1, 'xi2', xi2, ...
                't0', obj.t_ex(1), 'fs', obj.fs, ...
                'sigma', obj.sigma_x_raw, ...
                'idx', obj.cached_params.state_layout.x);

            if release_on
                params = obj.cached_params;
                [rate, sigma] = obj.release_noise_rows();
                % Centered on the mean r_s dt, which is in the drift. A type
                % without release noise has no kick: its rows are the leak
                % minus itself (the generator's own expression), zero.
                dRc = release_increments(rate, sigma, obj.fs, [1, n_steps], seed, ...
                    obj.noise_seed_schedule, obj.t_ex(1), n_steps, 'SRNNCellTypePairs') ...
                    - rate .* (1 / obj.fs);
                obj.noise_increments.kick = ...
                    @(S, j) SRNNCellTypePairs.release_kick(S, dRc(:, j), params);
                obj.noise_increments.kick_steps = n_steps;
                obj.noise_increments.release = struct('dRc', dRc, 'seed', seed);
            end
        end

        function seed = noise_base_seed(obj)
            % NOISE_BASE_SEED The seed both noise sources are drawn from:
            % noise_seed, or rng_seeds(1) + 224737 when it is empty. (The
            % release increments add their own offset: release_increments.)
            seed = obj.noise_seed;
            if isempty(seed)
                seed = obj.rng_seeds(1) + 224737;
            end
        end

        function [rate, sigma] = release_noise_rows(obj)
            % RELEASE_NOISE_ROWS r_s and sigma_gamma of every presynaptic
            % neuron, n x 1 each, in type order: its cell type's
            % release_rate and release_sigma, as release_increments takes
            % them. For a built model.
            params = obj.cached_params;
            rate = zeros(obj.n, 1);
            sigma = zeros(obj.n, 1);
            for q = 1:obj.n_cellTypes
                rate(params.type_indices{q}) = obj.release_rate(q);
                sigma(params.type_indices{q}) = obj.release_sigma(q);
            end
        end

        function compute_lyapunov(obj)
            if isempty(obj.S_out)
                error('SRNNCellTypePairs:NoStateData', 'State data are not available.');
            end
            if isempty(obj.lya_T_interval)
                if obj.T_range(2) >= 15
                    obj.lya_T_interval = [obj.T_range(1) + 15, obj.T_range(2)];
                else
                    obj.lya_T_interval = obj.T_range;
                end
            end
            params = obj.cached_params;
            params.u_interpolant = obj.u_interpolant;
            rhs = @(t, S) SRNNCellTypePairs.dynamics_fast(t, S, params);
            obj.lya_results = SRNNCellTypePairs.compute_lyapunov_exponents_internal( ...
                obj.lya_method, obj.S_out, obj.t_out, 1 / obj.fs, obj.fs, ...
                obj.lya_T_interval, obj.lya_warmup, obj.lya_dt, params, ...
                obj.ode_opts, ...
                resolve_solver(obj.ode_solver, obj.noise_increments, 'SRNNCellTypePairs'), rhs, ...
                obj.lya_K, obj.rng_seeds(1) + 424242, obj.lya_K_auto, obj.lya_K_max, obj.verbose, ...
                obj.lyapunov_start_vector());
            if isfield(obj.lya_results, 'LLE')
                vprintf(obj.verbose, 'verbose', 'Largest Lyapunov Exponent: %.4f\n', obj.lya_results.LLE);
            end
        end

        function S = lya_summary(obj)
            % LYA_SUMMARY The scalar Lyapunov measures of the last run, one struct.
            %
            %   S = model.lya_summary()
            %
            % Every consumer that wants "the numbers" (ParamSpaceAnalysis2's
            % per-job result, the stages, the tables) reads this rather than
            % lya_results, so the definitions live in one place and both
            % estimators fill the same fields -- NaN where a method cannot
            % supply one. Fields (see lya_summary_fields for the scalar list):
            %
            %   LLE              lambda_1 (either method)
            %   lambda_2, lambda_gap = lambda_1 - lambda_2   (topk / qr, K >= 2)
            %   n_positive, h_KS_bits, D_KY, D_KY_resolved (0/1)   (topk / qr)
            %   K_used, retries, n_positive_at_K (0/1: the positive part may be
            %                    truncated, h_KS_bits is then a lower bound)
            %   cond_max, orth_defect_max      the propagator's conditioning
            %   lambda_1_drift   finite-time lambda_1 at the end of the
            %                    accumulation window minus at three quarters
            %                    of it: a convergence check (either method)
            %   frac_local_positive, p95_finite_0p2s, mean_positive_excursion_s
            %                    TRANSIENT DIVERGENCE of the leading direction
            %                    over the accumulation window, from its local
            %                    rate series (see transient_divergence)
            %   lead_frac_x/_sfa/_std/_stf   norm^2 fractions of the leading
            %                    basis vector in the x / a / b / g blocks (topk)
            %   local_rate_lead, t_lya_lead  the leading local-rate series over
            %                    the accumulation window (vectors, not scalars)
            %
            % The transient scalars use the UNFILTERED local rates, so they do
            % not depend on filter_local_lya.
            names = SRNNCellTypePairs.lya_summary_fields();
            S = cell2struct(num2cell(nan(numel(names), 1)), names(:), 1);
            S.local_rate_lead = [];
            S.t_lya_lead = [];
            r = obj.lya_results;
            if isempty(r) || ~isstruct(r) || ~isfield(r, 'LLE')
                return;
            end
            S.LLE = r.LLE;
            if isfield(r, 'LE_spectrum')
                spec = r.LE_spectrum(:);
                if numel(spec) >= 2
                    S.lambda_2 = spec(2);
                    S.lambda_gap = spec(1) - spec(2);
                end
                if isfield(r, 'n_positive')
                    S.n_positive = r.n_positive;
                    S.h_KS_bits = r.h_KS_bits;
                    S.D_KY = r.D_KY;
                    S.D_KY_resolved = double(r.D_KY_resolved);
                    S.cond_max = r.cond_max;
                    S.orth_defect_max = r.orth_defect_max;
                    S.K_used = r.K;
                    if isfield(r, 'retries'); S.retries = r.retries; else; S.retries = 0; end
                    S.n_positive_at_K = double(r.n_positive >= r.K);
                end
            end
            % Finite-time and local series of the leading direction.
            if isfield(r, 'finite_LE_spectrum_t')
                finite = r.finite_LE_spectrum_t(:, 1);
                local  = r.local_LE_spectrum_t(:, 1);
            elseif isfield(r, 'finite_lya')
                finite = r.finite_lya(:);
                local  = r.local_lya(:);
            else
                return;
            end
            in_window = ~isnan(finite);
            if any(in_window)
                fin_win = finite(in_window);
                k34 = max(1, round(0.75 * numel(fin_win)));
                S.lambda_1_drift = fin_win(end) - fin_win(k34);
                lead = local(in_window);
                T = SRNNCellTypePairs.transient_divergence(lead, r.lya_dt, 0.2);
                S.frac_local_positive = T.frac_positive;
                S.p95_finite_0p2s = T.p95_finite;
                S.mean_positive_excursion_s = T.mean_excursion_s;
                S.local_rate_lead = lead;
                S.t_lya_lead = r.t_lya(in_window);
            end
            if isfield(r, 'Q_final') && ~isempty(obj.cached_params)
                B = SRNNCellTypePairs.leading_vector_blocks(r.Q_final(:, 1), ...
                    obj.cached_params.state_layout);
                S.lead_frac_x = B.x; S.lead_frac_sfa = B.sfa;
                S.lead_frac_std = B.std; S.lead_frac_stf = B.stf;
            end
        end

        function filter_lyapunov(obj)
            if isempty(obj.lya_results) || ~isfield(obj.lya_results, 'lya_fs')
                return;
            end
            Wn = obj.lya_filter_cutoff / (obj.lya_results.lya_fs / 2);
            [bf, af] = butter(obj.lya_filter_order, Wn, 'low');
            if isfield(obj.lya_results, 'local_lya')
                obj.lya_results.local_lya = filtfilt(bf, af, obj.lya_results.local_lya);
            end
            if isfield(obj.lya_results, 'local_LE_spectrum_t')
                for col = 1:size(obj.lya_results.local_LE_spectrum_t, 2)
                    obj.lya_results.local_LE_spectrum_t(:, col) = filtfilt( ...
                        bf, af, obj.lya_results.local_LE_spectrum_t(:, col));
                end
            end
        end

        function params = get_params(obj)
            params = struct();
            params.n = obj.n;
            params.indegree = obj.indegree;
            params.alpha = obj.alpha;
            params.n_cellTypes = obj.n_cellTypes;
            params.cell_type_names = obj.cell_type_names;
            params.f = obj.f;
            params.n_per_type = obj.n_per_type;
            params.type_indices = obj.type_indices;
            params.cell_indices = obj.cell_indices;
            params.mu_tilde = obj.mu_tilde;
            params.sigma_tilde = obj.sigma_tilde;
            params.level_of_chaos = obj.level_of_chaos;
            params.n_a = obj.n_a;
            params.tau_a = obj.tau_a;
            % THE LADDERS THE PHYSICS READS: always n_q x n_a(q) per type -- the
            % realised per-neuron draw when tau_a_spread > 0, else the nominal
            % row replicated -- so the three sites that divide by tau
            % (dynamics_fast, compute_Jacobian_fast, jacobian_times) have one
            % code path and cannot disagree about which tau a neuron has.
            params.tau_a_spread = obj.tau_a_spread;
            params.tau_a_matrix = cell(1, obj.n_cellTypes);
            for q = 1:obj.n_cellTypes
                if ~isempty(obj.tau_a_matrix)
                    params.tau_a_matrix{q} = obj.tau_a_matrix{q};
                else
                    params.tau_a_matrix{q} = repmat(reshape(obj.tau_a{q}, 1, []), ...
                        obj.n_per_type(q), 1);
                end
            end
            params.c = obj.c;
            % THE ADAPTATION SCALING ACTUALLY APPLIED, computed once here so the
            % dynamics and every Jacobian block cannot drift apart. There are
            % seven sites that scale an adaptation term; giving them one derived
            % quantity to read is what stops a partial edit leaving the analytic
            % Jacobian disagreeing with the RHS -- a discrepancy only
            % test_SRNNCellTypePairs' finite-difference check would ever catch.
            %
            % c is the TOTAL adaptation budget, divided by the number of
            % timescales sharing it. Every a_k relaxes to the rate
            % (da_k/dt = (-a_k + r)/tau_k), so sum_k a_k -> K*r at steady state
            % whatever the taus are, and c*sum would scale linearly with K.
            % Dividing makes the steady-state adaptation c*r exactly,
            % independent of how many timescales carry it -- so changing K in a
            % condition changes the TIMESCALE STRUCTURE without also changing
            % the adaptation STRENGTH.
            %
            % max(1, .) guards K = 0, where there are no a-states at all and the
            % term is absent anyway. (min(1, .) would not: min(1,0) is 0.)
            params.c_eff = obj.c ./ max(1, obj.n_a);
            % THE ROUTES. params.route (filled in below, once the layout is
            % known) is what the dynamics, both Jacobians and the unpacking
            % evaluate: per route its model, the model's per-neuron
            % parameters P and the route's rows of the state vector. The
            % fields that follow here are the NOMINAL values of the same
            % routes, kept under the names code outside the class reads
            % (SRNN_ESN_reservoir, route_fields, figures, tests). Nothing
            % in the class computes with them.
            % The fields are NOMINAL also under a per-neuron spread
            % (std_spread, stf_spread): what each neuron has is in
            % params.route{pre, post}.P, where the drawn values go in
            % through the route model's compile and nowhere else. The two
            % spreads are recorded here because a route's comparable data
            % includes them (route_fields).
            pair = obj.compile_synapse_config(obj.n_per_type);
            params.std_spread = obj.std_spread;
            params.stf_spread = obj.stf_spread;
            % The release noise, by presynaptic type. The rate is also in
            % every route's P (the route models read it there); the sigma
            % is read by release_kick, to know which types are kicked.
            params.release_rate = obj.release_rate;
            params.release_sigma = obj.release_sigma;
            params.n_b_pairs = pair.n_b;
            params.tau_b_rec = pair.tau_b_rec;
            params.tau_b_rel = pair.tau_b_rel;
            params.std_zero_floor = obj.std_zero_floor;
            params.std_geomean = pair.std_geomean;   % C x C (pre, post) logical, false = product
            % Chain routes (std.model = 'chain'; route_pool): n_b_pairs is
            % 2 there, b column 1 the releasable pool and column 2 the
            % reserve; tau_b_rec is [releasable-pool refill, reserve
            % refill] and tau_b_rel ONE value. The depression factor of a
            % chain route is b1, not prod(b): take a route's factor from
            % std_route_factor.
            params.std_chain = pair.std_chain;       % C x C (pre, post) logical
            params.std_n2 = pair.std_n2;             % C x C (pre, post), NaN where the route is not a chain
            params.route_scale = pair.scale;   % C x C (pre, post), 1 where unset
            params.n_g_pairs = pair.n_g;
            params.tau_g_dec = pair.tau_g_dec;
            params.tau_g_fac = pair.tau_g_fac;
            params.G = pair.G;
            % Release-coupled facilitation (stf.model = 'chain';
            % route_pool): n_g_pairs is 1 there, or 2 with a calcium
            % trace: g column 1 is the release probability g and column 2
            % the calcium trace h, which is NOT a factor of the output.
            % tau_g_dec, tau_g_fac and G hold ONE value each. Take a
            % route's facilitation factor from stf_route_factor, not from
            % prod(g).
            params.stf_chain = pair.stf_chain;       % C x C (pre, post) logical
            params.stf_tau_h = pair.stf_tau_h;       % C x C (pre, post), NaN where the route has no calcium trace
            params.tau_d = obj.tau_d;
            % A PER-NEURON TIME CONSTANT (tau_d_vector, realized by
            % build_tau_d): params.tau_d is then the n x 1 vector, so that
            % code outside the class that assumes one value fails or is
            % refused (require_scalar_tau_d) and is never handed a mean.
            if ~isempty(obj.tau_d_vector)
                if numel(obj.tau_d_vector) ~= obj.n
                    error('SRNNCellTypePairs:StaleTauD', ...
                        ['The per-neuron time constants (tau_d_vector) were made for a network of ' ...
                        '%d neurons and n is now %d. Call build() again.'], numel(obj.tau_d_vector), obj.n);
                end
                params.tau_d = obj.tau_d_vector;
            end
            % THE TIME CONSTANTS THE PHYSICS READS: always n x 1, the
            % scalar replicated when there is no per-neuron vector, so the
            % sites that divide an x row by tau_d (dynamics_fast,
            % release_kick, compute_Jacobian_fast, jacobian_times) have one
            % code path and cannot disagree about which tau a neuron has.
            % Dividing by a column of equal values gives the bits that
            % dividing by the scalar gave. Derived from params.tau_d, so
            % there is one source.
            params.tau_d_vec = repmat(params.tau_d, obj.n / numel(params.tau_d), 1);
            params.activation_function = obj.activation_function;
            params.activation_function_derivative = obj.activation_function_derivative;
            % The realized per-neuron setpoints, for diagnostics: the handles
            % above already carry them. Empty in the homogeneous case.
            params.S_c_vec = obj.S_c_vec;
            params.x0_std = obj.x0_std;
            layout = SRNNCellTypePairs.make_state_layout( ...
                obj.n, obj.n_per_type, obj.n_a, pair.n_b, pair.n_g);
            % The layout's length IS the number of equations (the same sum
            % get.N_sys_eqs forms); reading it here saves compiling the
            % synapse configuration a second time in every get_params.
            params.N_sys_eqs = layout.N;
            params.state_layout = layout;
            % A route's state is its b-block followed by its g-block. The two
            % are not adjacent in the state vector (every route's b-block
            % comes before any g-block), so the route carries an index list.
            % Both blocks are component-major (one run of npre per
            % component), so reshape(S(idx), npre, ns) is the route's state.
            % The table is A CELL, {pre, post}: taking one element out of a
            % struct array costs five times what a cell lookup does, once
            % per route in every right-hand-side evaluation.
            params.route = pair.route;
            for pre = 1:obj.n_cellTypes
                for post = 1:obj.n_cellTypes
                    params.route{pre, post}.idx = [layout.b{pre, post}, layout.g{pre, post}];
                end
            end
            params.rng_seeds = obj.rng_seeds;
            if ~isempty(obj.W)
                % params.W is what the dynamics, both Jacobians and jacobian_times
                % read. The per-route scale and the self-feedback are folded in
                % HERE and nowhere else, so those four stay consistent by
                % construction; obj.W (plot_W, the MC shared-build check) is the
                % drawn matrix without them.
                params.W = obj.W;
                if any(pair.scale(:) ~= 1)
                    for pre = 1:obj.n_cellTypes
                        for post = 1:obj.n_cellTypes
                            if pair.scale(pre, post) ~= 1
                                params.W(obj.type_indices{post}, obj.type_indices{pre}) = ...
                                    pair.scale(pre, post) * obj.W(obj.type_indices{post}, obj.type_indices{pre});
                            end
                        end
                    end
                end
                % Self-feedback (see the property): the diagonal moves by
                % -k R_W per neuron, k by the neuron's type and R_W the bulk
                % radius at gain 1, AFTER the gain (in obj.W) and the route
                % scale, so neither multiplies it. Skipped at k = 0, where
                % params.W is then the matrix it was before the property
                % existed, stored entries included.
                if any(obj.self_feedback ~= 0)
                    k_per_neuron = zeros(obj.n, 1);
                    for q = 1:obj.n_cellTypes
                        k_per_neuron(obj.type_indices{q}) = obj.self_feedback(q);
                    end
                    params.W = params.W - spdiags(k_per_neuron * obj.R_gain1, 0, obj.n, obj.n);
                end
            end
        end

        function dS_dt = dynamics(obj, t, S)
            if ~obj.is_built
                error('SRNNCellTypePairs:NotBuilt', 'Call build() before dynamics().');
            end
            params = obj.cached_params;
            params.u_interpolant = obj.u_interpolant;
            dS_dt = SRNNCellTypePairs.dynamics_fast(t, S, params);
        end

        function clear_results(obj)
            obj.t_out = [];
            obj.S_out = [];
            obj.plot_data = [];
            obj.lya_results = [];
            obj.has_run = false;
        end

        function reset(obj)
            obj.is_built = false;
            obj.W = [];
            obj.t_ex = [];
            obj.u_ex = [];
            obj.u_interpolant = [];
            obj.S0 = [];
            obj.cached_params = [];
            obj.dead_state_count = 0;
            obj.clear_results();
        end
    end

    methods (Access = protected)
        function v0 = lyapunov_start_vector(obj) %#ok<MANU>
            % LYAPUNOV_START_VECTOR The initial tangent direction shared by the
            % 'benettin' and 'qr' methods; empty here, which keeps each
            % method's own start (Benettin a randn draw from the global
            % stream, QR eye(N)). SRNNNumericsProbe overrides it: sub-experiment
            % C of run_numerics_verification starts both from one vector.
            v0 = [];
        end

        function v = get_block(obj, which_stat, post, pre)
            % GET_BLOCK One entry of a _relative block matrix, expanded first so a
            % 1 x C presynaptic row reads correctly.
            obj.assert_two_types();
            M = obj.expand_block(obj.([which_stat '_tilde_relative']));
            v = M(post, pre);
        end

        function set_block(obj, which_stat, post, pre, v)
            % SET_BLOCK Write one entry, expanding a 1 x C row to a full block
            % first so that setting one route does not silently change the other
            % postsynaptic row.
            obj.assert_two_types();
            name = [which_stat '_tilde_relative'];
            M = obj.expand_block(obj.(name));
            if isempty(M)
                error('SRNNCellTypePairs:InvalidParams', ...
                    'Set %s before setting one of its blocks.', name);
            end
            M(post, pre) = v;
            obj.(name) = M;
        end

        function v = shared_type_value(obj, name)
            % The one value a per-type row holds for every cell type, as a
            % scalar (0 for a row not set yet): what the *_all aliases read.
            row = obj.(name);
            if isempty(row)
                v = 0;
                return;
            end
            v = row(1);
            if any(row(:) ~= v)
                error('SRNNCellTypePairs:ReleaseMismatch', ...
                    ['%s_all reads one value shared by every cell type, but %s is %s. ' ...
                    'Read %s directly.'], name, name, mat2str(row), name);
            end
        end

        function assert_two_types(obj)
            if ~isequal(obj.n_cellTypes, 2)
                error('SRNNCellTypePairs:NotTwoTypes', ...
                    ['The E/I scalar aliases require exactly 2 cell types ' ...
                    '(this model has %s). Use f / mu_tilde_relative / ' ...
                    'sigma_tilde_relative directly.'], ...
                    mat2str(obj.n_cellTypes));
            end
        end

        function assert_first_type_is_E(obj)
            % tau_a_E indexes tau_a{1}, so the name is only honest if type 1 is
            % actually E. Any number of types is fine -- unlike the block
            % aliases, this one does not need a 2 x 2.
            names = obj.cell_type_names;
            % cellstr, because the constructor may not have reached
            % complete_type_defaults yet -- names can still be a char row or a
            % string array at this point rather than the cellstr it ends up as.
            % Anything else malformed falls through to the error below rather
            % than throwing cellstr's; validate() reports it properly.
            usable = ~isempty(names) && (iscellstr(names) || ischar(names) || isstring(names)); %#ok<ISCLSTR>
            if usable, names = cellstr(names); end
            if ~usable || ~strcmp(names{1}, 'E')
                error('SRNNCellTypePairs:NotTypeE', ...
                    ['tau_a_E aliases tau_a{1}, which requires cell_type_names{1} ' ...
                    'to be ''E''. Use tau_a directly.']);
            end
        end

        function M = expand_block(obj, rel)
            % EXPAND_BLOCK Accept a C x C block matrix or a 1 x C presynaptic row.
            % A row is broadcast DOWN the columns, i.e. the value depends only on
            % the presynaptic type -- the classical Harris setting.
            C = obj.n_cellTypes;
            if isempty(rel)
                M = [];
            elseif isvector(rel) && numel(rel) == C
                M = repmat(reshape(rel, 1, []), C, 1);
            else
                M = rel;
            end
        end

        function val = block_sigma_s_sq(obj)
            % Sparse-effective block variances, Harris Eq. (16) blockwise.
            mg = obj.mu_tilde;
            sg = obj.sigma_tilde;
            val = obj.alpha * (1 - obj.alpha) * mg.^2 + obj.alpha * sg.^2;
        end

        function h = build_activation(obj, which_one)
            % BUILD_ACTIVATION Handle for the chosen nonlinearity (1=fn, 2=deriv).
            % Parameters are captured BY VALUE and the handle is rebuilt on every
            % access, so it can never disagree with S_a / S_c.
            if ~isempty(obj.activation_custom)
                SRNNCellTypePairs.check_activation_custom(obj.activation_custom);
                h = obj.activation_custom{which_one};
                return;
            end
            a = obj.S_a;
            % A per-neuron setpoint vector, once build_setpoints() has drawn
            % one, otherwise the shared scalar. In the vector case the handle
            % is only valid for length-n input, since c lines up with x
            % element by element.
            c = SRNNCellTypePairs.pick(obj.S_c_vec, obj.S_c);
            switch obj.activation
                case 'logistic'
                    if which_one == 1
                        h = @(x) SRNNCellTypePairs.logisticSigmoid(x, c);
                    else
                        h = @(x) SRNNCellTypePairs.logisticSigmoidDerivative(x, c);
                    end
                case 'piecewise'
                    if which_one == 1
                        h = @(x) SRNNCellTypePairs.piecewiseSigmoid(x, a, c);
                    else
                        h = @(x) SRNNCellTypePairs.piecewiseSigmoidDerivative(x, a, c);
                    end
                case 'tanh'
                    if which_one == 1
                        h = @SRNNCellTypePairs.tanhActivation;
                    else
                        h = @SRNNCellTypePairs.tanhActivationDerivative;
                    end
                otherwise
                    error('SRNNCellTypePairs:InvalidParams', ...
                        'Unknown activation ''%s''. Valid: %s.', ...
                        char(string(obj.activation)), ...
                        strjoin(SRNNCellTypePairs.activation_names(), ', '));
            end
        end

        function set_defaults(obj)
            % The activation needs no setup: `activation` defaults to 'logistic'
            % as a plain property and the handles are Dependent.
            obj.input_config = struct( ...
                'n_steps', 3, ...
                'step_density', struct(), ...
                'amp', 0.5, ...
                'no_stim_pattern', logical([1 0 1]), ...
                'intrinsic_drive', [], ...
                'positive_only', false);
            obj.T_plot = [];
        end

        function complete_type_defaults(obj)
            C = obj.n_cellTypes;
            if isempty(C) || ~isscalar(C) || C < 1 || C ~= round(C)
                return;
            end
            obj.cell_type_names = cellstr(obj.cell_type_names);
            obj.f = reshape(obj.f, 1, []);
            % The _relative tildes are left in whatever shape they were given:
            % expand_block accepts a 1 x C presynaptic row or a full C x C block.
            % c is the TOTAL adaptation budget (see get_params). It is no longer
            % divided by 3 here: the model divides by the number of timescales
            % actually in use, so the hand-division that assumed n_a = 3 would
            % now be applied twice.
            if isempty(obj.c), obj.c = repmat(0.15, 1, C); end
            obj.c = reshape(obj.c, 1, []);

            % Setpoint statistics: a scalar means "the same for every type".
            % mu_S_c stays empty when unset -- that is what selects the shared
            % scalar S_c -- while sigma_S_c fills in as zeros.
            if isscalar(obj.mu_S_c), obj.mu_S_c = repmat(obj.mu_S_c, 1, C); end
            if isempty(obj.sigma_S_c)
                obj.sigma_S_c = zeros(1, C);
            elseif isscalar(obj.sigma_S_c)
                obj.sigma_S_c = repmat(obj.sigma_S_c, 1, C);
            end
            obj.mu_S_c = reshape(obj.mu_S_c, 1, []);
            obj.sigma_S_c = reshape(obj.sigma_S_c, 1, []);

            % SFA ladder spread: same broadcasting as sigma_S_c.
            if isempty(obj.tau_a_spread)
                obj.tau_a_spread = zeros(1, C);
            elseif isscalar(obj.tau_a_spread)
                obj.tau_a_spread = repmat(obj.tau_a_spread, 1, C);
            end
            obj.tau_a_spread = reshape(obj.tau_a_spread, 1, []);

            % Dendritic time-constant spread: the same broadcasting.
            if isempty(obj.tau_d_spread)
                obj.tau_d_spread = zeros(1, C);
            elseif isscalar(obj.tau_d_spread)
                obj.tau_d_spread = repmat(obj.tau_d_spread, 1, C);
            end
            obj.tau_d_spread = reshape(obj.tau_d_spread, 1, []);

            % Synapse-parameter spreads, the self-feedback and the release
            % noise: the same broadcasting.
            for name = {'std_spread', 'stf_spread', 'self_feedback', ...
                    'release_rate', 'release_sigma'}
                value = obj.(name{1});
                if isempty(value)
                    value = zeros(1, C);
                elseif isscalar(value)
                    value = repmat(value, 1, C);
                end
                obj.(name{1}) = reshape(value, 1, []);
            end

            % tau_a defaults to NO adaptation on any type. It is no longer
            % auto-filled from a count: the count is now derived from it, and
            % inventing timescales from an integer is what this refactor
            % removed. A caller that wants the standard ladder asks for it by
            % name -- log_ladder(0.25, 10, K) -- which is also what every
            % adaptation condition does.
            %
            % A numeric tau_a is accepted for the C = 1 convenience of writing
            % 'tau_a', 0.25 rather than {0.25}; anything else must already be a
            % cell, and validate() says so.
            if isempty(obj.tau_a), obj.tau_a = repmat({zeros(1,0)}, 1, C); end
            if isnumeric(obj.tau_a) && C == 1, obj.tau_a = {obj.tau_a}; end
            if iscell(obj.tau_a)
                obj.tau_a = reshape(obj.tau_a, 1, []);
                for q = 1:numel(obj.tau_a)
                    if isempty(obj.tau_a{q})
                        obj.tau_a{q} = zeros(1, 0);   % a 1x0 row, so numel is 0
                    else
                        obj.tau_a{q} = reshape(obj.tau_a{q}, 1, []);
                    end
                end
            end
            if ~isfield(obj.input_config, 'step_density') || ...
                    isempty(fieldnames(obj.input_config.step_density))
                density = struct();
                for q = 1:C
                    density.(obj.cell_type_names{q}) = 0.2;
                end
                obj.input_config.step_density = density;
            end
        end

        function validate(obj)
            % Catch an ode_solver assigned after construction, so a typo fails
            % here rather than at the first solver call inside run().
            check_ode_solver(obj.ode_solver, 'SRNNCellTypePairs');
            check_noise_seed_schedule(obj.noise_seed_schedule, 'SRNNCellTypePairs');

            C = obj.n_cellTypes;
            if ~isscalar(C) || ~isfinite(C) || C < 1 || C ~= round(C)
                error('SRNNCellTypePairs:InvalidParams', 'n_cellTypes must be a positive integer.');
            end
            % The two noise sources. The release rows are checked first,
            % so that what reaches the pairing with the integrator is
            % numeric; noise is on when either source is.
            for name = {'release_rate', 'release_sigma'}
                row = obj.(name{1});
                if ~isnumeric(row) || ~isreal(row) || numel(row) ~= C || ...
                        any(~isfinite(row)) || any(row < 0)
                    error('SRNNCellTypePairs:InvalidParams', ...
                        ['%s must be empty, a scalar, or a finite nonnegative 1 x %d row ' ...
                        '(one value per presynaptic cell type).'], name{1}, C);
                end
            end
            if any(obj.release_sigma > 0 & obj.release_rate == 0)
                error('SRNNCellTypePairs:InvalidParams', ...
                    ['release_sigma > 0 needs release_rate > 0 on the same cell type: the ' ...
                    'release increments are gamma variates with mean release_rate dt, and ' ...
                    'none exists at mean zero (release_rate = %s, release_sigma = %s).'], ...
                    mat2str(obj.release_rate), mat2str(obj.release_sigma));
            end
            check_noise_settings(obj.sigma_u_noise, obj.ode_solver, ...
                'SRNNCellTypePairs', obj.release_sigma);
            if numel(obj.cell_type_names) ~= C || ...
                    any(~cellfun(@isvarname, obj.cell_type_names)) || ...
                    numel(unique(obj.cell_type_names)) ~= C
                error('SRNNCellTypePairs:InvalidParams', ...
                    'cell_type_names must contain unique valid MATLAB identifiers.');
            end
            if ~isscalar(obj.n) || obj.n < C || obj.n ~= round(obj.n)
                error('SRNNCellTypePairs:InvalidParams', ...
                    'n must be an integer at least as large as n_cellTypes.');
            end
            if ~isscalar(obj.indegree) || obj.indegree <= 0 || obj.indegree > obj.n
                error('SRNNCellTypePairs:InvalidParams', 'indegree must satisfy 0 < indegree <= n.');
            end
            if numel(obj.f) ~= C || any(~isfinite(obj.f)) || any(obj.f <= 0) || ...
                    abs(sum(obj.f) - 1) > 1e-12
                error('SRNNCellTypePairs:InvalidParams', ...
                    'f must contain one positive fraction per type and sum to 1.');
            end
            % Every type must get at least one neuron. RMTBlocks itself permits
            % an empty population -- legal connectivity, but at the model level
            % a type with no neurons, its own tau_a and its own synapse routes
            % is a configuration error, so it is rejected here rather than
            % silently producing empty state blocks. (This guard used to be a
            % side effect of calling RMTCellTypes.allocate_counts for its error;
            % it is explicit now that the partition is computed inline.)
            counts = obj.n_per_type;
            if any(counts < 1)
                error('SRNNCellTypePairs:InvalidParams', ...
                    ['Every cell type must receive at least one neuron ' ...
                    '(n = %d, f = %s gives counts %s).'], ...
                    obj.n, mat2str(obj.f, 3), mat2str(counts));
            end
            mu_b = obj.expand_block(obj.mu_tilde_relative);
            sg_b = obj.expand_block(obj.sigma_tilde_relative);
            if ~isequal(size(mu_b), [C C]) || any(~isfinite(mu_b(:))) || ...
                    ~isequal(size(sg_b), [C C]) || any(~isfinite(sg_b(:))) || ...
                    any(sg_b(:) < 0)
                error('SRNNCellTypePairs:InvalidParams', ...
                    ['mu_tilde_relative and sigma_tilde_relative must each be a ' ...
                    '%d x %d block matrix (post, pre) or a 1 x %d presynaptic ' ...
                    'row, finite, with sigma nonnegative.'], C, C, C);
            end

            % Activation choice, so a typo fails here rather than at the first
            % phi() evaluation inside the solver.
            if ~isempty(obj.activation_custom)
                SRNNCellTypePairs.check_activation_custom(obj.activation_custom);
            elseif ~ismember(obj.activation, SRNNCellTypePairs.activation_names())
                error('SRNNCellTypePairs:InvalidParams', ...
                    'Unknown activation ''%s''. Valid: %s.', ...
                    char(string(obj.activation)), ...
                    strjoin(SRNNCellTypePairs.activation_names(), ', '));
            end

            % Per-type setpoint statistics.
            if ~isempty(obj.mu_S_c) && (numel(obj.mu_S_c) ~= C || ...
                    ~isnumeric(obj.mu_S_c) || any(~isfinite(obj.mu_S_c)))
                error('SRNNCellTypePairs:InvalidParams', ...
                    ['mu_S_c must be empty, a scalar, or a finite 1 x %d row ' ...
                    '(one mean setpoint per cell type).'], C);
            end
            if numel(obj.sigma_S_c) ~= C || ~isnumeric(obj.sigma_S_c) || ...
                    any(~isfinite(obj.sigma_S_c)) || any(obj.sigma_S_c < 0)
                error('SRNNCellTypePairs:InvalidParams', ...
                    ['sigma_S_c must be empty, a scalar, or a finite nonnegative ' ...
                    '1 x %d row (one standard deviation per cell type).'], C);
            end
            if numel(obj.tau_a_spread) ~= C || ~isnumeric(obj.tau_a_spread) || ...
                    any(~isfinite(obj.tau_a_spread)) || any(obj.tau_a_spread < 0)
                error('SRNNCellTypePairs:InvalidParams', ...
                    ['tau_a_spread must be empty, a scalar, or a finite nonnegative ' ...
                    '1 x %d row (one log-normal spread per cell type).'], C);
            end
            if numel(obj.self_feedback) ~= C || ~isnumeric(obj.self_feedback) || ...
                    any(~isfinite(obj.self_feedback))
                error('SRNNCellTypePairs:InvalidParams', ...
                    ['self_feedback must be empty, a scalar, or a finite 1 x %d row ' ...
                    '(one strength per cell type, in multiples of R_gain1).'], C);
            end
            if ~isempty(obj.tau_a_seed) && ~(isscalar(obj.tau_a_seed) && ...
                    isnumeric(obj.tau_a_seed) && isfinite(obj.tau_a_seed))
                error('SRNNCellTypePairs:InvalidParams', ...
                    'tau_a_seed must be empty or a finite scalar.');
            end
            % The per-neuron dendritic time constant (see the tau_d_spread
            % property). tau_d itself stays one number: a vector goes in
            % tau_d_values.
            if ~isnumeric(obj.tau_d) || ~isscalar(obj.tau_d)
                error('SRNNCellTypePairs:InvalidParams', ...
                    ['tau_d must be a scalar, the nominal dendritic time constant. ' ...
                    'For one value per neuron set tau_d_values (n x 1) or tau_d_spread.']);
            end
            if numel(obj.tau_d_spread) ~= C || ~isnumeric(obj.tau_d_spread) || ...
                    ~isreal(obj.tau_d_spread) || ...
                    any(~isfinite(obj.tau_d_spread)) || any(obj.tau_d_spread < 0)
                error('SRNNCellTypePairs:InvalidParams', ...
                    ['tau_d_spread must be empty, a scalar, or a finite nonnegative ' ...
                    '1 x %d row (one log-normal spread per cell type).'], C);
            end
            if ~isempty(obj.tau_d_seed) && ~(isscalar(obj.tau_d_seed) && ...
                    isnumeric(obj.tau_d_seed) && isfinite(obj.tau_d_seed))
                error('SRNNCellTypePairs:InvalidParams', ...
                    'tau_d_seed must be empty or a finite scalar.');
            end
            if ~isempty(obj.tau_d_values)
                v = obj.tau_d_values;
                if ~isnumeric(v) || ~isreal(v) || ~isvector(v) || numel(v) ~= obj.n || ...
                        any(~isfinite(v)) || any(v <= 0)
                    error('SRNNCellTypePairs:InvalidParams', ...
                        ['tau_d_values must be empty or %d positive finite real values, ' ...
                        'one dendritic time constant per neuron in network order.'], obj.n);
                end
            end
            for name = {'std', 'stf'}
                spread = obj.([name{1} '_spread']);
                if numel(spread) ~= C || ~isnumeric(spread) || ...
                        any(~isfinite(spread)) || any(spread < 0)
                    error('SRNNCellTypePairs:InvalidParams', ...
                        ['%s_spread must be empty, a scalar, or a finite nonnegative ' ...
                        '1 x %d row (one log-normal spread per presynaptic cell type).'], name{1}, C);
                end
                seed = obj.([name{1} '_seed']);
                if ~isempty(seed) && ~(isscalar(seed) && isnumeric(seed) && isfinite(seed))
                    error('SRNNCellTypePairs:InvalidParams', ...
                        '%s_seed must be empty or a finite scalar.', name{1});
                end
            end
            % Ordering is enforced in build_tau_a_matrix by a minimum log-
            % separation floor (TR, 2026-09-14), not refused here: a spread of
            % any size builds, and neurons whose two end draws would fall
            % closer than a quarter of the nominal log-span are pushed apart
            % about their log-midpoint. Until 2026-09-14 this block errored
            % TauSpreadTooWide when exp(4*sqrt(2)*spread) exceeded the end
            % ratio, which refused spread 0.25 on the tau sweep's [0.25 1] s
            % ladder (ratio 4, limit 0.245) while every other sweep passed.
            if obj.has_setpoint_heterogeneity()
                if ~isempty(obj.activation_custom)
                    error('SRNNCellTypePairs:InvalidParams', ...
                        ['Per-type setpoints (mu_S_c / sigma_S_c) cannot be applied to ' ...
                        'activation_custom: a custom handle takes only x, so the model ' ...
                        'has no way to inject a per-neuron centre. Build the ' ...
                        'heterogeneity into the custom handle itself, or clear it.']);
                end
                if strcmp(obj.activation, 'tanh')
                    error('SRNNCellTypePairs:InvalidParams', ...
                        ['Per-type setpoints (mu_S_c / sigma_S_c) require a nonlinearity ' ...
                        'with a centre; ''tanh'' has none. Use ''logistic'' or ' ...
                        '''piecewise''.']);
                end
            end

            % Reference network for F, when it is pinned.
            if ~obj.F_tracks_network
                if ~isscalar(obj.F_ref_n) || ~isscalar(obj.F_ref_indegree) || ...
                        obj.F_ref_n <= 0 || obj.F_ref_indegree <= 0 || ...
                        obj.F_ref_indegree > obj.F_ref_n
                    error('SRNNCellTypePairs:InvalidParams', ...
                        ['F_ref_n and F_ref_indegree must be positive scalars with ' ...
                        'F_ref_indegree <= F_ref_n.']);
                end
            end

            % n_a is NOT validated here: it is Dependent on tau_a, so it cannot
            % be wrong independently. Validating tau_a validates both.
            if ~isnumeric(obj.c) || numel(obj.c) ~= C || any(~isfinite(obj.c))
                error('SRNNCellTypePairs:InvalidParams', ...
                    'c must have one finite numeric value per cell type.');
            end
            if any(obj.c < 0)
                error('SRNNCellTypePairs:InvalidParams', ...
                    'c must be nonnegative.');
            end
            if ~iscell(obj.tau_a) || numel(obj.tau_a) ~= C
                error('SRNNCellTypePairs:InvalidParams', ...
                    ['tau_a must be a 1-by-n_cellTypes cell array of adaptation ' ...
                    'timescales, one row per cell type (empty for no adaptation). ' ...
                    'Got %s with %d entries for %d cell types.'], ...
                    class(obj.tau_a), numel(obj.tau_a), C);
            end
            for q = 1:C
                if ~isnumeric(obj.tau_a{q}) || ...
                        any(~isfinite(obj.tau_a{q})) || any(obj.tau_a{q} <= 0)
                    error('SRNNCellTypePairs:InvalidParams', ...
                        'tau_a{%d} must contain positive finite timescales (or be empty).', q);
                end
            end
            obj.compile_synapse_config();
            if obj.T_range(2) <= obj.T_range(1) || obj.fs <= 0 || obj.tau_d <= 0
                error('SRNNCellTypePairs:InvalidParams', ...
                    'T_range, fs, and tau_d must define positive simulation intervals.');
            end
            has_generator = isfield(obj.input_config, 'generator') && ...
                isa(obj.input_config.generator, 'function_handle');
            if ~has_generator
                if ~isfield(obj.input_config, 'step_density') || ...
                        ~isstruct(obj.input_config.step_density)
                    error('SRNNCellTypePairs:InvalidParams', ...
                        'input_config.step_density must be a named struct.');
                end
                density_fields = sort(fieldnames(obj.input_config.step_density));
                if ~isequal(density_fields, sort(obj.cell_type_names(:)))
                    error('SRNNCellTypePairs:InvalidParams', ...
                        'step_density fields must exactly match cell_type_names.');
                end
                for q = 1:C
                    d = obj.input_config.step_density.(obj.cell_type_names{q});
                    if ~isscalar(d) || ~isfinite(d) || d < 0 || d > 1
                        error('SRNNCellTypePairs:InvalidParams', ...
                            'Each step density must satisfy 0 <= density <= 1.');
                    end
                end
            end
        end

        function pair = compile_synapse_config(obj, counts)
            %COMPILE_SYNAPSE_CONFIG Validate named routes and compile each one's model.
            %
            %   pair = obj.compile_synapse_config()          nominal parameters only
            %   pair = obj.compile_synapse_config(counts)    per-neuron parameters,
            %                                                counts(pre) rows each
            %
            % The second form is the one get_params uses, with
            % counts = n_per_type, and the one that carries the per-neuron
            % spread: each route is handed its presynaptic type's spreads
            % and that type's rows of std_draws / stf_draws, once build()
            % has drawn them. (Before build, and in the first form, every
            % neuron has the nominal values.)
            %
            % The class checks the shape of synapse_config and the route's
            % scale. Everything inside a route's `std` and `stf` belongs to
            % the route's model (src/model/routes; see route_model), whose
            % compile validates it and returns the route's parameters P.
            %
            % pair.route is the C x C cell, {pre, post}, of the structs
            % compile_route returns (model, P, cfg, opts). The other fields are the nominal
            % values that code outside the model reads, under the names they
            % have always had (n_b, n_g, tau_b_rec, ..., scale).
            C = obj.n_cellTypes;
            if nargin < 2, counts = ones(1, C); end
            names = obj.cell_type_names;
            pair = struct( ...
                'n_b', zeros(C, C), 'n_g', zeros(C, C), ...
                'tau_b_rec', {cell(C, C)}, 'tau_b_rel', {cell(C, C)}, ...
                'tau_g_dec', {cell(C, C)}, 'tau_g_fac', {cell(C, C)}, ...
                'G', {cell(C, C)}, 'scale', ones(C, C), ...
                'std_geomean', false(C, C), 'std_chain', false(C, C), ...
                'std_n2', nan(C, C), 'stf_chain', false(C, C), ...
                'stf_tau_h', nan(C, C), 'route', {cell(C, C)});

            config = obj.synapse_config;
            if ~isempty(config)
                if ~isstruct(config) || ~isscalar(config)
                    error('SRNNCellTypePairs:InvalidSynapseConfig', ...
                        'synapse_config must be a scalar named struct.');
                end
                unknown_pre = setdiff(fieldnames(config), names);
                if ~isempty(unknown_pre)
                    error('SRNNCellTypePairs:InvalidSynapseConfig', ...
                        'Unknown presynaptic type: %s.', unknown_pre{1});
                end
            end
            % The per-neuron spread: only with one row per neuron, and only
            % once the draws exist.
            with_std = nargin >= 2 && ~isempty(obj.std_draws);
            with_stf = nargin >= 2 && ~isempty(obj.stf_draws);
            if with_std || with_stf
                type_rows = obj.spread_type_rows(counts);
            end
            % The spontaneous release rate of each presynaptic type, in
            % the shapes the property may still have when a Dependent
            % count is read before complete_type_defaults has run.
            release_rate = obj.release_rate;
            if isempty(release_rate)
                release_rate = zeros(1, C);
            elseif isscalar(release_rate)
                release_rate = repmat(release_rate, 1, C);
            end
            for pre = 1:C
                pre_name = names{pre};
                spread = struct('std_sigma', 0, 'std_z', [], 'stf_sigma', 0, 'stf_z', []);
                if with_std && obj.std_spread(pre) > 0
                    spread.std_sigma = obj.std_spread(pre);
                    spread.std_z = obj.std_draws(type_rows{pre}, :);
                end
                if with_stf && obj.stf_spread(pre) > 0
                    spread.stf_sigma = obj.stf_spread(pre);
                    spread.stf_z = obj.stf_draws(type_rows{pre}, :);
                end
                targets = struct();
                if ~isempty(config) && isfield(config, pre_name)
                    targets = config.(pre_name);
                    if ~isstruct(targets) || ~isscalar(targets)
                        error('SRNNCellTypePairs:InvalidSynapseConfig', ...
                            'synapse_config.%s must be a scalar struct.', pre_name);
                    end
                    unknown_post = setdiff(fieldnames(targets), names);
                    if ~isempty(unknown_post)
                        error('SRNNCellTypePairs:InvalidSynapseConfig', ...
                            'Unknown postsynaptic type on %s route: %s.', ...
                            pre_name, unknown_post{1});
                    end
                end
                for post = 1:C
                    post_name = names{post};
                    cfg = struct('std', [], 'stf', []);
                    if isfield(targets, post_name) && ~isempty(targets.(post_name))
                        route = targets.(post_name);
                        if ~isstruct(route) || ~isscalar(route)
                            error('SRNNCellTypePairs:InvalidSynapseConfig', ...
                                'Route %s->%s must be a scalar struct.', pre_name, post_name);
                        end
                        unknown_mechanism = setdiff(fieldnames(route), {'std', 'stf', 'scale'});
                        if ~isempty(unknown_mechanism)
                            error('SRNNCellTypePairs:InvalidSynapseConfig', ...
                                'Unknown field on route %s->%s: %s.', ...
                                pre_name, post_name, unknown_mechanism{1});
                        end

                        % Route SCALE (2026-09-14): a positive scalar multiplying
                        % the route's weights, W(post, pre) * scale, applied in
                        % get_params to params.W only (obj.W stays the drawn matrix).
                        % It exists to match the steady-state synaptic output of a
                        % two-timescale STD route to a one-timescale one at a
                        % reference rate; see the dualStdScaled presets. Default 1.
                        % It acts on the weights, so it belongs to the class and
                        % is the same whatever the route's model.
                        if isfield(route, 'scale') && ~isempty(route.scale)
                            sc = route.scale;
                            if ~(isnumeric(sc) && isscalar(sc) && isfinite(sc) && sc > 0)
                                error('SRNNCellTypePairs:InvalidSynapseConfig', ...
                                    'Route %s->%s scale must be a positive finite scalar.', ...
                                    pre_name, post_name);
                            end
                            pair.scale(pre, post) = double(sc);
                        end
                        if isfield(route, 'std'), cfg.std = route.std; end
                        if isfield(route, 'stf'), cfg.stf = route.stf; end
                    end

                    compiled = SRNNCellTypePairs.compile_route(cfg, struct( ...
                        'npre', counts(pre), 'zero_floor', obj.std_zero_floor, ...
                        'label', [pre_name '->' post_name], ...
                        'err_id_prefix', 'SRNNCellTypePairs', ...
                        'std_sigma', spread.std_sigma, 'std_z', spread.std_z, ...
                        'stf_sigma', spread.stf_sigma, 'stf_z', spread.stf_z, ...
                        'release_rate', release_rate(pre)));
                    pair.route{pre, post} = compiled;

                    nominal = compiled.P.nominal;
                    pair.n_b(pre, post) = compiled.P.n_b;
                    pair.n_g(pre, post) = compiled.P.n_g;
                    pair.tau_b_rec{pre, post} = nominal.tau_rec;
                    pair.tau_b_rel{pre, post} = nominal.tau_rel;
                    % (combine is the product model's field; std_model and
                    % n2 the pool model's. The five rows are every model's.)
                    pair.std_geomean(pre, post) = isfield(nominal, 'combine') && ...
                        strcmp(nominal.combine, 'geomean');
                    if isfield(nominal, 'std_model') && strcmp(nominal.std_model, 'chain')
                        pair.std_chain(pre, post) = true;
                        pair.std_n2(pre, post) = nominal.n2;
                    end
                    pair.tau_g_dec{pre, post} = nominal.tau_dec;
                    pair.tau_g_fac{pre, post} = nominal.tau_fac;
                    pair.G{pre, post} = nominal.G;
                    % (stf_model and tau_h are the pool model's.)
                    if isfield(nominal, 'stf_model') && strcmp(nominal.stf_model, 'chain')
                        pair.stf_chain(pre, post) = true;
                        if ~isempty(nominal.tau_h)
                            pair.stf_tau_h(pre, post) = nominal.tau_h;
                        end
                    end
                end
            end
        end

        function build_network(obj)
            rng(obj.rng_seeds(1), 'twister');
            % RMTBlocks indexes the statistics by BOTH postsynaptic (row) and
            % presynaptic (column) type, so E->E can differ from E->I, and it
            % supplies R and lambda_O. (It replaced RMTCellTypes, which applied
            % the tildes raw with no normalization and had neither; that class
            % was deleted 2026-09-02.)
            % g_mu / g_sigma stay at 1 -- level_of_chaos is applied to the
            % assembled W below, because rescale_by_abscissa divides by the
            % abscissa BEFORE that multiply.
            rmt = RMTBlocks(obj.n);
            rmt.alpha = obj.alpha;
            % set_types, NOT three separate assignments: it is the only
            % supported way to change D (RMTBlocks.m:563), because assigning
            % f / mu_tilde / sigma_tilde one at a time leaves the generator
            % transiently inconsistent. The piecemeal form worked only by
            % accident -- RMTBlocks already defaults to D = 2, so D never
            % actually changed -- and it made a one-cell-type model impossible:
            % a scalar f was expanded back to [1 0] by the D = 2 setter, and the
            % 1x1 mu_tilde then failed with RMTBlocks:InconsistentTypes blaming
            % a caller that never said 2. At D = 2 this is bit-identical (same
            % assignments, same order, and none of these setters draws random
            % numbers); see scripts/tests/test_pairs_single_celltype.m.
            %
            % alpha and zrs_mode stay separate: they are not part of D. alpha
            % keeps its position ahead of set_types because set.alpha is the one
            % setter here that can touch the RNG, via update_sparsity.
            rmt.set_types(obj.f, obj.mu_tilde, obj.sigma_tilde);
            rmt.zrs_mode = obj.zrs_mode;
            % RMTBlocks returns a DENSE matrix. Restore sparse storage: this
            % class is built for sparse connectivity and its state indexing
            % assumes it.
            W_raw = sparse(rmt.W);
            if obj.rescale_by_abscissa
                abscissa = max(real(eig(full(W_raw))));
                if abs(abscissa) <= eps
                    error('SRNNCellTypePairs:InvalidConnectivity', ...
                        'Cannot rescale a matrix with zero spectral abscissa.');
                end
                W_raw = W_raw / abscissa;
            end
            obj.W = obj.level_of_chaos .* W_raw;
            pair = obj.compile_synapse_config();
            obj.dead_state_count = 0;
            for pre = 1:obj.n_cellTypes
                pre_idx = obj.type_indices{pre};
                for post = 1:obj.n_cellTypes
                    n_route_states = pair.n_b(pre, post) + pair.n_g(pre, post);
                    if n_route_states == 0, continue; end
                    post_idx = obj.type_indices{post};
                    has_output = any(obj.W(post_idx, pre_idx) ~= 0, 1);
                    obj.dead_state_count = obj.dead_state_count + ...
                        sum(~has_output) * n_route_states;
                end
            end
            eig_W = eig(full(obj.W));
            vprintf(obj.verbose, 'verbose', 'W created: spectral radius = %.3f, abscissa = %.3f\n', ...
                max(abs(eig_W)), max(real(eig_W)));
            vprintf(obj.verbose, 'verbose', 'Pair-specific dead-end states: %d\n', obj.dead_state_count);

            % Per-neuron nonlinearity setpoints. Drawn here, after W, so the
            % vector exists before build_stimulus() and get_params().
            obj.build_setpoints();
            obj.build_tau_a_matrix();
            obj.build_synapse_spread();
            obj.build_tau_d();
        end

        function build_tau_d(obj)
            % BUILD_TAU_D Realize the per-neuron dendritic time constants tau_d_vector
            %
            % See the tau_d_spread property for the rule. Leaves
            % tau_d_vector EMPTY when neither tau_d_values nor a positive
            % tau_d_spread asks for anything, so get_params replicates the
            % scalar and results are bit-identical to a model without this
            % feature. tau_d_values, when given, is taken as it is and
            % nothing is drawn. Otherwise ONE randn(n, 1) for all neurons,
            % indexed by type, from its own stream: seeded, pinned to
            % 'twister' (see build_tau_a_matrix), the global state saved
            % and restored.
            obj.tau_d_vector = [];
            explicit = ~isempty(obj.tau_d_values);
            if ~explicit && ~any(obj.tau_d_spread > 0)
                return;                        % one time constant: the scalar path
            end
            if explicit
                tau = double(reshape(obj.tau_d_values, [], 1));
                source = 'tau_d_values';
            else
                seed = obj.tau_d_seed;
                if isempty(seed)
                    seed = obj.rng_seeds(1) + 67867967;
                end
                stream_state = rng;
                rng(seed, 'twister');
                z = randn(obj.n, 1);
                rng(stream_state);
                tau = repmat(obj.tau_d, obj.n, 1);     % exactly the nominal where the spread is 0
                for q = 1:obj.n_cellTypes
                    s = obj.tau_d_spread(q);
                    if s > 0
                        idx = obj.type_indices{q};
                        tau(idx) = obj.tau_d .* exp(s .* z(idx));
                    end
                end
                source = sprintf('tau_d_spread %s, seed %d', mat2str(obj.tau_d_spread), seed);
            end

            % A time constant too short for the step (the property header
            % has the reasons). Refused or warned about, never clipped.
            dt = 1 / obj.fs;
            n_refused = nnz(tau <= dt);
            if n_refused > 0
                error('SRNNCellTypePairs:TauDTooShort', ...
                    ['%d of %d dendritic time constants are at or below the integration step ' ...
                    'dt = 1/fs = %g s (the smallest is %g s; from %s). Raise fs, or use a ' ...
                    'narrower spread or longer values.'], n_refused, obj.n, dt, min(tau), source);
            end
            n_short = nnz(tau < 5 * dt);
            if n_short > 0
                warning('SRNNCellTypePairs:TauDShort', ...
                    ['%d of %d dendritic time constants are shorter than five integration steps ' ...
                    '(5 dt = %g s; the smallest is %g s; from %s). The fixed-step schemes resolve ' ...
                    'them poorly.'], n_short, obj.n, 5 * dt, min(tau), source);
            end
            obj.tau_d_vector = tau;
            vprintf(obj.verbose, 'verbose', 'Per-neuron tau_d realized (%s): %.4g to %.4g s, median %.4g s\n', ...
                source, min(tau), max(tau), median(tau));
        end

        function build_synapse_spread(obj)
            % BUILD_SYNAPSE_SPREAD Draw the per-neuron standard normals behind
            % std_spread and stf_spread (std_draws, stf_draws) and count the
            % neurons the chain's ordering rule moved (std_clipped).
            %
            % See the std_spread property for the rule and route_model
            % ("THE SPREAD") for the columns. Leaves the draws EMPTY for a
            % mechanism whose spread is zero on every type: every route then
            % compiles to the nominal values replicated, exactly as without
            % this feature.
            %
            % Each mechanism has its own seeded stream, pinned to 'twister'
            % (see build_tau_a_matrix), and the global RNG state is saved
            % and restored, so W, the setpoints, the SFA ladders, the
            % stimulus and x0 are bit-identical with or without the draws
            % and the two draws do not depend on each other. The draw is
            % n x Q for ALL neurons, every column whatever the routes use;
            % only Q depends on the network (the std_draws property says
            % how), and the leading columns do not depend on Q.
            C = obj.n_cellTypes;
            obj.std_draws = [];
            obj.stf_draws = [];
            obj.std_clipped = zeros(1, C);
            draw_std = any(obj.std_spread > 0);
            draw_stf = any(obj.stf_spread > 0);
            if ~draw_std && ~draw_stf
                return;
            end
            pair = obj.compile_synapse_config();
            stream_state = rng;
            if draw_std
                seed_std = obj.std_seed;
                if isempty(seed_std)
                    seed_std = obj.rng_seeds(1) + 32452843;
                end
                Q = max(5, 2 * max(cellfun(@numel, pair.tau_b_rec(:))) + 1);
                rng(seed_std, 'twister');
                obj.std_draws = randn(obj.n, Q);
            end
            if draw_stf
                seed_stf = obj.stf_seed;
                if isempty(seed_stf)
                    seed_stf = obj.rng_seeds(1) + 49979687;
                end
                Q = max(4, 3 * max(cellfun(@numel, pair.tau_g_dec(:))) + 1);
                rng(seed_stf, 'twister');
                obj.stf_draws = randn(obj.n, Q);
            end
            rng(stream_state);

            % What the ordering rule moved: a neuron counts once however
            % many of its routes are chains.
            if draw_std
                counts = obj.n_per_type;
                pair = obj.compile_synapse_config(counts);
                for pre = 1:C
                    moved = false(counts(pre), 1);
                    for post = 1:C
                        P = pair.route{pre, post}.P;
                        if isfield(P, 'clipped')
                            moved = moved | P.clipped;
                        end
                    end
                    obj.std_clipped(pre) = nnz(moved);
                end
                vprintf(obj.verbose, 'verbose', ['Per-neuron depression parameters drawn (seed %d, ' ...
                    '%d columns): spread %s, reserve refill raised to the floor on %s neurons\n'], ...
                    seed_std, size(obj.std_draws, 2), mat2str(obj.std_spread), mat2str(obj.std_clipped));
            end
            if draw_stf
                vprintf(obj.verbose, 'verbose', ['Per-neuron facilitation parameters drawn (seed %d, ' ...
                    '%d columns): spread %s\n'], seed_stf, size(obj.stf_draws, 2), mat2str(obj.stf_spread));
            end
        end

        function rows = spread_type_rows(obj, counts)
            % The rows of std_draws / stf_draws that belong to each cell
            % type, checked against the model as it is now: the draws are
            % made by build(), and a model changed since (another n, f or
            % spread row) must be built again before its parameters are read.
            C = obj.n_cellTypes;
            n_drawn = max(size(obj.std_draws, 1), size(obj.stf_draws, 1));
            if ~isequal(reshape(counts, 1, []), obj.n_per_type) || n_drawn ~= obj.n || ...
                    numel(obj.std_spread) ~= C || numel(obj.stf_spread) ~= C
                error('SRNNCellTypePairs:StaleSpreadDraws', ...
                    ['The per-neuron synapse draws (std_draws, stf_draws) were made for another ' ...
                    'network (n, f or the spreads changed since build()). Call build() again.']);
            end
            rows = obj.type_indices;
        end

        function build_tau_a_matrix(obj)
            % BUILD_TAU_A_MATRIX Draw the per-neuron SFA ladders tau_a_matrix
            %
            % See the tau_a_spread property for the rule. Leaves tau_a_matrix
            % EMPTY when every spread is zero, so the shared-row branch is
            % taken everywhere and results are bit-identical to before.
            %
            % The draw is n x 2 for ALL neurons at once and indexed by type, so
            % type q's ladders do not depend on which other types carry a
            % spread. Own RNG substream, saved and restored, so W, the
            % setpoints, the stimulus and x0 are bit-identical with or without
            % the draw; pinned to 'twister' (rng(seed) alone keeps whatever
            % generator is current, which differs between the client and a
            % parallel worker -- see UserNotes.md).
            obj.tau_a_matrix = [];
            obj.tau_a_clipped = zeros(1, obj.n_cellTypes);
            if ~any(obj.tau_a_spread > 0 & obj.n_a > 0)
                return;                        % nothing to spread: stay on the shared-row branch
            end
            seed = obj.tau_a_seed;
            if isempty(seed)
                seed = obj.rng_seeds(1) + 15485863;
            end
            stream_state = rng;
            rng(seed, 'twister');
            z = randn(obj.n, 2);
            rng(stream_state);

            C = obj.n_cellTypes;
            M = cell(1, C);
            parts = cell(1, C);
            for q = 1:C
                tau = reshape(obj.tau_a{q}, 1, []);
                K = numel(tau);
                idx = obj.type_indices{q};
                nq = numel(idx);
                if K == 0
                    M{q} = zeros(nq, 0);
                    parts{q} = sprintf('%s none', obj.cell_type_names{q});
                    continue;
                end
                s = obj.tau_a_spread(q);
                if s == 0
                    M{q} = repmat(tau, nq, 1);     % exactly the nominal, not exp(log(tau))
                    parts{q} = sprintf('%s spread 0', obj.cell_type_names{q});
                    continue;
                end
                d_fast = s * z(idx, 1);
                d_slow = s * z(idx, 2);
                n_clipped = 0;
                if K == 1
                    % One timescale: the FAST-end normal, the one the first
                    % rung of a multi-timescale ladder reads on this seed
                    % (see the tau_a_spread property). No ordering to keep.
                    w = 0;
                else
                    % MINIMUM LOG-SEPARATION FLOOR (TR, 2026-09-14). The two end
                    % draws are independent, so a neuron's jittered ends can come
                    % closer than the nominal or even cross. Every neuron keeps at
                    % least a quarter of the nominal log-span: where
                    % log(slow_i/fast_i) < log(slow/fast)/4 the two ends are pushed
                    % apart SYMMETRICALLY about their log-midpoint until the gap
                    % equals the floor. That keeps the neuron's overall speed (the
                    % draw's midpoint), keeps tau_a{q}(end) the slowest rung of
                    % every neuron, and keeps the interior rungs monotone because
                    % they interpolate between the ends. At spread 0.25 on the
                    % shortest tau-sweep ladder (ratio 4) it moves ~0.16% of
                    % neurons; on the paper ladder (ratio 40) essentially none.
                    % The count is kept in tau_a_clipped(q) so it is never silent.
                    span  = log(tau(end)) - log(tau(1));
                    floor_gap = span / 4;
                    gap   = span + d_slow - d_fast;
                    short = gap < floor_gap;
                    n_clipped = nnz(short);
                    if n_clipped > 0
                        mid = (d_fast(short) + d_slow(short)) / 2;   % log-midpoint offset
                        half = (floor_gap - span) / 2;                % offsets that give exactly the floor
                        d_fast(short) = mid - half;
                        d_slow(short) = mid + half;
                    end
                    w = (log(tau) - log(tau(1))) / (log(tau(end)) - log(tau(1)));
                end
                obj.tau_a_clipped(q) = n_clipped;
                M{q} = exp(log(tau) + (1 - w) .* d_fast + w .* d_slow);   % nq x K
                parts{q} = sprintf('%s spread %.3g, slowest %.3g-%.3g s (nominal %.3g), %d clipped to the floor', ...
                    obj.cell_type_names{q}, s, min(M{q}(:, end)), max(M{q}(:, end)), tau(end), n_clipped);
            end
            obj.tau_a_matrix = M;
            vprintf(obj.verbose, 'verbose', 'Per-neuron SFA ladders drawn (seed %d): %s\n', seed, strjoin(parts, '; '));
        end

        function tf = has_setpoint_heterogeneity(obj)
            % HAS_SETPOINT_HETEROGENEITY Whether a per-neuron S_c was requested.
            tf = ~isempty(obj.mu_S_c) || any(obj.sigma_S_c > 0);
        end

        function build_setpoints(obj)
            % BUILD_SETPOINTS Draw the per-neuron nonlinearity setpoints S_c_vec
            %
            % S_c_i = mu_S_c(q) + sigma_S_c(q) * randn for each neuron of type
            % q, with an empty mu_S_c falling back to the shared scalar S_c.
            % Leaves S_c_vec EMPTY when no heterogeneity was requested, which
            % keeps every downstream code path on the scalar branch and the
            % results bit-identical to a model without this feature.

            obj.S_c_vec = [];
            if ~obj.has_setpoint_heterogeneity()
                return;
            end

            % Own RNG substream: the state is saved and restored so W, the
            % stimulus and x0 are bit-identical whether or not setpoints are
            % drawn (initialize_state draws x0 from whatever state build left
            % behind). The offset keeps the draw off the stream that produced
            % W's first column, which seeding with rng_seeds(1) would not do.
            seed = obj.S_c_seed;
            if isempty(seed)
                seed = obj.rng_seeds(1) + 104729;
            end
            stream_state = rng;
            rng(seed, 'twister');
            z = randn(obj.n, 1);
            rng(stream_state);

            C = obj.n_cellTypes;
            idx = obj.type_indices;
            mu = SRNNCellTypePairs.pick(obj.mu_S_c, repmat(obj.S_c, 1, C));
            vals = zeros(obj.n, 1);
            parts = cell(1, C);
            for q = 1:C
                vals(idx{q}) = mu(q) + obj.sigma_S_c(q) * z(idx{q});
                parts{q} = sprintf('%s %.4f +/- %.4f', ...
                    obj.cell_type_names{q}, mu(q), obj.sigma_S_c(q));
            end
            obj.S_c_vec = vals;

            vprintf(obj.verbose, 'verbose', 'Per-neuron S_c drawn (seed %g): %s\n', seed, strjoin(parts, ', '));
        end

        function build_stimulus(obj)
            obj.generate_stimulus();
            obj.u_interpolant = griddedInterpolant( ...
                obj.t_ex, obj.u_ex', 'linear', 'none');
            obj.S0 = SRNNCellTypePairs.initialize_state(obj.get_params());
        end

        function generate_stimulus(obj)
            dt = 1 / obj.fs;
            if isempty(obj.input_config.intrinsic_drive)
                obj.input_config.intrinsic_drive = zeros(obj.n, 1);
            end
            params = obj.get_params();
            [u_stim, t_stim] = SRNNCellTypePairs.generate_external_input( ...
                params, obj.T_range(2), obj.fs, obj.rng_seeds(2), obj.input_config);
            if obj.T_range(1) < 0
                t_pre = (obj.T_range(1):dt:-dt)';
                obj.t_ex = [t_pre; t_stim];
                obj.u_ex = [zeros(obj.n, numel(t_pre)), u_stim];
            else
                keep = t_stim >= obj.T_range(1);
                obj.t_ex = t_stim(keep);
                obj.u_ex = u_stim(:, keep);
            end
            obj.u_ex = obj.u_ex .* obj.u_ex_scale;
        end

        function decimate_and_unpack(obj)
            sample_indices = 1:obj.plot_deci:numel(obj.t_out);
            t_plot = obj.t_out(sample_indices);
            S_plot = obj.S_out(sample_indices, :);
            [x, a, b, r, synaptic_output, g] = ...
                SRNNCellTypePairs.unpack_and_compute_states( ...
                S_plot, obj.cached_params);
            u = SRNNCellTypePairs.split_by_type( ...
                obj.u_ex(:, sample_indices), obj.cached_params, 1);
            range = obj.T_plot;
            if isempty(range), range = obj.T_range; end
            keep = t_plot >= range(1) & t_plot <= range(2);
            obj.plot_data = struct( ...
                't', t_plot(keep), ...
                'u', SRNNCellTypePairs.trim_named(u, 2, keep), ...
                'x', SRNNCellTypePairs.trim_named(x, 2, keep), ...
                'r', SRNNCellTypePairs.trim_named(r, 2, keep), ...
                'a', SRNNCellTypePairs.trim_named(a, 3, keep), ...
                'b', SRNNCellTypePairs.trim_routes(b, 3, keep), ...
                'g', SRNNCellTypePairs.trim_routes(g, 3, keep), ...
                'synaptic_output', ...
                    SRNNCellTypePairs.trim_routes(synaptic_output, 2, keep));
        end
    end

    %% Plotting and spectrum inspection
    methods
        function [fig_handle, ax_handles] = plot(obj, varargin)
            if ~obj.has_run || isempty(obj.plot_data)
                error('SRNNCellTypePairs:NotRun', ...
                    'Run the model with store_decimated_state=true before plotting.');
            end
            range = obj.T_plot;
            for k = 1:2:numel(varargin)
                if strcmpi(varargin{k}, 'T_plot'), range = varargin{k + 1}; end
            end
            if isempty(range), range = obj.T_range; end

            p = obj.plot_data;
            has_a = any(obj.n_a > 0);
            has_b = any(obj.n_b_pairs(:) > 0);
            has_g = any(obj.n_g_pairs(:) > 0);
            has_lya = ~strcmpi(obj.lya_method, 'none') && ~isempty(obj.lya_results);
            n_panels = 4 + has_a + has_b + has_g + has_lya;
            fig_handle = figure('Name', 'SRNNCellTypePairs time series');
            tiledlayout(n_panels, 1);
            ax_handles = gobjects(n_panels, 1);
            panel = 0;

            panel = panel + 1; ax_handles(panel) = nexttile;
            SRNNCellTypePairs.plot_named_series( ...
                p.t, p.u, obj.cell_type_names, 'External input', true);
            panel = panel + 1; ax_handles(panel) = nexttile;
            SRNNCellTypePairs.plot_named_series( ...
                p.t, p.x, obj.cell_type_names, 'Dendritic state', false);
            panel = panel + 1; ax_handles(panel) = nexttile;
            SRNNCellTypePairs.plot_named_series( ...
                p.t, p.r, obj.cell_type_names, 'Firing rate', false);
            panel = panel + 1; ax_handles(panel) = nexttile;
            SRNNCellTypePairs.plot_route_series( ...
                p.t, p.synaptic_output, obj.cell_type_names, ...
                'Synaptic output', true);
            if has_a
                panel = panel + 1; ax_handles(panel) = nexttile;
                % The adaptation TERM the neuron feels, (c/K) * sum_k a_ik -- what
                % is subtracted inside the nonlinearity -- not the raw sum, so the
                % panel is on the same footing as x (TR, 2026-09-14).
                a_collapsed = SRNNCellTypePairs.collapse_named(p.a, obj.cell_type_names, 'sum');
                c_eff = obj.c ./ max(1, obj.n_a);
                for q = 1:obj.n_cellTypes
                    a_collapsed.(obj.cell_type_names{q}) = c_eff(q) * a_collapsed.(obj.cell_type_names{q});
                end
                SRNNCellTypePairs.plot_named_series( ...
                    p.t, a_collapsed, obj.cell_type_names, 'SFA (c/K)\Sigma a', false);
            end
            if has_b
                panel = panel + 1; ax_handles(panel) = nexttile;
                % Each route's depression factor (std_route_factor): the
                % product of its components on a product route, the
                % releasable pool b1 on a chain route.
                [b_collapsed, std_label] = SRNNCellTypePairs.std_factors(p.b, obj.get_params());
                SRNNCellTypePairs.plot_route_series( ...
                    p.t, b_collapsed, obj.cell_type_names, std_label, true, true);
            end
            if has_g
                panel = panel + 1; ax_handles(panel) = nexttile;
                % Each route's facilitation factor (stf_route_factor): the
                % product of its components on an output-only route, the
                % release probability g on a release-coupled one.
                [g_collapsed, stf_label] = SRNNCellTypePairs.stf_factors(p.g, obj.get_params());
                SRNNCellTypePairs.plot_route_series( ...
                    p.t, g_collapsed, obj.cell_type_names, stf_label, true);
            end
            if has_lya
                panel = panel + 1; ax_handles(panel) = nexttile;
                if isfield(obj.lya_results, 'local_lya')
                    plot(obj.lya_results.t_lya, obj.lya_results.local_lya, ...
                        'Color', lines(1));
                    hold on;
                    yline(0, '--k');
                    ylabel('\lambda_1');
                    xlim(range);
                    if isfield(obj.lya_results, 'LLE')
                        y_limits = ylim;
                        text(range(2), y_limits(1) + 0.05 * diff(y_limits), ...
                            ['$\lambda_1 = ' sprintf('%.2f', obj.lya_results.LLE) '$'], ...
                            'HorizontalAlignment', 'right', ...
                            'VerticalAlignment', 'bottom', ...
                            'Interpreter', 'latex');
                    end
                    hold off;
                elseif isfield(obj.lya_results, 'local_LE_spectrum_t')
                    plot(obj.lya_results.t_lya, obj.lya_results.local_LE_spectrum_t);
                    ylabel('Local LE');
                end
            end
            linkaxes(ax_handles, 'x');
            xlim(ax_handles(end), range);
            xlabel(ax_handles(end), 'Time (s)');
        end

        function [fig_handle, ax_handles] = plot_celltypes(obj, varargin)
            if ~obj.has_run || isempty(obj.plot_data)
                error('SRNNCellTypePairs:NotRun', ...
                    'Run the model with store_decimated_state=true before plotting.');
            end

            range = obj.T_plot;
            for k = 1:2:numel(varargin)
                if strcmpi(varargin{k}, 'T_plot'), range = varargin{k + 1}; end
            end
            if isempty(range), range = obj.T_range; end

            p = obj.plot_data;
            has_a = any(obj.n_a > 0);
            has_b = any(obj.n_b_pairs(:) > 0);
            has_g = any(obj.n_g_pairs(:) > 0);
            has_lya = ~strcmpi(obj.lya_method, 'none') && ~isempty(obj.lya_results);
            n_rows = 4 + has_a + has_b + has_g + has_lya;
            C = obj.n_cellTypes;
            colors = SRNNCellTypePairs.type_colors(C);
            % Each route's depression factor (std_route_factor): the product
            % of its components on a product route, b1 on a chain route.
            % Likewise each route's facilitation factor (stf_route_factor):
            % g, not g h, on a release-coupled route.
            params_now = obj.get_params();
            [b_collapsed, std_label] = SRNNCellTypePairs.std_factors(p.b, params_now);
            [g_collapsed, stf_label] = SRNNCellTypePairs.stf_factors(p.g, params_now);
            fig_handle = figure('Name', 'SRNNCellTypePairs by presynaptic type');
            layout = tiledlayout(fig_handle, n_rows, C, ...
                'TileSpacing', 'compact', 'Padding', 'compact');
            ax_handles = gobjects(n_rows, C);

            for q = 1:C
                name = obj.cell_type_names{q};
                row = 0;
                basic = {p.u.(name), p.x.(name), p.r.(name)};
                basic_labels = {'External input', 'Dendritic state', 'Firing rate'};
                for k = 1:numel(basic)
                    row = row + 1;
                    tile_index = (row - 1) * C + q;
                    ax = nexttile(layout, tile_index);
                    ax_handles(row, q) = ax;
                    SRNNCellTypePairs.plot_celltype_lines(ax, p.t, basic{k}, colors(q, :));
                    if q == 1, ylabel(ax, basic_labels{k}); end
                    if row == 1, title(ax, name, 'Interpreter', 'none'); end
                end
                row = row + 1;
                ax = nexttile(layout, (row - 1) * C + q);
                ax_handles(row, q) = ax;
                SRNNCellTypePairs.plot_postsynaptic_route_lines( ...
                    ax, p.t, p.synaptic_output.(name), obj.cell_type_names);
                if q == 1, ylabel(ax, 'Synaptic output'); end
                if has_a
                    row = row + 1;
                    ax = nexttile(layout, (row - 1) * C + q);
                    ax_handles(row, q) = ax;
                    if isempty(p.a.(name))
                        SRNNCellTypePairs.show_empty_axis(ax, 'No SFA');
                    else
                        % (c/K) * sum_k a_ik, the term subtracted inside the
                        % nonlinearity, not the raw sum (TR, 2026-09-14).
                        c_eff_q = obj.c(q) / max(1, obj.n_a(q));
                        values = c_eff_q * reshape(sum(p.a.(name), 2), ...
                            obj.n_per_type(q), []);
                        SRNNCellTypePairs.plot_celltype_lines(ax, p.t, values, colors(q, :));
                    end
                    if q == 1, ylabel(ax, 'SFA (c/K)\Sigma a'); end
                end
                if has_b
                    row = row + 1;
                    ax = nexttile(layout, (row - 1) * C + q);
                    ax_handles(row, q) = ax;
                    SRNNCellTypePairs.plot_postsynaptic_route_lines( ...
                        ax, p.t, b_collapsed.(name), obj.cell_type_names);
                    if q == 1, ylabel(ax, std_label); end
                end
                if has_g
                    row = row + 1;
                    ax = nexttile(layout, (row - 1) * C + q);
                    ax_handles(row, q) = ax;
                    SRNNCellTypePairs.plot_postsynaptic_route_lines( ...
                        ax, p.t, g_collapsed.(name), obj.cell_type_names);
                    if q == 1, ylabel(ax, stf_label); end
                end
                if has_lya
                    row = row + 1;
                    ax = nexttile(layout, (row - 1) * C + q);
                    ax_handles(row, q) = ax;
                    if isfield(obj.lya_results, 'local_lya')
                        plot(ax, obj.lya_results.t_lya, obj.lya_results.local_lya, 'k');
                        if q == 1, ylabel(ax, 'Local LLE'); end
                    else
                        plot(ax, obj.lya_results.t_lya, ...
                            obj.lya_results.local_LE_spectrum_t);
                        if q == 1, ylabel(ax, 'Local LE'); end
                    end
                end
            end

            linkaxes(ax_handles(:), 'x');
            xlim(ax_handles(1, 1), range);
            for q = 1:C
                xlabel(ax_handles(end, q), 'Time (s)');
            end
        end

        function [fig_handle, ax_handles] = plot_eigenvalues(obj, times_sec)
            if isempty(obj.S_out)
                error('SRNNCellTypePairs:NoStateData', ...
                    'Set store_full_state=true before running.');
            end
            sample_indices = round((times_sec - obj.t_out(1)) * obj.fs) + 1;
            sample_indices = unique(max(1, min(sample_indices, size(obj.S_out, 1))));
            n_plots = numel(sample_indices);
            fig_handle = figure('Name', 'SRNNCellTypePairs Jacobian eigenvalues');
            ax_handles = gobjects(n_plots, 1);
            n_cols = ceil(sqrt(n_plots));
            n_rows = ceil(n_plots / n_cols);
            for k = 1:n_plots
                ax_handles(k) = subplot(n_rows, n_cols, k);
                J = SRNNCellTypePairs.compute_Jacobian_fast( ...
                    obj.S_out(sample_indices(k), :)', obj.cached_params);
                ev = eig(full(J));
                plot(real(ev), imag(ev), 'ko', 'MarkerSize', 3);
                xline(0, 'r--'); yline(0, 'k-'); axis equal; grid on;
                title(sprintf('t = %.3g s', obj.t_out(sample_indices(k))));
                xlabel('Re(\lambda)'); ylabel('Im(\lambda)');
            end
        end

        function [fig_handle, ax_handles] = plot_W_spectrum(obj)
            if ~obj.is_built
                error('SRNNCellTypePairs:NotBuilt', 'Call build() first.');
            end
            SRNNCellTypePairs.require_scalar_tau_d(obj.cached_params.tau_d, 'plot_W_spectrum');
            A = -speye(obj.n) + obj.W;
            spectra = {eig(full(A)), eig(full(A / obj.tau_d))};
            titles = {'-I + W', '(-I + W)/\tau_d'};
            fig_handle = figure('Name', 'Empirical connectivity spectra');
            ax_handles = gobjects(2, 1);
            for k = 1:2
                ax_handles(k) = subplot(1, 2, k);
                plot(real(spectra{k}), imag(spectra{k}), 'ko', 'MarkerSize', 3);
                xline(0, 'r--'); yline(0, 'k-'); axis equal; grid on;
                xlabel('Re(\lambda)'); ylabel('Im(\lambda)'); title(titles{k});
            end
        end

        function [fig_handle, ax_handle] = plot_W(obj, ax, clim_val)
            % PLOT_W Image the connectivity matrix with a diverging red/white/blue
            % colormap and a symmetric colour range, so zero is white and the
            % sign of every synapse is readable at a glance.
            %
            % This plots obj.W -- the SCALED matrix, after level_of_chaos and
            % rescale_by_abscissa -- i.e. the network actually simulated, and the
            % one R and lambda_O describe. RMTBlocks.plot_W shows the generator's
            % unscaled output instead, which differs by those factors.
            %
            % Cell-type boundaries are drawn over the image, since the point of
            % this class is that the (post, pre) blocks can differ: each block of
            % the picture is one route.
            %
            %   plot_W()             - new figure, clim from the off-diagonal max
            %   plot_W(ax)           - draw into ax
            %   plot_W(ax, clim_val) - draw into ax with a shared clim, for
            %                          comparing two networks on equal footing
            if ~obj.is_built
                error('SRNNCellTypePairs:NotBuilt', 'Call build() first.');
            end
            if nargin < 2 || isempty(ax)
                fig_handle = figure('Name', 'SRNNCellTypePairs W');
                ax = axes(fig_handle);
            else
                fig_handle = ancestor(ax, 'figure');
            end
            ax_handle = ax;

            W_plot = full(obj.W);

            % Auto range from the OFF-DIAGONAL entries: a diagonal shift, if any,
            % is rendered as-is and simply saturates rather than flattening the
            % rest of the picture.
            if nargin < 3 || isempty(clim_val)
                W_no_diag = W_plot;
                W_no_diag(1:obj.n+1:end) = 0;
                clim_val = ceil(max(abs(W_no_diag(:))) * 10) / 10;
                if clim_val == 0 || ~isfinite(clim_val)
                    clim_val = 0.1;
                end
            end

            imagesc(ax, W_plot);
            colormap(ax, redwhiteblue_colormap(256));
            clim(ax, [-clim_val, clim_val]);
            axis(ax, 'square');
            colorbar(ax);

            % Block boundaries and type labels at the centre of each band.
            counts = obj.n_per_type;
            edges = cumsum(counts);
            hold(ax, 'on');
            for k = 1:numel(edges) - 1
                e = edges(k) + 0.5;
                plot(ax, [e e], [0.5, obj.n + 0.5], 'k-', 'LineWidth', 0.75);
                plot(ax, [0.5, obj.n + 0.5], [e e], 'k-', 'LineWidth', 0.75);
            end
            hold(ax, 'off');
            centres = cumsum(counts) - counts / 2 + 0.5;
            set(ax, 'XTick', centres, 'XTickLabel', obj.cell_type_names, ...
                    'YTick', centres, 'YTickLabel', obj.cell_type_names, ...
                    'TickLength', [0 0]);
            xlabel(ax, 'presynaptic type');
            ylabel(ax, 'postsynaptic type');
            title(ax, sprintf('W  (level\\_of\\_chaos = %g,  R = %.3f)', ...
                obj.level_of_chaos, obj.R));
        end

        function [fig_handle, ax_handle] = plot_weight_histogram(obj, bin_edges)
            if ~obj.is_built
                error('SRNNCellTypePairs:NotBuilt', 'Call build() first.');
            end
            values = nonzeros(obj.W);
            if nargin < 2 || isempty(bin_edges)
                radius = max(abs(values));
                if isempty(radius) || radius == 0, radius = 1; end
                bin_edges = linspace(-radius, radius, 51);
            end
            colors = SRNNCellTypePairs.type_colors(obj.n_cellTypes);
            fig_handle = figure('Name', 'Weights by presynaptic cell type');
            ax_handle = axes(fig_handle); hold(ax_handle, 'on');
            % Back-to-front, so type 1 (E) sits on top of the others; the
            % handles are collected by TYPE index so the legend still reads in
            % natural order.
            bars = gobjects(1, obj.n_cellTypes);
            for q = SRNNCellTypePairs.draw_order(obj.n_cellTypes)
                wq = nonzeros(obj.W(:, obj.type_indices{q}));
                bars(q) = histogram(ax_handle, wq, bin_edges, 'DisplayName', ...
                    obj.cell_type_names{q}, 'FaceColor', colors(q, :), ...
                    'EdgeColor', 'none', 'FaceAlpha', 0.45);
            end
            hold(ax_handle, 'off');
            legend(ax_handle, bars, obj.cell_type_names, 'Location', 'best');
            xlabel(ax_handle, 'Weight'); ylabel(ax_handle, 'Count');
        end
    end

    %% State layout, dynamics, and Jacobian
    methods (Static)
        % The solver registry -- solver_names, deterministic_solver_names,
        % stochastic_solver_names, resolve_solver and check_ode_solver -- used to
        % be statics here, duplicated verbatim from SRNNModel2. They now live as
        % shared functions in src/model/integrators/ and are called by bare
        % name, with this class's name passed as the err_id_prefix so the error
        % identifiers are unchanged.

        function names = activation_names()
            % ACTIVATION_NAMES Valid values of the `activation` property.
            names = {'logistic', 'piecewise', 'tanh'};
        end

        function check_activation_custom(c)
            % CHECK_ACTIVATION_CUSTOM Validate the escape-hatch {fn, dfn} pair.
            ok = iscell(c) && numel(c) == 2 && ...
                all(cellfun(@(h) isa(h, 'function_handle'), c));
            if ~ok
                error('SRNNCellTypePairs:InvalidParams', ...
                    ['activation_custom must be a 1x2 cell of function handles, ' ...
                    '{phi, phi_derivative}, or empty to use the named `activation`.']);
            end
        end

        function val = scale_tilde_mat(rel, F)
            % SCALE_TILDE_MAT Elementwise rel*F, keeping exact zeros at zero.
            % A disconnected network has alpha = 0 hence F = Inf, and 0*Inf would
            % be NaN, which would then poison W.
            val = rel * F;
            val(rel == 0) = 0;
        end

        function v = scalar_for_all_types(v, alias)
            % What a *_all alias writes: the scalar itself, which
            % complete_type_defaults broadcasts to every type and validate
            % checks. Anything but one number is refused here, where the
            % alias is named.
            if ~(isnumeric(v) && isscalar(v))
                error('SRNNCellTypePairs:InvalidParams', ...
                    '%s takes one number, the value of every cell type.', alias);
            end
        end

        function val = pick(override, fallback)
            % PICK The override when set, else the fallback.
            if isempty(override), val = fallback; else, val = override; end
        end

        function layout = make_state_layout(n, counts, n_a, n_b, n_g)
            C = numel(counts);
            layout = struct('a', {cell(1, C)}, 'b', {cell(1, C)}, ...
                'g', {cell(1, C)}, 'x', []);
            layout.b = cell(C, C);
            layout.g = cell(C, C);
            cursor = 0;
            for q = 1:C
                len = counts(q) * n_a(q);
                layout.a{q} = cursor + (1:len);
                cursor = cursor + len;
            end
            for pre = 1:C
                for post = 1:C
                    len = counts(pre) * n_b(pre, post);
                    layout.b{pre, post} = cursor + (1:len);
                    cursor = cursor + len;
                end
            end
            for pre = 1:C
                for post = 1:C
                    len = counts(pre) * n_g(pre, post);
                    layout.g{pre, post} = cursor + (1:len);
                    cursor = cursor + len;
                end
            end
            layout.x = cursor + (1:n);
            layout.N = cursor + n;
        end

        function require_scalar_tau_d(tau_d, caller)
            %REQUIRE_SCALAR_TAU_D Refuse a per-neuron tau_d in code that assumes one time constant.
            %
            %   SRNNCellTypePairs.require_scalar_tau_d(params.tau_d, 'caller name')
            %
            % params.tau_d is a scalar unless the model has a per-neuron
            % dendritic time constant (tau_d_spread, tau_d_values), when it
            % is n x 1. Code that converts an eigenvalue to a rate by
            % (lambda - 1) / tau_d, centers a disk on -1 / tau_d or filters
            % with one time constant has no meaning for a vector, and is
            % not to be given a mean in its place: it calls this first.
            if ~isscalar(tau_d)
                error('SRNNCellTypePairs:PerNeuronTauDUnsupported', ...
                    ['%s assumes one dendritic time constant for the network and this model ' ...
                    'has one per neuron (tau_d_spread or tau_d_values; %d values). It is not ' ...
                    'supported there, and no mean is substituted.'], caller, numel(tau_d));
            end
        end

        function S0 = initialize_state(params)
            % Adaptation starts at 0, every route's state at the values its
            % model states (route_model: initial), and x is drawn.
            layout = params.state_layout;
            S0 = zeros(layout.N, 1);
            for pre = 1:params.n_cellTypes
                for post = 1:params.n_cellTypes
                    route = params.route{pre, post};
                    S0(route.idx) = repmat(route.model.initial(route.P), params.n_per_type(pre), 1);   % numel matches; column-major is component-major
                end
            end
            S0(layout.x) = params.x0_std .* randn(params.n, 1);
        end

        function route = compile_route(cfg, opts)
            %COMPILE_ROUTE One entry of the route table: a route's model and parameters.
            %
            %   route = SRNNCellTypePairs.compile_route(cfg, opts)
            %
            % cfg.std and cfg.stf are the route's configuration ([] when
            % absent); opts goes to the model's compile (npre, zero_floor,
            % label, err_id_prefix). Returns
            %   model  the route model (route_model), a struct of handles
            %   P      model.compile(cfg.std, cfg.stf, opts)
            %   cfg, opts   as given, so the route can be compiled again
            %   idx    the route's rows of the state vector, filled in by
            %          get_params: [layout.b{pre, post}, layout.g{pre, post}],
            %          so that reshape(S(idx), npre, P.ns) is the route's
            %          state and dS(idx) = ds puts its derivative back
            %   A_is_diagonal   the model states (P.coupling) that no state
            %          variable's derivative depends on another, so A is
            %          diagonal; jacobian_times then applies only its diagonal
            %
            % THE MODEL IS CHOSEN HERE AND NOWHERE ELSE in the class, from
            % the route's std.model and stf.model. Each is absent or
            % 'product' (today's forms; the field is taken out before the
            % model's compile) or 'chain':
            %   neither is 'chain'    route_product
            %   std.model = 'chain'   route_pool, the chained vesicle pools
            %   stf.model = 'chain'   route_pool, release-coupled
            %                         facilitation; the route's depression
            %                         is then absent, one component (the
            %                         single pool) or the chain
            % Anything else errors SRNNCellTypePairs:UnknownStdModel or
            % SRNNCellTypePairs:UnknownStfModel. Which combinations the
            % pool model takes is its own business (route_pool: a chain
            % with output-only facilitation is refused there, for one).
            name = 'product';
            std_cfg = cfg.std;
            stf_cfg = cfg.stf;
            if isstruct(std_cfg) && isscalar(std_cfg) && isfield(std_cfg, 'model')
                asked = std_cfg.model;
                is_text = (ischar(asked) && isrow(asked)) || (isstring(asked) && isscalar(asked));
                if is_text && strcmp(asked, 'chain')
                    name = 'pool';
                elseif is_text && strcmp(asked, 'product')
                    std_cfg = rmfield(std_cfg, 'model');
                else
                    label = 'a route';
                    if isfield(opts, 'label'), label = ['route ' opts.label]; end
                    error('SRNNCellTypePairs:UnknownStdModel', ...
                        'std.model on %s must be ''product'' or ''chain''.', label);
                end
            end
            if isstruct(stf_cfg) && isscalar(stf_cfg) && isfield(stf_cfg, 'model')
                asked = stf_cfg.model;
                is_text = (ischar(asked) && isrow(asked)) || (isstring(asked) && isscalar(asked));
                if is_text && strcmp(asked, 'chain')
                    name = 'pool';
                elseif is_text && strcmp(asked, 'product')
                    stf_cfg = rmfield(stf_cfg, 'model');
                else
                    label = 'a route';
                    if isfield(opts, 'label'), label = ['route ' opts.label]; end
                    error('SRNNCellTypePairs:UnknownStfModel', ...
                        'stf.model on %s must be ''product'' or ''chain''.', label);
                end
            end
            model = route_model(name);
            P = model.compile(std_cfg, stf_cfg, opts);
            route = struct('model', model, 'P', P, 'cfg', cfg, 'opts', opts, 'idx', [], ...
                'A_is_diagonal', isdiag(P.coupling));
        end

        function route = active_routes(params)
            %ACTIVE_ROUTES The route table that dynamics_fast, compute_Jacobian_fast,
            % jacobian_times and unpack_and_compute_states evaluate.
            %
            % It is params.route as get_params compiled it, with one
            % exception. params.std_zero_floor is an option of the class that
            % callers switch ON THE PARAMS STRUCT after get_params
            % (test_SRNNCellTypePairs, test_jacobian_times and
            % test_SRNNCellTypePairs_tau_a_spread check both settings that
            % way), and the option is compiled into every route's P. So when
            % the struct states another setting than the table was compiled
            % with, the routes are compiled again for it. That costs a
            % compile per route per call and is meant for such checks; a
            % model that wants the floor sets the property before build().
            % Switching the floor ON over a chain route errors here
            % (ChainZeroFloor, from the route's compile), as it does at
            % build: a chain route is never silently given a floor.
            route = params.route;
            if params.std_zero_floor == route{1}.opts.zero_floor
                return;
            end
            for k = 1:numel(route)
                opts = route{k}.opts;
                opts.zero_floor = params.std_zero_floor;
                again = SRNNCellTypePairs.compile_route(route{k}.cfg, opts);
                again.idx = route{k}.idx;
                route{k} = again;
            end
        end

        function [u_ex, t_ex] = generate_external_input(params, T, fs, rng_seed, config)
            if isfield(config, 'generator') && isa(config.generator, 'function_handle')
                [u_ex, t_ex] = config.generator(params, T, fs, rng_seed, config);
                return;
            end
            rng(rng_seed, 'twister');
            t_ex = (0:1/fs:T)';
            nt = numel(t_ex);
            n_steps = config.n_steps;
            if numel(config.no_stim_pattern) ~= n_steps
                error('SRNNCellTypePairs:InvalidStimulus', ...
                    'no_stim_pattern must have n_steps elements.');
            end
            if config.positive_only
                amplitudes = config.amp .* abs(randn(params.n, n_steps));
            else
                amplitudes = config.amp .* randn(params.n, n_steps);
            end
            mask = false(params.n, n_steps);
            for q = 1:params.n_cellTypes
                name = params.cell_type_names{q};
                idx = params.type_indices{q};
                mask(idx, :) = rand(numel(idx), n_steps) < config.step_density.(name);
            end
            amplitudes = amplitudes .* mask;
            amplitudes(:, config.no_stim_pattern) = 0;
            u_ex = zeros(params.n, nt);
            edges = round(linspace(1, nt + 1, n_steps + 1));
            for step = 1:n_steps
                idx = edges(step):min(edges(step + 1) - 1, nt);
                u_ex(:, idx) = repmat(amplitudes(:, step), 1, numel(idx));
            end
            drive = config.intrinsic_drive;
            if isscalar(drive), drive = repmat(drive, params.n, 1); end
            if ~isequal(size(drive), [params.n, 1])
                error('SRNNCellTypePairs:InvalidStimulus', ...
                    'intrinsic_drive must be scalar or n-by-1.');
            end
            u_ex = u_ex + drive;
        end

        function dS = dynamics_fast(t, S, params)
            u = params.u_interpolant(t)';
            C = params.n_cellTypes;
            layout = params.state_layout;
            route = SRNNCellTypePairs.active_routes(params);
            x = S(layout.x);
            x_eff = x;
            a = cell(1, C);
            for q = 1:C
                if params.n_a(q) > 0
                    idx = params.type_indices{q};
                    a{q} = reshape(S(layout.a{q}), params.n_per_type(q), params.n_a(q));
                    x_eff(idx) = x_eff(idx) - params.c_eff(q) .* sum(a{q}, 2);
                end
            end
            rate = params.activation_function(x_eff);

            dS = zeros(layout.N, 1);
            for q = 1:C
                if params.n_a(q) > 0
                    dS(layout.a{q}) = (rate(params.type_indices{q}) - a{q}) ./ params.tau_a_matrix{q};
                end
            end

            % The routes. Each route's model advances the route's state (one
            % row per presynaptic neuron), driven by the presynaptic rate,
            % and returns the output factor F and the release drive (the
            % rate, plus the route's spontaneous release rate where it has
            % one); the route's synaptic output is theta = F .* drive. What
            % a route's state is and how it moves is the model's business
            % (src/model/routes; route_model).
            recurrent = zeros(params.n, 1);
            for pre = 1:C
                pre_idx = params.type_indices{pre};
                npre = params.n_per_type(pre);
                pre_rate = rate(pre_idx);
                for post = 1:C
                    R = route{pre, post};
                    model = R.model;
                    P = R.P;
                    [ds, F, drive] = model.rhs(reshape(S(R.idx), npre, P.ns), pre_rate, P);
                    dS(R.idx) = ds;
                    post_idx = params.type_indices{post};
                    recurrent(post_idx) = recurrent(post_idx) + ...
                        params.W(post_idx, pre_idx) * (F .* drive);
                end
            end
            dS(layout.x) = (-x + recurrent + u) ./ params.tau_d_vec;
        end

        function S = release_kick(S, dRc, params)
            %RELEASE_KICK The release noise of one step, applied to the state.
            %
            %   S = SRNNCellTypePairs.release_kick(S, dRc, params)
            %
            % S is the state after a whole deterministic step; dRc (n x 1)
            % is each presynaptic neuron's release-drive increment for that
            % step with its mean taken out, dR - r_s dt (the mean is in the
            % drift: route_model, "RELEASE NOISE"). Every route of a
            % presynaptic type with release noise (params.release_sigma > 0)
            % is kicked by its model: its pools move by the exact solution,
            % and the amount dTheta released along the kick reaches the
            % dendrites as
            %
            %   x_post  <-  x_post + W(post, pre) * dTheta / tau_d
            %
            % (each postsynaptic neuron's own tau_d: params.tau_d_vec)
            %
            % with params.W, the matrix dynamics_fast uses (level_of_chaos,
            % the route scale and the self-feedback in it). All routes read
            % the state before the kick; nothing else moves (SFA, release
            % probability and a calcium trace follow the rate).
            %
            % The integrator calls it after each step through the noise
            % struct's kick handle (build_noise, sde_fixed_step). The
            % realized release of a route is recovered afterwards with its
            % model's `released`, from the state this returns and dRc.
            %
            % (The products with W are made as ONE product of the whole
            % matrix with an n x C array, column q holding what every
            % presynaptic neuron releases onto type q, and not block by
            % block as dynamics_fast does: taking a block out of a sparse
            % matrix costs several times the product, and nothing here
            % has to match another function bit for bit. Measured at
            % n = 500, 2026-11-14: 55 to 110 microseconds a kick, by
            % condition, against 180 to 230.)
            C = params.n_cellTypes;
            x_rows = params.state_layout.x;
            route = SRNNCellTypePairs.active_routes(params);
            dTheta = zeros(params.n, C);
            for pre = find(params.release_sigma > 0)
                pre_idx = params.type_indices{pre};
                npre = params.n_per_type(pre);
                pre_dRc = dRc(pre_idx);
                for post = 1:C
                    R = route{pre, post};
                    [s, dTheta(pre_idx, post)] = ...
                        R.model.kick(reshape(S(R.idx), npre, R.P.ns), pre_dRc, R.P);
                    S(R.idx) = s;
                end
            end
            to_x = params.W * dTheta;         % column q is read on the rows of type q
            for post = 1:C
                rows = x_rows(params.type_indices{post});
                S(rows) = S(rows) + to_x(params.type_indices{post}, post) ./ ...
                    params.tau_d_vec(params.type_indices{post});
            end
        end

        function kicked = released_by_kick(S_after, dRc, params)
            %RELEASED_BY_KICK What each step's release kick released, per route, from the stored states.
            %
            %   kicked = SRNNCellTypePairs.released_by_kick(S_after, dRc, params)
            %
            % S_after  nt x N: the states at the END of nt steps, one row a
            %          step, as the integrator stores them (after the
            %          step's kick).
            % dRc      n x nt: each presynaptic neuron's centered
            %          release-drive increment of those steps, dR - r_s dt
            %          (column c belongs to the step that ended at row c);
            %          or [] when the run has no release noise.
            % kicked   keyed by route as synaptic_output is
            %          (kicked.E.I, ...), npre x nt: the amount dTheta the
            %          kick of each step released on that route, the
            %          quantity release_kick added to the dendrites as
            %          W dTheta / tau_d. Zeros for a presynaptic type
            %          without release noise.
            %
            % NOTHING IS STORED DURING THE RUN FOR THIS: the amount is a
            % function of the state after the kick and the increment (the
            % route model's `released`), so it is recovered here and the
            % model carries no variable for it. It is the zero-mean part
            % of a step's release. The mean part is in the drift: the
            % synaptic output theta = F (r + r_s) of
            % unpack_and_compute_states, per unit time (release_per_step
            % adds the two).
            %
            % See also: release_kick, release_per_step, route_model
            nt = size(S_after, 1);
            route = SRNNCellTypePairs.active_routes(params);
            kicked = struct();
            for pre = 1:params.n_cellTypes
                pre_name = params.cell_type_names{pre};
                pre_idx = params.type_indices{pre};
                npre = params.n_per_type(pre);
                noisy = ~isempty(dRc) && ~isempty(params.release_sigma) ...
                    && params.release_sigma(pre) > 0;
                kicked.(pre_name) = struct();
                for post = 1:params.n_cellTypes
                    post_name = params.cell_type_names{post};
                    if ~noisy
                        kicked.(pre_name).(post_name) = zeros(npre, nt);
                        continue
                    end
                    R = route{pre, post};
                    s = reshape(S_after(:, R.idx)', npre, R.P.ns, nt);
                    kicked.(pre_name).(post_name) = reshape(R.model.released(s, ...
                        reshape(dRc(pre_idx, :), npre, 1, nt), R.P), npre, nt);
                end
            end
        end

        function [release, theta, kicked] = release_per_step(S, dRc, params, dt)
            %RELEASE_PER_STEP The realized release of every route over each step of a stored trajectory.
            %
            %   [release, theta, kicked] = SRNNCellTypePairs.release_per_step(S, dRc, params, dt)
            %
            % S      nt x N: consecutive stored samples, dt apart.
            % dRc    n x (nt - 1): the centered release-drive increments of
            %        the steps between them (column k is the step from row
            %        k to row k + 1), or [] without release noise.
            % All three outputs are keyed by route (.E.I, ...):
            %   theta    npre x nt        the synaptic output of the mean
            %                             dynamics at each sample,
            %                             F (r + r_s), per unit time
            %   kicked   npre x (nt - 1)  what each step's kick released
            %                             (released_by_kick)
            %   release  npre x (nt - 1)  the release over each step: the
            %                             mean part, theta integrated over
            %                             the step by the trapezoid of its
            %                             two samples, plus the kick.
            % Dividing `release` by dt gives a release rate per step whose
            % average over many steps is the mean synaptic output; with
            % release noise off it is the trapezoid average of theta. The
            % stored state at the end of a step is the state after its
            % kick, so theta at a sample is the mean output just after the
            % kick that landed there.
            %
            % See also: released_by_kick, release_kick,
            %           SRNN_ESN_reservoir.filter_release
            [~, ~, ~, ~, theta] = SRNNCellTypePairs.unpack_and_compute_states(S, params);
            kicked = SRNNCellTypePairs.released_by_kick(S(2:end, :), dRc, params);
            release = struct();
            for pre = 1:params.n_cellTypes
                pre_name = params.cell_type_names{pre};
                for post = 1:params.n_cellTypes
                    post_name = params.cell_type_names{post};
                    th = theta.(pre_name).(post_name);
                    release.(pre_name).(post_name) = ...
                        (dt / 2) .* (th(:, 1:end - 1) + th(:, 2:end)) + kicked.(pre_name).(post_name);
                end
            end
        end

        function D = std_route_factor(b, params, pre, post)
            %STD_ROUTE_FACTOR The depression factor of route (pre, post) from its b array.
            %
            %   D = SRNNCellTypePairs.std_route_factor(b, params, pre, post)
            %
            % b is the route's b-block as plot_data.b and
            % unpack_and_compute_states give it: npre x n_b, or
            % npre x n_b x nt, one row per presynaptic neuron of the route.
            % D has the shape of prod(b, 2) (npre x 1, or npre x 1 x nt), and
            % is [] where b is empty (a route without depression).
            %
            % D is what multiplies the rate (and the facilitation, if any)
            % in the route's synaptic output:
            %   product route   prod_m b_m, then the geometric mean if the
            %                   route's combine is 'geomean', then the zero
            %                   floor if std_zero_floor is on
            %   chain route     b1, the releasable pool. NOT b1 b2: the
            %                   reserve acts only through b1.
            % CODE THAT DISPLAYS OR USES A ROUTE'S DEPRESSION CALLS THIS and
            % does not form prod(b, 2) itself, so that it is right for every
            % route model. The arithmetic is the model's: its `depression`
            % handle (route_model), one call for every model.
            %
            % ONE ROW PER PRESYNAPTIC NEURON OF THE ROUTE, all of them and
            % in order, when the route's parameters differ per neuron
            % (std_spread or stf_spread on its presynaptic type): a
            % parameter is then indexed by row (the zero floor's p_min is
            % one), and an array with other rows would be given other
            % neurons' values. That raises
            % SRNNCellTypePairs:RouteFactorRows. Take the factor of the
            % whole route and select rows from the result.
            if isempty(b)
                D = [];
                return;
            end
            route = SRNNCellTypePairs.active_routes(params);
            R = route{pre, post};
            if size(b, 2) ~= R.P.n_b
                error('SRNNCellTypePairs:RouteFactorShape', ...
                    'Route (%d, %d) has %d depression variable(s); b has %d column(s).', ...
                    pre, post, R.P.n_b, size(b, 2));
            end
            SRNNCellTypePairs.check_route_rows(b, R.P, pre, post, 'b');
            D = R.model.depression(b, R.P);
        end

        function check_route_rows(v, P, pre, post, what)
            % A route's array handed to std_route_factor / stf_route_factor
            % must have one row per presynaptic neuron once the route's
            % parameters differ per neuron (see std_route_factor).
            if P.jittered && size(v, 1) ~= P.npre
                error('SRNNCellTypePairs:RouteFactorRows', ...
                    ['Route (%d, %d) has per-neuron parameters (std_spread or stf_spread) and ' ...
                    '%d presynaptic neurons; %s has %d row(s). Pass the whole route''s array, one ' ...
                    'row per presynaptic neuron, and select rows from the result.'], ...
                    pre, post, P.npre, what, size(v, 1));
            end
        end

        function Fg = stf_route_factor(g, params, pre, post)
            %STF_ROUTE_FACTOR The facilitation factor of route (pre, post) from its g array.
            %
            %   Fg = SRNNCellTypePairs.stf_route_factor(g, params, pre, post)
            %
            % g is the route's g-block as plot_data.g and
            % unpack_and_compute_states give it: npre x n_g, or
            % npre x n_g x nt, one row per presynaptic neuron of the route.
            % Fg has the shape of prod(g, 2) (npre x 1, or npre x 1 x nt),
            % and is [] where g is empty (a route without facilitation).
            %
            % Fg is what facilitation multiplies the route's synaptic
            % output by:
            %   output-only route (route_product)   prod_l g_l
            %   release-coupled route (route_pool,  g, the release
            %   stf.model = 'chain')                probability: column 1.
            %                                       NOT g h: the calcium
            %                                       trace h (column 2) acts
            %                                       only through g.
            % CODE THAT DISPLAYS OR USES A ROUTE'S FACILITATION CALLS THIS
            % and does not form prod(g, 2) itself, as std_route_factor is
            % for depression. The arithmetic is the model's: its
            % `facilitation` handle (route_model), one call for every
            % model. As for std_route_factor, g has one row per
            % presynaptic neuron of the route when the route's parameters
            % differ per neuron (SRNNCellTypePairs:RouteFactorRows).
            if isempty(g)
                Fg = [];
                return;
            end
            R = params.route{pre, post};
            if size(g, 2) ~= R.P.n_g
                error('SRNNCellTypePairs:RouteFactorShape', ...
                    'Route (%d, %d) has %d facilitation variable(s); g has %d column(s).', ...
                    pre, post, R.P.n_g, size(g, 2));
            end
            SRNNCellTypePairs.check_route_rows(g, R.P, pre, post, 'g');
            Fg = R.model.facilitation(g, R.P);
        end

        % The next three predate the route models and are kept for callers
        % that name them. Each is a delegation to route_product, where the
        % arithmetic is, and they apply to PRODUCT routes only: the
        % combine, the floor and p_min are that model's. On any other
        % route (a chain) they raise SRNNCellTypePairs:ProductRouteOnly;
        % std_route_factor is the call that serves every route.
        % dynamics_fast, compute_Jacobian_fast, jacobian_times and
        % unpack_and_compute_states do not call them.

        function D_used = apply_std_zero_floor_pair(D, params, pre, post)
            % The zero floor's map of a depression factor D on route
            % (pre, post); D unchanged when the floor is off or the route
            % has no depression.
            route = SRNNCellTypePairs.active_routes(params);
            R = SRNNCellTypePairs.product_route(route, pre, post, 'apply_std_zero_floor_pair');
            D_used = R.model.zero_floor(D, R.P);
        end

        function p_min = std_zero_floor_pmin(params, pre, post)
            % The depression factor of route (pre, post) at the steady state
            % of r = 1, which the zero floor maps to 0: npre x 1, one value
            % per presynaptic neuron; [] on a route without depression.
            R = SRNNCellTypePairs.product_route(params.route, pre, post, 'std_zero_floor_pmin');
            p_min = R.P.p_min;
        end

        function R = product_route(route, pre, post, caller)
            % Entry (pre, post) of a route table, for the three product-only
            % delegations: an error naming std_route_factor on any other
            % model's route.
            R = route{pre, post};
            if ~strcmp(R.P.model, 'product')
                error('SRNNCellTypePairs:ProductRouteOnly', ...
                    ['%s applies to product depression only, and route (%d, %d) carries the ' ...
                    '''%s'' route model (std.model or stf.model = ''chain''). For the depression factor of ' ...
                    'any route use SRNNCellTypePairs.std_route_factor(b, params, pre, post).'], ...
                    caller, pre, post, R.P.model);
            end
        end

        function [D, dD_dP] = combine_std_pair(P_b, params, pre, post)
            %COMBINE_STD_PAIR The depression factor of route (pre, post), before the floor.
            %
            %   [D, dD_dP] = SRNNCellTypePairs.combine_std_pair(P_b, params, pre, post)
            %
            % P_b is prod_m b_m over the route's M components (any shape).
            % 'product' combine: D = P_b, dD_dP = 1. 'geomean'
            % (synapse_config.<pre>.<post>.std.combine): D = P_b^(1/M),
            % dD_dP = D / (M P_b).
            R = SRNNCellTypePairs.product_route(params.route, pre, post, 'combine_std_pair');
            [D, dD_dP] = R.model.combine(P_b, R.P);
        end

        function J = compute_Jacobian_fast(S, params)
            % COMPUTE_JACOBIAN_FAST The sparse Jacobian of dynamics_fast at state S.
            %
            % Rows = which derivative, columns = which state. With phi' the
            % activation's derivative, c_eff the SFA strength per timescale
            % and, per route, the model's linearisation (route_model, linearize:
            % A = d(ds)/ds, B = d(ds)/dr, F the output factor,
            % Fs = dF/ds):
            %   (a, a), (a, x)  the SFA ladder, below
            %   (s, s)  A, per presynaptic neuron
            %   (s, x)  B phi'             on the presynaptic neuron's x
            %   (s, a)  -c_eff B phi'      on each of its SFA variables
            %   (x, s)  W_block diag(rho Fs(:, k)) / tau_d
            %   (x, x)  -1/tau_d  +  W_block diag(F phi') / tau_d
            %   (x, a)  -c_eff W_block diag(F phi') / tau_d
            % where "/ tau_d" divides ROW i by neuron i's own time constant
            % (params.tau_d_vec, n x 1; equal values unless the model has a
            % per-neuron tau_d),
            % because the rate is r = phi(x - c_eff sum_k a_k) and a route's
            % synaptic output is theta = rho F(s), rho the route's release
            % drive: the rate, plus the spontaneous release rate where the
            % presynaptic type has one (d rho / d r = 1). With release
            % noise this is the Jacobian of the MEAN dynamics; the kicks
            % are not in it.
            %
            % ANY CHANGE HERE OR IN dynamics_fast MUST BE MIRRORED IN
            % jacobian_times (see its header).
            C = params.n_cellTypes;
            layout = params.state_layout;
            route = SRNNCellTypePairs.active_routes(params);
            n = params.n;
            x_eff = S(layout.x);
            for q = 1:C
                if params.n_a(q) > 0
                    idx = params.type_indices{q};
                    a = reshape(S(layout.a{q}), params.n_per_type(q), params.n_a(q));
                    x_eff(idx) = x_eff(idx) - params.c_eff(q) .* sum(a, 2);
                end
            end

            rate = params.activation_function(x_eff);
            rate_prime = params.activation_function_derivative(x_eff);
            J = sparse(layout.N, layout.N);
            row_x = layout.x;
            J(row_x, row_x) = spdiags(-ones(n, 1) ./ params.tau_d_vec, 0, n, n);

            for q = 1:C
                idx = params.type_indices{q}; nq = params.n_per_type(q);
                na = params.n_a(q);
                row_a = layout.a{q};

                if na > 0
                    % Per-neuron taus: TI(i, k) = 1 / tau_ik, nq x na, and
                    % TI(:) is timescale-major like row_a. (a_ik, a_ik) is
                    % -1/tau_ik; (a_ik, a_ik') is -c_eff phi'_i / tau_ik for
                    % every k' (the same column block repeated na times);
                    % (a_ik, x_i) is phi'_i / tau_ik.
                    TI = 1 ./ params.tau_a_matrix{q};
                    TI_rp = TI .* rate_prime(idx);
                    diag_block = spdiags(-TI(:), 0, nq * na, nq * na);
                    stack = sparse((1:nq * na)', repmat((1:nq)', na, 1), ...
                        -params.c_eff(q) .* TI_rp(:), nq * na, nq);
                    coupling = kron(sparse(ones(1, na)), stack);
                    J(row_a, row_a) = diag_block + coupling;
                    J(row_a, row_x) = sparse((1:numel(row_a))', ...
                        repmat(idx(:), na, 1), TI_rp(:), numel(row_a), n);
                end
            end

            for pre = 1:C
                pre_idx = params.type_indices{pre};
                npre = params.n_per_type(pre);
                pre_rate = rate(pre_idx);
                pre_rate_prime = rate_prime(pre_idx);
                na = params.n_a(pre);
                row_a = layout.a{pre};
                neuron = (1:npre)';
                for post = 1:C
                    post_idx = params.type_indices{post};
                    % Each x row is divided by its own neuron's tau_d: a
                    % column over the postsynaptic rows of the block.
                    tau_post = params.tau_d_vec(post_idx);
                    R = route{pre, post};
                    model = R.model;
                    P = R.P;
                    ns = P.ns;
                    row_s = R.idx;
                    [A, B, F, Fs, drive] = model.linearize(reshape(S(row_s), npre, ns), pre_rate, P);
                    W_block = params.W(post_idx, pre_idx);

                    if ns > 0
                        % The route's rows are component-major: variable m of
                        % neuron i is entry at(i, m) = (m - 1) npre + i of row_s.
                        at = neuron + npre .* (0:ns - 1);                  % npre x ns
                        n_s = npre * ns;

                        % (s, s): entry (i, m, k) of A at row at(i, m),
                        % column at(i, k).
                        J(row_s, row_s) = sparse(repmat(at, 1, ns), repelem(at, 1, ns), ...
                            reshape(A, npre, ns * ns), n_s, n_s);

                        % (s, x) and (s, a): the rate's part, through phi'.
                        to_x = B .* pre_rate_prime;                      % npre x ns
                        J(row_s, row_x) = sparse(at(:), repmat(pre_idx(:), ns, 1), ...
                            to_x(:), n_s, n);
                        if na > 0
                            stack = sparse(at(:), repmat(neuron, ns, 1), ...
                                -params.c_eff(pre) .* to_x(:), n_s, npre);
                            J(row_s, row_a) = kron(sparse(ones(1, na)), stack);
                        end

                        % (x, s): theta = rho F, so d theta / d s_k = rho dF/ds_k.
                        to_theta = drive .* Fs;                          % npre x ns
                        D = sparse(repmat(neuron, ns, 1), at(:), to_theta(:), npre, n_s);
                        J(row_x(post_idx), row_s) = (W_block * D) ./ tau_post;
                    end

                    % (x, x) and (x, a): d theta / d r = F, through phi'.
                    rate_block = W_block * spdiags(F .* pre_rate_prime, 0, npre, npre);
                    J(row_x(post_idx), row_x(pre_idx)) = ...
                        J(row_x(post_idx), row_x(pre_idx)) + rate_block ./ tau_post;
                    if na > 0
                        replicate = kron(ones(1, na), speye(npre));
                        block = -params.c_eff(pre) .* rate_block;
                        J(row_x(post_idx), row_a) = ...
                            J(row_x(post_idx), row_a) + ...
                            (block * replicate) ./ tau_post;
                    end
                end
            end
        end

        function Z = jacobian_times(S, Y, params)
            % JACOBIAN_TIMES  Z = J(S) * Y without assembling J.
            %
            %   Z = SRNNCellTypePairs.jacobian_times(S, Y, params) returns the
            %   N x K product of the Jacobian at state S with the N x K matrix
            %   Y, by applying each block of compute_Jacobian_fast to the
            %   matching slice of Y. It exists because assembling the sparse
            %   Jacobian costs ~17 ms per call at N = 4000 (indexed assignment
            %   into a sparse matrix) while the product itself costs ~1 ms, and
            %   the top-K Lyapunov propagator (lyapunov_topk) needs one product
            %   per integration stage, never the matrix.
            %
            %   CONTRACT: this must equal compute_Jacobian_fast(S, params) * Y to
            %   round-off. scripts/tests/test_jacobian_times.m enforces it on a
            %   network with every block live (SFA, dual STD, dual STF, both
            %   std_zero_floor settings) and on the paper's presets. ANY CHANGE
            %   TO compute_Jacobian_fast OR dynamics_fast MUST BE MIRRORED HERE
            %   and that test rerun; the finite-difference check in
            %   test_SRNNCellTypePairs verifies the assembled Jacobian, and this
            %   routine inherits that verification only through the equality.
            %
            %   WHAT IS MIRRORED, AND WHAT CANNOT DRIFT. The two functions read
            %   a route through the same call, model.linearize(s, r, P)
            %   (src/model/routes; route_model), which returns A = d(ds)/ds,
            %   B = d(ds)/dr, the output factor F and Fs = dF/ds. A
            %   route model's equations are therefore linearised in ONE place,
            %   and a new model changes neither function. What each function
            %   writes for itself, and what the test above compares, is how
            %   those pieces and the SFA ladder enter the blocks.
            %
            %   Block structure (rows = which derivative, cols = which state),
            %   with Ye = Yx(idx) - c_eff * sum_k Ya_k the perturbation of the
            %   effective input x_eff, phi' the activation derivative and
            %   dr = phi' .* Ye the perturbation of the rate:
            %     a_k rows  : tau_inv(k) * (-Ya_k + dr)
            %     s   rows  : A * Ys + B .* dr_pre       (per neuron of the route)
            %     x   rows  : (-Yx + sum over routes W_block * dtheta) / tau_d
            %                 (row i by neuron i's own tau_d, params.tau_d_vec)
            %   where Ys is the route's slice of Y and
            %     dtheta = F .* dr_pre + rho .* (Fs * Ys)
            %   is the perturbation of the route's synaptic output
            %   theta = rho F(s), rho the route's release drive (the rate,
            %   plus the spontaneous release rate where there is one).
            %
            % See also: compute_Jacobian_fast, dynamics_fast, lyapunov_topk,
            %           route_model, test_jacobian_times
            C = params.n_cellTypes;
            layout = params.state_layout;
            route = SRNNCellTypePairs.active_routes(params);
            K = size(Y, 2);
            x_eff = S(layout.x);
            Yx = Y(layout.x, :);

            Ya = cell(1, C);          % nq x na x K slices of Y
            Ye = cell(1, C);          % perturbation of x_eff, nq x K
            for q = 1:C
                idx = params.type_indices{q}; nq = params.n_per_type(q);
                na = params.n_a(q);
                if na > 0
                    a = reshape(S(layout.a{q}), nq, na);
                    Ya{q} = reshape(Y(layout.a{q}, :), nq, na, K);
                    x_eff(idx) = x_eff(idx) - params.c_eff(q) .* sum(a, 2);
                    Ye{q} = Yx(idx, :) - params.c_eff(q) .* reshape(sum(Ya{q}, 2), nq, K);
                else
                    Ye{q} = Yx(idx, :);
                end
            end

            rate = params.activation_function(x_eff);
            rate_prime = params.activation_function_derivative(x_eff);
            Z = zeros(layout.N, K);

            % a rows: da_k/dt = (r - a_k) / tau_k
            for q = 1:C
                na = params.n_a(q);
                if na == 0; continue; end
                idx = params.type_indices{q}; nq = params.n_per_type(q);
                dr = rate_prime(idx) .* Ye{q};                       % nq x K
                Za = -Ya{q} + reshape(dr, nq, 1, K);                 % nq x na x K
                Za = Za .* (1 ./ params.tau_a_matrix{q});            % per-neuron taus, nq x na
                % (multiply by the reciprocal, as the assembled Jacobian does)
                Z(layout.a{q}, :) = reshape(Za, nq * na, K);
            end

            % The routes' rows and the x rows
            Z(layout.x, :) = -Yx ./ params.tau_d_vec;
            for pre = 1:C
                pre_idx = params.type_indices{pre};
                npre = params.n_per_type(pre);
                pre_rate = rate(pre_idx);
                dr_pre = rate_prime(pre_idx) .* Ye{pre};             % npre x K
                dr_pre3 = reshape(dr_pre, npre, 1, K);
                for post = 1:C
                    post_idx = params.type_indices{post};
                    R = route{pre, post};
                    model = R.model;
                    P = R.P;
                    ns = P.ns;
                    [A, B, F, Fs, drive] = model.linearize(reshape(S(R.idx), npre, ns), pre_rate, P);

                    dtheta = F .* dr_pre;                          % npre x K
                    if ns > 0
                        Ys = reshape(Y(R.idx, :), npre, ns, K);
                        % Zs(i, m, :) = sum_k A(i, m, k) Ys(i, k, :) + B(i, m) dr(i, :).
                        % Where the model states that A is diagonal, only
                        % the diagonal is applied: the same sum without its
                        % zero terms (ns products per neuron, not ns^2).
                        if R.A_is_diagonal
                            Zs = A(:, 1:ns + 1:ns * ns) .* Ys;
                        else
                            Zs = reshape(sum(A .* reshape(Ys, npre, 1, ns, K), 3), npre, ns, K);
                        end
                        Zs = Zs + B .* dr_pre3;
                        Z(R.idx, :) = reshape(Zs, npre * ns, K);
                        dtheta = dtheta + drive .* reshape(sum(Fs .* Ys, 2), npre, K);
                    end
                    Z(layout.x(post_idx), :) = Z(layout.x(post_idx), :) + ...
                        (params.W(post_idx, pre_idx) * dtheta) ./ params.tau_d_vec(post_idx);
                end
            end
        end

        function names = lya_summary_fields()
            % LYA_SUMMARY_FIELDS The scalar fields lya_summary returns, in order.
            % ParamSpaceAnalysis2 copies these into every job result and fills
            % them with NaN for a failed job, so the list lives here once.
            names = {'LLE', 'lambda_2', 'lambda_gap', 'n_positive', 'h_KS_bits', ...
                'D_KY', 'D_KY_resolved', 'K_used', 'retries', 'n_positive_at_K', ...
                'cond_max', 'orth_defect_max', 'lambda_1_drift', ...
                'frac_local_positive', 'p95_finite_0p2s', 'mean_positive_excursion_s', ...
                'lead_frac_x', 'lead_frac_sfa', 'lead_frac_std', 'lead_frac_stf'};
        end

        function T = transient_divergence(local, dt, window_s)
            % TRANSIENT_DIVERGENCE Summaries of a local Lyapunov-rate series.
            %
            %   T = transient_divergence(local, dt, window_s)
            %
            % local     column of per-segment rates (1/s), one per dt seconds
            % dt        the segment length (lya_dt)
            % window_s  the finite-time window for p95_finite (0.2 s in use)
            %
            % Returns frac_positive (share of segments with rate > 0), p95_finite
            % (95th percentile of the finite-time exponent over every
            % window_s-long run of consecutive segments -- a sliding mean of
            % round(window_s/dt) segments; NaN if the series is shorter than one
            % window) and mean_excursion_s (mean duration of runs of consecutive
            % positive segments, in seconds; NaN if there are none). These are
            % the "transient divergence" measures: how often and how strongly
            % an asymptotically stable trajectory expands for a while.
            local = local(:);
            T = struct('frac_positive', NaN, 'p95_finite', NaN, 'mean_excursion_s', NaN, ...
                'n_segments', numel(local), 'window_segments', max(1, round(window_s / dt)));
            if isempty(local); return; end
            pos = local > 0;
            T.frac_positive = mean(pos);
            w = T.window_segments;
            if numel(local) >= w
                fin = movmean(local, w, 'Endpoints', 'discard');
                T.p95_finite = prctile(fin, 95);
            end
            d = diff([0; pos; 0]);
            starts = find(d == 1); ends = find(d == -1);
            if ~isempty(starts)
                T.mean_excursion_s = mean(ends - starts) * dt;
            end
        end

        function B = leading_vector_blocks(q, layout)
            % LEADING_VECTOR_BLOCKS Norm^2 fractions of a tangent vector by block.
            %   B = leading_vector_blocks(q, params.state_layout) returns
            %   B.x, B.sfa, B.std, B.stf (summing to 1) for the dendritic, SFA
            %   (all a), STD (all b) and STF (all g) coordinates of q. The
            %   g-block of a release-coupled route holds its calcium trace h
            %   beside g, so h counts as STF.
            q = q(:); tot = sum(q .^ 2);
            ia = [layout.a{:}]; ib = [layout.b{:}]; ig = [layout.g{:}];
            B = struct('x', sum(q(layout.x) .^ 2) / tot, 'sfa', sum(q(ia) .^ 2) / tot, ...
                'std', sum(q(ib) .^ 2) / tot, 'stf', sum(q(ig) .^ 2) / tot);
        end

        function tf = routes_identical(params)
            %ROUTES_IDENTICAL True when every route carries the same synaptic dynamics.
            %
            %   tf = SRNNCellTypePairs.routes_identical(params)
            %
            % Compares STD (n_b, tau_rec, tau_rel), STF (n_g, tau_dec, tau_fac,
            % G), the route model's signature (which model, and what only it
            % has: a chain's n2), the per-neuron spread of the route's
            % presynaptic type (std_spread, stf_spread, for the mechanisms
            % the route has) and the route scale of every route against route (1, 1), across
            % ALL presynaptic types -- the same fields SRNN_ESN_reservoir.
            % route_signature compares, but as a logical rather than an error
            % and globally rather than per presynaptic type. When true, every
            % neuron has ONE synaptic output (route 1 of its type is the same
            % array as every other route), which is what lets a time-series
            % figure draw one trace per neuron. Routes with no STD and no STF
            % are identical to each other. Written for fig_example_timeseries.
            C = params.n_cellTypes;
            ref = SRNNCellTypePairs.route_fields(params, 1, 1);
            tf = true;
            for pre = 1:C
                for post = 1:C
                    if ~isequal(ref, SRNNCellTypePairs.route_fields(params, pre, post))
                        tf = false;
                        return;
                    end
                end
            end
        end

        function sig = route_fields(params, pre, post)
            % The comparable data of one route (see routes_identical).
            sig = struct('n_b', params.n_b_pairs(pre, post), 'n_g', params.n_g_pairs(pre, post), ...
                'tau_rec', [], 'tau_rel', [], 'tau_dec', [], 'tau_fac', [], 'G', [], ...
                'std_geomean', isfield(params, 'std_geomean') && params.std_geomean(pre, post));
            if isfield(params, 'route_scale')
                sig.scale = params.route_scale(pre, post);
            else
                sig.scale = 1;
            end
            if sig.n_b > 0
                sig.tau_rec = params.tau_b_rec{pre, post}(:)';
                sig.tau_rel = params.tau_b_rel{pre, post}(:)';
            end
            if sig.n_g > 0
                sig.tau_dec = params.tau_g_dec{pre, post}(:)';
                sig.tau_fac = params.tau_g_fac{pre, post}(:)';
                sig.G       = params.G{pre, post}(:)';
            end
            % The route model's own statement of what dynamics the route
            % carries (route_model: P.signature). The fields above cannot
            % tell a chain route from a two-component product route with
            % the same time constants, nor two chains with different n2.
            if isfield(params, 'route')
                sig.signature = params.route{pre, post}.P.signature;
            end
            % The per-neuron spread of the route's PRESYNAPTIC type, of each
            % mechanism the route has (0 where it has none, or no spread).
            % Two routes of one presynaptic type with the same
            % configuration read the same draws with the same spread, so
            % they stay identical neuron by neuron; routes of types with
            % different spreads do not carry the same dynamics.
            sig.std_spread = 0;
            sig.stf_spread = 0;
            if sig.n_b > 0 && isfield(params, 'std_spread') && ~isempty(params.std_spread)
                sig.std_spread = params.std_spread(pre);
            end
            if sig.n_g > 0 && isfield(params, 'stf_spread') && ~isempty(params.stf_spread)
                sig.stf_spread = params.stf_spread(pre);
            end
            % The release noise of the route's PRESYNAPTIC type (0 where
            % it has none): the leak is part of the route's dynamics and
            % the increments are per presynaptic neuron, shared by its
            % routes, so two routes of one type stay identical and routes
            % of types that release differently do not carry the same
            % dynamics.
            sig.release_rate = 0;
            sig.release_sigma = 0;
            if isfield(params, 'release_rate') && ~isempty(params.release_rate)
                sig.release_rate = params.release_rate(pre);
            end
            if isfield(params, 'release_sigma') && ~isempty(params.release_sigma)
                sig.release_sigma = params.release_sigma(pre);
            end
        end

        function J = finite_difference_jacobian(S, params, h)
            %FINITE_DIFFERENCE_JACOBIAN Central-difference Jacobian of dynamics_fast.
            %
            %   J = SRNNCellTypePairs.finite_difference_jacobian(S, params, h)
            %
            % Dense N x N, column k = (f(S + h e_k) - f(S - h e_k)) / 2h at t = 0.
            % The reference compute_Jacobian_fast is checked against, in
            % test_SRNNCellTypePairs and in run_numerics_verification's check J.
            % params needs u_interpolant, as dynamics_fast does. O(N) RHS calls:
            % use it on small networks only.
            N = numel(S);
            J = zeros(N, N);
            for k = 1:N
                plus = S; minus = S;
                plus(k) = plus(k) + h;
                minus(k) = minus(k) - h;
                J(:, k) = (SRNNCellTypePairs.dynamics_fast(0, plus, params) - ...
                    SRNNCellTypePairs.dynamics_fast(0, minus, params)) / (2 * h);
            end
        end

        function [G, info] = transient_gain(S_out, t_out, i0, params, horizon_s, opts)
            % TRANSIENT_GAIN The x-in / x-out transient gain of the tangent flow.
            %
            %   [G, info] = SRNNCellTypePairs.transient_gain(S_out, t_out, i0, params, horizon_s, opts)
            %
            % Propagates the n dendritic unit vectors through the variational
            % equation from the stored state S_out(i0, :) for horizon_s seconds
            % and reads, every opts.report_dt, the n x n block Y_x(t) = P_x Phi(t)
            % P_x' of the propagator: a unit perturbation of the dendritic
            % states only, measured on the dendritic states only, so the
            % measure is invariant to how a, b, g are scaled and needs no
            % stability assumption. Three VARIANTS of Phi (opts.variant):
            %   'frozen_x'    Phi = expm(J_xx t): the dendritic block of the
            %                 Jacobian fixed at the sample -- the conventional
            %                 rate-network picture with adaptation FROZEN
            %   'frozen_full' Phi = expm(J t): the full Jacobian fixed at the
            %                 sample -- adaptation's feedback, no drift
            %   'active'      Phi from J(S(t)) along the stored trajectory:
            %                 what a tangent perturbation actually does
            % frozen_x vs frozen_full isolates adaptation's dynamic negative
            % feedback; frozen_full vs active isolates nonstationarity.
            %
            % Heun on the fs grid, exactly lyapunov_topk's step, with the
            % matrix-free jacobian_times for the two full-state variants and
            % the dense J_xx for frozen_x. NO re-orthonormalisation: the
            % propagator itself is wanted (a few seconds at G <= 1e4 is far from
            % overflow). Per report time, from the SAME block Y_x:
            %   G.worst   sigma_max(Y_x): the worst case over directions
            %   G.noise   ||Y_x||_F / sqrt(n): the mean-square gain of an
            %             isotropic perturbation (what the additive noise sees)
            %   G.dir.<name>  ||Y_x v|| for each unit n-vector in opts.directions
            %             (e.g. the E/I difference mode, the E/I sum mode, the
            %             leading Lyapunov direction)
            % and at the PEAK of G.worst the optimal input direction
            % info.v_opt (top right singular vector; sign arbitrary) with
            % info.frac_E (its norm^2 on type 1), info.participation
            % (1 / sum v^4) and info.cos_opt.<name> = |v_opt' v| per direction.
            %
            % INPUTS  S_out nt x N, t_out nt x 1 on the fs grid; i0 the sample
            % index; params from get_params (needs state_layout, W, ...);
            % horizon_s; opts (all optional): variant (default 'active'),
            % report_dt (0.02), directions (struct of n x 1 unit vectors),
            % Jxx (a precomputed dense J_xx for frozen_x).
            % OUTPUT  G.t (report grid, starts at 0), G.worst, G.noise, G.dir,
            % info.G_max, info.t_peak, info.v_opt, info.frac_E,
            % info.participation, info.cos_opt, info.variant, info.seconds.
            %
            % See also: leading_direction_at, lyapunov_topk, jacobian_times,
            %           run_transient_gain, test_transient_gain
            t_wall = tic;
            if nargin < 6; opts = struct(); end
            variant = 'active'; report_dt = 0.02; dirs = struct();
            if isfield(opts, 'variant') && ~isempty(opts.variant);       variant   = opts.variant;    end
            if isfield(opts, 'report_dt') && ~isempty(opts.report_dt);   report_dt = opts.report_dt;  end
            if isfield(opts, 'directions') && ~isempty(opts.directions); dirs      = opts.directions; end
            layout = params.state_layout;
            n  = params.n;
            ix = layout.x;
            nt = size(S_out, 1);
            dt = t_out(2) - t_out(1);
            n_steps = round(horizon_s / dt);
            rep     = max(1, round(report_dt / dt));
            if ~ismember(variant, {'frozen_x', 'frozen_full', 'active'})
                error('SRNNCellTypePairs:BadVariant', ...
                    'opts.variant must be frozen_x, frozen_full or active; got %s.', variant);
            end
            if i0 < 1 || i0 > nt
                error('SRNNCellTypePairs:BadSampleIndex', 'i0 = %d outside 1..%d.', i0, nt);
            end
            if strcmp(variant, 'active') && i0 + n_steps > nt
                error('SRNNCellTypePairs:HorizonExceedsTrajectory', ...
                    'Sample %d + %d steps runs past the stored trajectory (%d rows).', i0, n_steps, nt);
            end
            dnames = fieldnames(dirs);
            for d = 1:numel(dnames)
                v = dirs.(dnames{d});
                if numel(v) ~= n
                    error('SRNNCellTypePairs:BadDirection', ...
                        'opts.directions.%s has %d elements; n = %d.', dnames{d}, numel(v), n);
                end
                dirs.(dnames{d}) = v(:) / norm(v);
            end

            % The propagated object and its step, per variant.
            frozen_x = strcmp(variant, 'frozen_x');
            if frozen_x
                if isfield(opts, 'Jxx') && ~isempty(opts.Jxx)
                    Jxx = opts.Jxx;
                else
                    J = SRNNCellTypePairs.compute_Jacobian_fast(S_out(i0, :)', params);
                    Jxx = full(J(ix, ix));
                end
                Y = eye(n);
                jt = @(~, Yk) Jxx * Yk;
                state_at = @(~) [];
            else
                Y = zeros(layout.N, n);
                Y(ix, :) = eye(n);
                jt = @(S, Yk) SRNNCellTypePairs.jacobian_times(S, Yk, params);
                if strcmp(variant, 'active')
                    state_at = @(i) S_out(i, :)';
                else
                    S_fixed = S_out(i0, :)';
                    state_at = @(~) S_fixed;
                end
            end

            n_rep = floor(n_steps / rep) + 1;
            G = struct('t', zeros(n_rep, 1), 'worst', zeros(n_rep, 1), 'noise', zeros(n_rep, 1), ...
                'dir', struct());
            for d = 1:numel(dnames); G.dir.(dnames{d}) = zeros(n_rep, 1); end
            G_max = -Inf; i_peak = 1; Yx_peak = [];
            k_rep = 0;
            for k = 0:n_steps
                if mod(k, rep) == 0
                    k_rep = k_rep + 1;
                    if frozen_x; Yx = Y; else; Yx = Y(ix, :); end
                    s = svd(Yx);
                    if ~isfinite(s(1))
                        error('SRNNCellTypePairs:TransientGainDiverged', ...
                            'Propagator not finite at t = %g (variant %s).', k * dt, variant);
                    end
                    G.t(k_rep)     = k * dt;
                    G.worst(k_rep) = s(1);
                    G.noise(k_rep) = norm(s) / sqrt(n);
                    for d = 1:numel(dnames)
                        G.dir.(dnames{d})(k_rep) = norm(Yx * dirs.(dnames{d}));
                    end
                    if s(1) > G_max
                        G_max = s(1); i_peak = k_rep; Yx_peak = Yx;
                    end
                end
                if k == n_steps; break; end
                h  = dt;
                S0 = state_at(i0 + k);
                S1 = state_at(i0 + k + 1);
                F0 = jt(S0, Y);
                Yp = Y + h * F0;
                Y  = Y + (h / 2) * (F0 + jt(S1, Yp));
            end

            [~, ~, V] = svd(Yx_peak);
            v_opt = V(:, 1);
            if sum(v_opt) < 0; v_opt = -v_opt; end   % a fixed sign convention, nothing more
            info = struct('variant', variant, 'G_max', G_max, 't_peak', G.t(i_peak), ...
                'i_peak', i_peak, 'v_opt', v_opt, 'participation', 1 / sum(v_opt .^ 4), ...
                'frac_E', sum(v_opt(params.type_indices{1}) .^ 2), 'cos_opt', struct(), ...
                'horizon_s', n_steps * dt, 'dt', dt, 'report_dt', rep * dt, 'seconds', toc(t_wall));
            for d = 1:numel(dnames)
                info.cos_opt.(dnames{d}) = abs(v_opt' * dirs.(dnames{d}));
            end
        end

        function [v_x, v_full] = leading_direction_at(S_out, t_out, i0, params, warmup_s, seed)
            % LEADING_DIRECTION_AT The leading tangent direction at a stored state.
            %
            %   [v_x, v_full] = SRNNCellTypePairs.leading_direction_at(S_out, t_out, i0, params, warmup_s)
            %
            % Propagates one random N-vector (seeded twister, default seed 0,
            % RNG state restored) through the variational equation from
            % warmup_s before sample i0 up to i0, renormalising every 0.05 s --
            % the K = 1 case of lyapunov_topk's propagator, so it converges to
            % the same direction Q_final(:, 1) does. Returns the x part,
            % normalised to a unit n-vector (v_x), and the full unit N-vector
            % (v_full, for leading_vector_blocks). A warm-up reaching before
            % the start of the trajectory is clamped with a warning.
            %
            % See also: transient_gain, lyapunov_topk, leading_vector_blocks
            if nargin < 6 || isempty(seed); seed = 0; end
            layout = params.state_layout;
            dt = t_out(2) - t_out(1);
            n_back = round(warmup_s / dt);
            i_start = i0 - n_back;
            if i_start < 1
                warning('SRNNCellTypePairs:LeadingDirectionWarmupClamped', ...
                    'Warm-up of %g s reaches before the trajectory; using %g s.', warmup_s, (i0 - 1) * dt);
                i_start = 1;
            end
            stream_state = rng;
            rng(seed, 'twister');
            v = randn(layout.N, 1);
            rng(stream_state);
            v = v / norm(v);
            every = max(1, round(0.05 / dt));
            jt = @(S, Yk) SRNNCellTypePairs.jacobian_times(S, Yk, params);
            for i = i_start:i0 - 1
                F0 = jt(S_out(i, :)', v);
                vp = v + dt * F0;
                v  = v + (dt / 2) * (F0 + jt(S_out(i + 1, :)', vp));
                if mod(i - i_start + 1, every) == 0; v = v / norm(v); end
            end
            v_full = v / norm(v);
            v_x = v_full(layout.x);
            v_x = v_x / norm(v_x);
        end

        function P = projected_jacobian(S_out, t_out, fs, sample_idx, K, params, opts)
            % PROJECTED_JACOBIAN The Jacobian projected on the top-K Lyapunov subspace at stored states.
            %
            %   P = SRNNCellTypePairs.projected_jacobian(S_out, t_out, fs, sample_idx, K, params)
            %   P = SRNNCellTypePairs.projected_jacobian(..., opts)
            %
            % A top-K Lyapunov pass (lyapunov_topk, matrix-free through
            % jacobian_times, on this class's segment grid) over the stored
            % trajectory, returning at each requested row of S_out the
            % K x K matrix H = Q' J Q for the orthonormal basis Q of the
            % tracked subspace. The diagonal of H is the instantaneous local
            % Lyapunov rates, the trace of its leading k x k block the sum
            % of the top-k local rates, and its eigenvalues (the Ritz values
            % of the Jacobian on that subspace) are complex: they carry
            % rotation as well as growth. Columns are in the Gram-Schmidt
            % order of the basis, so H(1:k, 1:k, s) belongs to the top-k
            % subspace for every k <= K. It is a pass of its own: nothing
            % of the model's lya_results is read or changed.
            %
            % INPUTS  S_out nt x N and t_out nt x 1 on the fs grid;
            % sample_idx, distinct rows of S_out; K (capped at N); params
            % from get_params. opts, all optional:
            %   warmup_s     seconds of alignment before the first sample
            %                (default: all the trajectory before it)
            %   lya_dt       re-orthonormalization interval (default 0.05 s)
            %   seed         of the initial basis (default 0)
            %   state_scale  N x 1 positive scales d of the state variables
            %                (default [], the plain Euclidean norm). The
            %                tangent space is then measured in units of d:
            %                the pass runs on J_s = D^-1 J D, D = diag(d),
            %                which has the Jacobian's eigenvalues and, in
            %                the long run, its Lyapunov exponents, but a
            %                different orthonormal basis and so different
            %                Ritz values. See state_type_scales.
            %
            % OUTPUT struct P
            %   H            K x K x n_s (NaN where valid is false)
            %   JQ_gram      K x K x n_s, (J Q)' (J Q): with H it gives the
            %                Ritz residuals (ritz_diagnostics), which say
            %                whether a Ritz value is near an eigenvalue of J
            %   valid        n_s x 1: the state lies in the propagated range
            %   sample_idx, t, K, N
            %   x_fraction   n_s x K: share of each basis vector's squared
            %                norm in the dendritic coordinates (in the scaled
            %                coordinates when state_scale is given)
            %   block_fractions  n_s x 4: the subspace's share in x, SFA,
            %                STD and STF coordinates (leading_vector_blocks
            %                averaged over the K vectors); sums to 1
            %   LE_spectrum  the pass's K exponents over [first sample, end
            %                of the trajectory], sorted descending
            %   n_positive, cond_max, warmup_s, interval, lya_dt, seed,
            %   scaled (logical), seconds
            %
            % See also: lyapunov_topk, state_type_scales, jacobian_times,
            %           leading_vector_blocks, run_eig_heatmap
            if nargin < 7; opts = struct(); end
            layout = params.state_layout;
            N = layout.N;
            K = min(K, N);
            sample_idx = sample_idx(:);
            t_first = t_out(min(sample_idx));
            lya_dt = 0.05;
            if isfield(opts, 'lya_dt') && ~isempty(opts.lya_dt); lya_dt = opts.lya_dt; end
            seed = 0;
            if isfield(opts, 'seed') && ~isempty(opts.seed); seed = opts.seed; end
            % The window: from the first sample to the end of the trajectory
            % (one segment earlier when the first sample is the last row).
            interval = [min(t_first, t_out(end) - lya_dt), t_out(end)];
            acc_start = max(0, interval(1));
            warmup_s = acc_start - t_out(1);
            if isfield(opts, 'warmup_s') && ~isempty(opts.warmup_s)
                warmup_s = min(opts.warmup_s, warmup_s);
            end
            scaled = isfield(opts, 'state_scale') && ~isempty(opts.state_scale);
            if scaled
                d = opts.state_scale(:);
                if numel(d) ~= N || any(~isfinite(d)) || any(d <= 0)
                    error('SRNNCellTypePairs:BadStateScale', ...
                        'opts.state_scale must hold %d finite positive scales.', N);
                end
                jt = @(S, Y, p) SRNNCellTypePairs.jacobian_times(S, d .* Y, p) ./ d;
            else
                jt = @(S, Y, p) SRNNCellTypePairs.jacobian_times(S, Y, p);
            end
            topk_opts = struct('seed', seed, 'err_id_prefix', 'SRNNCellTypePairs', ...
                'grid_fn', @SRNNCellTypePairs.lyapunov_sample_grid, 'jac_times', jt, ...
                'H_idx', sample_idx, 'H_return_Q', true);
            r = lyapunov_topk(S_out, t_out, fs, lya_dt, interval, warmup_s, K, ...
                @(S, p) SRNNCellTypePairs.compute_Jacobian_fast(S, p), params, topk_opts);

            n_s = numel(sample_idx);
            x_fraction = nan(n_s, K);
            block_fractions = nan(n_s, 4);
            for s = 1:n_s
                if ~r.H_valid(s); continue; end
                acc = zeros(1, 4);
                for j = 1:K
                    B = SRNNCellTypePairs.leading_vector_blocks(r.Q_t(:, j, s), layout);
                    x_fraction(s, j) = B.x;
                    acc = acc + [B.x, B.sfa, B.std, B.stf];
                end
                block_fractions(s, :) = acc / K;
            end
            P = struct('H', r.H_t, 'JQ_gram', r.H_gram_t, 'valid', r.H_valid, 'sample_idx', sample_idx, ...
                't', r.H_time, 'K', K, 'N', N, 'x_fraction', x_fraction, ...
                'block_fractions', block_fractions, 'LE_spectrum', r.LE_spectrum, ...
                'n_positive', r.n_positive, 'cond_max', r.cond_max, 'warmup_s', warmup_s, ...
                'interval', interval, 'lya_dt', lya_dt, 'seed', seed, 'scaled', scaled, ...
                'seconds', r.seconds);
        end

        function d = frozen_gain(S, params)
            % FROZEN_GAIN The gain each neuron's column of W carries in the dendritic block of the Jacobian.
            %
            %   d = SRNNCellTypePairs.frozen_gain(S, params)      n x 1
            %
            % With the adaptation and synaptic states held at S, the
            % dendritic block of the Jacobian is (-I + W G) / tau_d, where
            % column j of W is multiplied by the slope of neuron j's
            % nonlinearity times the output factor F of its route (for a
            % chain route the releasable pool b1; 1 without depression;
            % facilitation included where a route has it), as
            % compute_Jacobian_fast and jacobian_times apply it (the route
            % model's linearize). A neuron has one route per postsynaptic
            % type, whose factors can differ, so one number per neuron is
            % the root mean square over its outgoing routes weighted by the
            % share of neurons in each postsynaptic type:
            %   d_j^2 = phi'_j^2 * sum_post (n_post / n) F_{j, pre(j) -> post}^2 ,
            % which is the route's own factor when a type's routes are
            % identical, and otherwise the gain that gives the same summed
            % variance of column j. The random-matrix radius of W G is then
            % the bulk radius of W times rms(d) (for weights of one
            % variance; fig_eig_real_histogram).
            %
            % See also: jacobian_times, compute_Jacobian_fast, fig_eig_real_histogram
            C = params.n_cellTypes;
            layout = params.state_layout;
            route = SRNNCellTypePairs.active_routes(params);
            x_eff = S(layout.x);
            for q = 1:C
                if params.n_a(q) > 0
                    idx = params.type_indices{q};
                    a = reshape(S(layout.a{q}), params.n_per_type(q), params.n_a(q));
                    x_eff(idx) = x_eff(idx) - params.c_eff(q) .* sum(a, 2);
                end
            end
            rate = params.activation_function(x_eff);
            slope = params.activation_function_derivative(x_eff);
            d2 = zeros(params.n, 1);
            for pre = 1:C
                pre_idx = params.type_indices{pre};
                npre = params.n_per_type(pre);
                for post = 1:C
                    R = route{pre, post};
                    [~, ~, F] = R.model.linearize(reshape(S(R.idx), npre, R.P.ns), rate(pre_idx), R.P);
                    d2(pre_idx) = d2(pre_idx) + (params.n_per_type(post) / params.n) .* (F(:) .* ones(npre, 1)) .^ 2;
                end
            end
            d = abs(slope(:)) .* sqrt(d2);
        end

        function S = state_type_scales(S_out, rows, params)
            % STATE_TYPE_SCALES One scale per KIND of state variable: its standard deviation.
            %
            %   S = SRNNCellTypePairs.state_type_scales(S_out, rows, params)
            %
            % The state holds dendritic potentials, adaptation variables and
            % synaptic variables, and the Euclidean norm treats one unit of
            % each as the same size. This returns, for each kind, the
            % POOLED standard deviation of its variables over the given rows
            % of S_out: the root mean, over the variables of the kind, of
            % each variable's variance in time. Differences between neurons'
            % means do not count, so a unit perturbation in the scaled
            % coordinates is one typical fluctuation in time of that kind of
            % variable (projected_jacobian's opts.state_scale). A KIND is
            % x; each SFA rung k (a1, a2, ...), pooled over cell types; each
            % depression state m of a route (b1, b2, ...) and each
            % facilitation state (g1, ...), pooled over routes. One scale
            % per variable would fail: a silent neuron's variables do not
            % fluctuate. A kind that does not fluctuate at all over the rows
            % (a network at rest) gets scale 1 and is named in S.constant.
            %
            % OUTPUT S.d (N x 1, the scale of every state variable),
            % S.kinds (names), S.sd (their scales, same order), S.constant
            % (names of kinds without fluctuation).
            %
            % See also: projected_jacobian, make_state_layout
            layout = params.state_layout;
            npt = params.n_per_type;
            C = params.n_cellTypes;
            groups = struct('name', {'x'}, 'idx', {layout.x(:)'});
            groups = add_blocks(groups, 'a', layout.a(:)', reshape(npt, 1, []));
            pre_of = repmat((1:C)', 1, C);            % layout.b{pre, post}: rows are the presynaptic type
            groups = add_blocks(groups, 'b', layout.b(:)', reshape(npt(pre_of(:)), 1, []));
            groups = add_blocks(groups, 'g', layout.g(:)', reshape(npt(pre_of(:)), 1, []));
            d = ones(layout.N, 1);
            sd = zeros(1, numel(groups));
            constant = {};
            for k = 1:numel(groups)
                v = S_out(rows, groups(k).idx);
                sd(k) = sqrt(mean(var(v, 0, 1)));
                if ~(sd(k) > 1e-12 * max(abs(v), [], 'all'))     % round-off of a constant is not a fluctuation
                    constant{end + 1} = groups(k).name; %#ok<AGROW>
                    sd(k) = 1;
                end
                d(groups(k).idx) = sd(k);
            end
            S = struct('d', d, 'kinds', {{groups.name}}, 'sd', sd, 'constant', {constant});

            function groups = add_blocks(groups, letter, blocks, counts)
                % Each block is count x n_states, stored column-major: state m
                % of the block is its m-th run of `count` indices.
                n_states = cellfun(@numel, blocks) ./ max(counts, 1);
                for m = 1:max([n_states, 0])
                    idx = [];
                    for b = 1:numel(blocks)
                        if n_states(b) >= m
                            idx = [idx, blocks{b}((m - 1) * counts(b) + (1:counts(b)))]; %#ok<AGROW>
                        end
                    end
                    groups(end + 1) = struct('name', sprintf('%s%d', letter, m), 'idx', idx); %#ok<AGROW>
                end
            end
        end

        function E = excursion_samples(r, tl, min_pos, min_quiet)
            % EXCURSION_SAMPLES Onset and quiet times of a local Lyapunov-rate series.
            %
            %   E = SRNNCellTypePairs.excursion_samples(local_rate, t_lya, min_pos, min_quiet)
            %
            % An ONSET is the start of a run of at least min_pos consecutive
            % positive segments that is preceded by at least min_pos negative
            % segments; a QUIET time is the midpoint of a run of at least
            % min_quiet consecutive negative segments. Returns E.onset_t /
            % E.onset_idx and E.quiet_t / E.quiet_idx (columns, possibly
            % empty), plus E.n_onset, E.n_quiet. Sampling rule for the
            % intermittency question in run_transient_gain: is the transient
            % gain larger, and its optimal direction closer to the leading
            % Lyapunov direction, at the network's own excursions than in
            % its quiet stretches?
            %
            % See also: transient_divergence, run_transient_gain
            r = r(:); tl = tl(:);
            pos = r > 0;
            d = diff([0; pos; 0]);
            starts = find(d == 1); ends = find(d == -1) - 1;    % positive runs [starts, ends]
            onset = zeros(0, 1);
            for k = 1:numel(starts)
                len = ends(k) - starts(k) + 1;
                if len < min_pos; continue; end
                if k == 1; pre = starts(k) - 1; else; pre = starts(k) - ends(k - 1) - 1; end
                if pre >= min_pos; onset(end + 1, 1) = starts(k); end %#ok<AGROW>
            end
            dn = diff([0; ~pos; 0]);
            qs = find(dn == 1); qe = find(dn == -1) - 1;
            quiet = zeros(0, 1);
            for k = 1:numel(qs)
                if qe(k) - qs(k) + 1 >= min_quiet
                    quiet(end + 1, 1) = round((qs(k) + qe(k)) / 2); %#ok<AGROW>
                end
            end
            E = struct('onset_idx', onset, 'onset_t', tl(onset), 'quiet_idx', quiet, ...
                'quiet_t', tl(quiet), 'n_onset', numel(onset), 'n_quiet', numel(quiet));
        end

        function J_array = compute_Jacobian_at_indices(S_out, sample_indices, params)
            J_array = zeros(params.N_sys_eqs, params.N_sys_eqs, numel(sample_indices));
            for k = 1:numel(sample_indices)
                J_array(:, :, k) = full(SRNNCellTypePairs.compute_Jacobian_fast( ...
                    S_out(sample_indices(k), :)', params));
            end
        end
    end

    %% State conversion and plotting helpers
    methods (Static)
        function [x_named, a_named, b_named, r_named, ...
                synaptic_output_named, g_named] = ...
                unpack_and_compute_states(S_out, params)
            nt = size(S_out, 1);
            layout = params.state_layout;
            route = SRNNCellTypePairs.active_routes(params);
            x_all = S_out(:, layout.x)';
            x_eff = x_all;
            a_named = struct(); b_named = struct(); g_named = struct();

            for q = 1:params.n_cellTypes
                name = params.cell_type_names{q};
                idx = params.type_indices{q};
                nq = params.n_per_type(q);
                if params.n_a(q) > 0
                    aq = reshape(S_out(:, layout.a{q})', nq, params.n_a(q), nt);
                    summed = reshape(sum(aq, 2), nq, nt);
                    x_eff(idx, :) = x_eff(idx, :) - params.c_eff(q) .* summed;
                    a_named.(name) = aq;
                else
                    a_named.(name) = [];
                end
            end
            rate = params.activation_function(x_eff);
            synaptic_output_named = struct();
            for pre = 1:params.n_cellTypes
                pre_name = params.cell_type_names{pre};
                pre_idx = params.type_indices{pre};
                npre = params.n_per_type(pre);
                b_named.(pre_name) = struct();
                g_named.(pre_name) = struct();
                synaptic_output_named.(pre_name) = struct();
                for post = 1:params.n_cellTypes
                    post_name = params.cell_type_names{post};
                    R = route{pre, post};
                    P = R.P;
                    % The route's state at every time, npre x ns x nt. Its
                    % first P.n_b columns are the route's b-block and the
                    % rest its g-block; either is [] when the route has none.
                    s = reshape(S_out(:, R.idx)', npre, P.ns, nt);
                    b_named.(pre_name).(post_name) = [];
                    g_named.(pre_name).(post_name) = [];
                    if P.n_b > 0
                        b_named.(pre_name).(post_name) = s(:, 1:P.n_b, :);
                    end
                    if P.n_g > 0
                        g_named.(pre_name).(post_name) = s(:, P.n_b + 1:end, :);
                    end
                    % Synaptic output = the model's output factor times the
                    % release drive (the rate, plus the route's spontaneous
                    % release rate where it has one). It is the output of
                    % the mean dynamics: what the release kicks added in
                    % each step is not a function of the stored state alone
                    % (the route model's `released` recovers it from the
                    % state and the increments).
                    synaptic_output_named.(pre_name).(post_name) = ...
                        reshape(R.model.output(s, P), npre, nt) .* ...
                        R.model.release_drive(rate(pre_idx, :), P);
                end
            end
            x_named = SRNNCellTypePairs.split_by_type(x_all, params, 1);
            r_named = SRNNCellTypePairs.split_by_type(rate, params, 1);
        end

        function named = split_by_type(data, params, neuron_dimension)
            named = struct();
            subs = repmat({':'}, 1, ndims(data));
            for q = 1:params.n_cellTypes
                subs{neuron_dimension} = params.type_indices{q};
                named.(params.cell_type_names{q}) = data(subs{:});
            end
        end

        function output = trim_named(input, dimension, mask)
            output = input;
            names = fieldnames(input);
            for q = 1:numel(names)
                value = input.(names{q});
                if isempty(value), continue; end
                subs = repmat({':'}, 1, ndims(value));
                subs{dimension} = mask;
                output.(names{q}) = value(subs{:});
            end
        end

        function output = trim_routes(input, dimension, mask)
            output = input;
            pre_names = fieldnames(input);
            for pre = 1:numel(pre_names)
                post_names = fieldnames(input.(pre_names{pre}));
                for post = 1:numel(post_names)
                    value = input.(pre_names{pre}).(post_names{post});
                    if isempty(value), continue; end
                    subs = repmat({':'}, 1, ndims(value));
                    subs{dimension} = mask;
                    output.(pre_names{pre}).(post_names{post}) = value(subs{:});
                end
            end
        end

        function collapsed = collapse_routes(input, operation)
            collapsed = input;
            pre_names = fieldnames(input);
            for pre = 1:numel(pre_names)
                post_names = fieldnames(input.(pre_names{pre}));
                for post = 1:numel(post_names)
                    value = input.(pre_names{pre}).(post_names{post});
                    if isempty(value), continue; end
                    if strcmp(operation, 'prod')
                        value = prod(value, 2);
                    else
                        value = sum(value, 2);
                    end
                    collapsed.(pre_names{pre}).(post_names{post}) = ...
                        reshape(value, size(value, 1), []);
                end
            end
        end

        function [factor, label] = std_factors(b_named, params)
            %STD_FACTORS Every route's depression factor from a named b struct.
            %
            %   [factor, label] = SRNNCellTypePairs.std_factors(plot_data.b, params)
            %
            % factor.<pre>.<post> is npre x nt, the route's factor at every
            % time (std_route_factor), [] where the route has no
            % depression. label is the axis label for a panel of them:
            % 'STD (b_1)' for chained pools, 'STD (product)' for product
            % routes, and 'STD factor' when both appear in the panel.
            factor = b_named;
            names = params.cell_type_names;
            for pre = 1:numel(names)
                for post = 1:numel(names)
                    value = b_named.(names{pre}).(names{post});
                    if isempty(value), continue; end
                    D = SRNNCellTypePairs.std_route_factor(value, params, pre, post);
                    factor.(names{pre}).(names{post}) = reshape(D, size(D, 1), []);
                end
            end
            chained = params.std_chain(params.n_b_pairs > 0);
            if ~isempty(chained) && all(chained)
                label = 'STD (b_1)';
            elseif any(chained)
                label = 'STD factor';
            else
                label = 'STD (product)';
            end
        end

        function [factor, label] = stf_factors(g_named, params)
            %STF_FACTORS Every route's facilitation factor from a named g struct.
            %
            %   [factor, label] = SRNNCellTypePairs.stf_factors(plot_data.g, params)
            %
            % factor.<pre>.<post> is npre x nt, the route's factor at every
            % time (stf_route_factor), [] where the route has no
            % facilitation. label is the axis label for a panel of them:
            % 'STF (product)' while every facilitated route is output-only
            % (the product of its components), 'STF factor' once any is
            % release-coupled (whose factor is g and not g h).
            factor = g_named;
            names = params.cell_type_names;
            for pre = 1:numel(names)
                for post = 1:numel(names)
                    value = g_named.(names{pre}).(names{post});
                    if isempty(value), continue; end
                    Fg = SRNNCellTypePairs.stf_route_factor(value, params, pre, post);
                    factor.(names{pre}).(names{post}) = reshape(Fg, size(Fg, 1), []);
                end
            end
            label = 'STF (product)';
            if any(params.stf_chain(:))
                label = 'STF factor';
            end
        end

        function output = collapse_named(input, names, operation)
            output = struct();
            for q = 1:numel(names)
                value = input.(names{q});
                if isempty(value)
                    output.(names{q}) = [];
                elseif strcmp(operation, 'sum')
                    output.(names{q}) = reshape(sum(value, 2), size(value, 1), []);
                else
                    output.(names{q}) = reshape(prod(value, 2), size(value, 1), []);
                end
            end
        end

        function plot_named_series(t, data, names, label, show_legend)
            if nargin < 5, show_legend = true; end
            colors = SRNNCellTypePairs.type_colors(numel(names));
            hold on;
            % Draw back-to-front so type 1 (E) lands on top; colours stay
            % indexed by q, so the reversal is purely about layering.
            for q = SRNNCellTypePairs.draw_order(numel(names))
                values = data.(names{q});
                if isempty(values), continue; end
                SRNNCellTypePairs.plot_celltype_lines( ...
                    gca, t, values, colors(q, :));
            end
            % Legend proxies in NATURAL order, so the key still reads E then I
            % however the traces were layered.
            handles = gobjects(0); labels = {};
            for q = 1:numel(names)
                if isempty(data.(names{q})), continue; end
                handles(end + 1) = plot(nan, nan, '-', 'Color', colors(q, :), ...
                    'LineWidth', 1.5); %#ok<AGROW>
                labels{end + 1} = names{q}; %#ok<AGROW>
            end
            hold off;
            ylabel(label);
            if show_legend && ~isempty(handles)
                legend(handles, labels, 'Location', 'best');
            end
        end

        function plot_route_series(t, data, names, label, show_legend, draw_neurons)
            if nargin < 5, show_legend = true; end
            if nargin < 6, draw_neurons = false; end
            colors = lines(max(1, numel(names)^2));
            hold on;
            % Enumerate the non-empty routes in NATURAL order first, so each one
            % keeps the colour it would have had; drawing order is decided
            % separately below. Doing this in one reversed loop instead would
            % re-map every route's colour as a side effect of the layering.
            route_pre = {}; route_post = {};
            for pre = 1:numel(names)
                for post = 1:numel(names)
                    if isempty(data.(names{pre}).(names{post})), continue; end
                    route_pre{end + 1} = names{pre}; %#ok<AGROW>
                    route_post{end + 1} = names{post}; %#ok<AGROW>
                end
            end
            % Back-to-front, so the E->E route ends up on top.
            n_routes = numel(route_pre);
            handles = gobjects(1, n_routes); labels = cell(1, n_routes);
            for k = SRNNCellTypePairs.draw_order(n_routes)
                values = data.(route_pre{k}).(route_post{k});
                if draw_neurons
                    % Rows follow the presynaptic neuron order in the dendritic state.
                    route_lines = plot(t, values', 'Color', colors(k, :));
                    handles(k) = route_lines(1);
                    set(route_lines(2:end), 'HandleVisibility', 'off');
                else
                    handles(k) = plot(t, mean(values, 1), 'Color', colors(k, :));
                end
                labels{k} = sprintf('%s->%s', route_pre{k}, route_post{k});
            end
            hold off;
            ylabel(label);
            if show_legend && ~isempty(handles)
                legend(handles, labels, 'Interpreter', 'none', 'Location', 'best');
            end
        end

        function plot_postsynaptic_route_lines(ax, t, routes, post_names)
            % Plot every presynaptic-neuron trace, colored by target type.
            colors = SRNNCellTypePairs.type_colors(numel(post_names));
            hold(ax, 'on');
            % Back-to-front, so the route onto type 1 (E) lands on top.
            for post = SRNNCellTypePairs.draw_order(numel(post_names))
                name = post_names{post};
                values = routes.(name);
                if isempty(values), continue; end
                route_lines = SRNNCellTypePairs.plot_celltype_lines( ...
                    ax, t, values, colors(post, :));
                set(route_lines, 'Tag', ['PostType_' name]);
            end
            % Legend proxies in natural order (see plot_named_series).
            handles = gobjects(0); labels = {};
            for post = 1:numel(post_names)
                name = post_names{post};
                if isempty(routes.(name)), continue; end
                handles(end + 1) = plot(ax, nan, nan, '-', ...
                    'Color', colors(post, :), 'LineWidth', 1.5); %#ok<AGROW>
                labels{end + 1} = name; %#ok<AGROW>
            end
            hold(ax, 'off');
            if isempty(handles)
                SRNNCellTypePairs.show_empty_axis(ax, 'No route state');
            else
                legend(ax, handles, labels, 'Interpreter', 'none', 'Location', 'best');
            end
        end

        function show_empty_axis(ax, label)
            text(ax, 0.5, 0.5, label, 'Units', 'normalized', ...
                'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
                'Color', [0.4 0.4 0.4]);
        end

        function C = type_colors(n)
            % TYPE_COLORS Per-cell-type colours: warm first, cool second.
            %
            % With cell types conventionally ordered {E, I}, type 1 must read
            % warm and type 2 cool. This used to be expressed as "lines() with
            % rows 1 and 2 swapped", which produced the right two colours but
            % said nothing about why -- and it sat one edit away from being
            % undone by anyone who read it as an arbitrary permutation. The
            % anchors are now named outright; types 3+ still come from lines(),
            % starting at row 3 so neither anchor is repeated.
            %
            % The two anchors hold the values the swap produced (lines() rows 2
            % and 1), so two-type figures that predate this rewrite still match.
            % The one behaviour change is at n == 1, which used to fall through
            % to lines(1) = blue and is now warm like every other type 1.
            %
            % Used only where the index IS a cell type. Per-route colours keep
            % plain lines(), since their index means something else; per-neuron
            % accents come from neuron_colors, which stays inside the type's hue.
            warm = [0.8500 0.3250 0.0980];   % E
            cool = [0.0000 0.4470 0.7410];   % I
            anchors = [warm; cool];
            if n <= 2
                C = anchors(1:max(n, 0), :);
                return;
            end
            extra = lines(n);
            C = [anchors; extra(3:n, :)];
        end

        function order = draw_order(n)
            % DRAW_ORDER The order to DRAW n cell types (or routes) in, so that
            % type 1 ends up on top.
            %
            % Overlaid traces are painted back-to-front, so a plain 1:n loop
            % buries type 1 -- conventionally E -- under everything drawn after
            % it. Drawing n:-1:1 puts E on top, which is what these plots are
            % read for.
            %
            % This is draw order ONLY. Colours stay indexed by the type itself
            % (see type_colors) and legends are still built in natural order, so
            % reversing here cannot silently re-map E to I's colour.
            order = n:-1:1;
        end


        function C = neuron_colors(type_color, n_neurons)
            % NEURON_COLORS Per-neuron shades of ONE cell type's colour.
            %
            % Overlapping neurons still need to be told apart, but the accent
            % must not cost the trace its type identity. This used to be
            % 0.5*type_color + 0.5*lines(n) -- half the hue came from a palette
            % that runs across the whole wheel, so a good fraction of "E"
            % traces came out blue-purple and "I" traces came out warm. That was
            % survivable while the two populations sat in separate panels; it is
            % not, now that E is drawn ON TOP of I in the same axes, where the
            % only cue left is colour.
            %
            % So the accent varies LIGHTNESS and leaves hue alone: every E trace
            % is some shade of the E colour, every I trace some shade of the I
            % colour. Shades are dealt out by a golden-ratio low-discrepancy
            % sequence rather than in order, so neurons with adjacent indices
            % land far apart in lightness and neighbouring traces stay
            % distinguishable. Deterministic, so a re-run reproduces the figure.
            if n_neurons <= 0
                C = zeros(0, 3);
                return;
            end
            % mod(k*phi, 1) fills [0,1) evenly for any n without ever repeating.
            frac = mod((0:n_neurons - 1)' * 0.6180339887498949, 1);
            shade = -0.30 + 0.60 * frac;     % <0 toward black, >0 toward white
            base = repmat(type_color(:)', n_neurons, 1);
            lighten = max(shade, 0);
            darken = min(shade, 0);
            C = base .* (1 + darken) + (1 - base) .* lighten;
            C = min(max(C, 0), 1);
        end

        function line_handles = plot_celltype_lines(ax, t, values, type_color)
            %PLOT_CELLTYPE_LINES Draw every neuron of one cell type, shaded.
            n_neurons = size(values, 1);
            neuron_colors = SRNNCellTypePairs.neuron_colors(type_color, n_neurons);

            line_handles = plot(ax, t, values');
            for neuron = 1:numel(line_handles)
                set(line_handles(neuron), ...
                    'Color', neuron_colors(neuron, :), ...
                    'HandleVisibility', 'off');
            end
        end

        function y = piecewiseSigmoid(x, a, c)
            % c may be a scalar or an array that broadcasts against x (an n x 1
            % per-neuron S_c_vec against an n x 1 state or an n x nt
            % trajectory). The curve is a pure TRANSLATION in c -- every
            % threshold is c + const and the linear branch is (x - c) + 0.5 --
            % so a per-neuron centre is exactly the c = 0 curve evaluated at
            % x - c. That keeps one implementation of the branch structure and
            % leaves the scalar path bit-identical.
            if ~isscalar(c)
                y = SRNNCellTypePairs.piecewiseSigmoid(x - c, a, 0);
                return;
            end
            if a < 0 || a > 1
                error('SRNNCellTypePairs:InvalidActivation', 'a must be between 0 and 1.');
            end
            a = a / 2;
            if a == 0.5
                y = min(max((x - c) + 0.5, 0), 1);
                return;
            end
            y = zeros(size(x));
            k = 0.5 / (1 - 2*a);
            x1 = c + a - 1; x2 = c - a; x3 = c + a; x4 = c + 1 - a;
            left = x >= x1 & x < x2;
            linear = x >= x2 & x <= x3;
            right = x > x3 & x <= x4;
            y(left) = k .* (x(left) - x1).^2;
            y(linear) = (x(linear) - c) + 0.5;
            y(right) = 1 - k .* (x(right) - x4).^2;
            y(x > x4) = 1;
        end

        function dy = piecewiseSigmoidDerivative(x, a, c)
            % As with piecewiseSigmoid, c may be a scalar or an array that
            % broadcasts against x, and the derivative is likewise a pure
            % translation in c.
            if ~isscalar(c)
                dy = SRNNCellTypePairs.piecewiseSigmoidDerivative(x - c, a, 0);
                return;
            end
            if a < 0 || a > 1
                error('SRNNCellTypePairs:InvalidActivation', 'a must be between 0 and 1.');
            end
            a = a / 2;
            dy = zeros(size(x), 'like', x);
            if a == 0.5
                dy(x >= c - 0.5 & x <= c + 0.5) = 1;
                return;
            end
            k = 0.5 / (1 - 2*a);
            x1 = c + a - 1; x2 = c - a; x3 = c + a; x4 = c + 1 - a;
            left = x >= x1 & x < x2;
            linear = x >= x2 & x <= x3;
            right = x > x3 & x <= x4;
            dy(left) = 2 .* k .* (x(left) - x1);
            dy(linear) = 1;
            dy(right) = -2 .* k .* (x(right) - x4);
        end

        function y = logisticSigmoid(x, c)
            if nargin < 2, c = 0; end
            y = 1 ./ (1 + exp(-4 .* (x - c)));
        end

        function dy = logisticSigmoidDerivative(x, c)
            if nargin < 2, c = 0; end
            value = SRNNCellTypePairs.logisticSigmoid(x, c);
            dy = 4 .* value .* (1 - value);
        end

        function y = tanhActivation(x)
            y = tanh(x);
        end

        function dy = tanhActivationDerivative(x)
            dy = 1 - tanh(x).^2;
        end
    end

    %% Lyapunov algorithms
    methods (Static, Access = protected)
        function results = compute_lyapunov_exponents_internal(method, S_out, t_out, ...
                dt, fs, interval, lya_warmup, lya_dt, params, opts, ode_solver, rhs, ...
                lya_K, topk_seed, lya_K_auto, lya_K_max, verbose, start_vector)
            % method: 'benettin' (K = 1, finite perturbation, same integrator
            % as the trajectory), 'qr' (full spectrum, ode45 on N^2 variational
            % equations; the verified reference), 'topk' (the K = lya_K largest
            % by the discrete QR method on the stored trajectory; shared core
            % lyapunov_topk, retried at 2K while D_KY is unresolved when
            % lya_K_auto, up to lya_K_max), or 'none'.
            if nargin < 13 || isempty(lya_K); lya_K = 10; end
            if nargin < 14 || isempty(topk_seed); topk_seed = 424243; end
            if nargin < 15 || isempty(lya_K_auto); lya_K_auto = false; end
            if nargin < 16 || isempty(lya_K_max); lya_K_max = lya_K; end
            % verbose: the console level (see verbose_level); the per-run lines
            % below print only at 'verbose'. Threaded from the instance because
            % this is a static.
            if nargin < 17 || isempty(verbose); verbose = 'minimal'; end
            % start_vector (optional, N x 1): the initial tangent direction
            % of 'benettin' (its first perturbation) and of 'qr' (the first
            % column of its initial basis, the rest an orthonormal
            % completion), so that the two estimators follow one vector.
            % Empty (the default) keeps each method's own start exactly.
            % Ignored by 'topk'.
            if nargin < 18; start_vector = []; end
            results = struct();
            switch lower(method)
                case {'benettin', 'qr', 'topk'}
                    % handled below
                case 'none'
                    return;
                otherwise
                    error('SRNNCellTypePairs:UnknownLyapunovMethod', ...
                        'Unknown Lyapunov method: %s', method);
            end

            lya_dt = SRNNCellTypePairs.resolve_lya_dt(lya_dt, method, dt);

            if strcmpi(method, 'topk')
                N = params.N_sys_eqs;
                K = lya_K;
                if K == 0; K = N; end
                K_cap = min(max(lya_K_max, K), N);
                topk_opts = struct('seed', topk_seed, 'err_id_prefix', 'SRNNCellTypePairs', ...
                    'verbose', verbose_level(verbose) >= 2, ...
                    'grid_fn', @SRNNCellTypePairs.lyapunov_sample_grid, ...
                    'jac_times', @(S, Yk, p) SRNNCellTypePairs.jacobian_times(S, Yk, p));
                retries = 0;
                while true
                    results = lyapunov_topk(S_out, t_out, fs, lya_dt, interval, lya_warmup, K, ...
                        @(S, p) SRNNCellTypePairs.compute_Jacobian_fast(S, p), params, topk_opts);
                    if results.D_KY_resolved || ~lya_K_auto || lya_K == 0 || K >= K_cap
                        break;
                    end
                    K_next = min(2 * K, K_cap);
                    vprintf(verbose, 'verbose', 'Top-%d Lyapunov: D_KY unresolved within K; retrying at K = %d (cap %d)\n', ...
                        K, K_next, K_cap);
                    K = K_next;
                    retries = retries + 1;
                end
                results.K_requested = lya_K;
                results.retries = retries;
                results.params.N_sys_eqs = N;
                if results.D_KY_resolved
                    vprintf(verbose, 'verbose', 'Top-%d Lyapunov: lambda_1 = %+.4f, h_KS = %.3f bit/s, D_KY = %.2f (%d positive; %.1f s)\n', ...
                        K, results.LLE, results.h_KS_bits, results.D_KY, results.n_positive, results.seconds);
                else
                    vprintf(verbose, 'verbose', 'Top-%d Lyapunov: lambda_1 = %+.4f, h_KS >= %.3f bit/s, D_KY unresolved within K (%d positive; %.1f s)\n', ...
                        K, results.LLE, results.h_KS_bits, results.n_positive, results.seconds);
                end
                return
            end

            if strcmpi(method, 'benettin')
                [LLE, local, finite, times] = SRNNCellTypePairs.benettin_algorithm_internal( ...
                    S_out, t_out, dt, fs, 1e-3, interval, lya_dt, lya_warmup, ...
                    opts, rhs, ode_solver, start_vector);
                results.LLE = LLE;
                results.local_lya = local;
                results.finite_lya = finite;
                results.t_lya = times;
            else
                [spectrum, local, finite, times] = ...
                    SRNNCellTypePairs.lyapunov_spectrum_qr_internal( ...
                    S_out, t_out, lya_dt, interval, lya_warmup, params, ...
                    ode_solver, opts, fs, start_vector);
                [spectrum, order] = sort(real(spectrum), 'descend');
                results.LE_spectrum = spectrum;
                results.local_LE_spectrum_t = local(:, order);
                results.finite_LE_spectrum_t = finite(:, order);
                results.t_lya = times;
                results.sort_idx = order;
                results.params.N_sys_eqs = params.N_sys_eqs;
                vprintf(verbose, 'verbose', 'Lyapunov Dimension: %.2f\n', ...
                    SRNNCellTypePairs.compute_kaplan_yorke_dimension_internal(spectrum));
            end
            results.lya_dt = lya_dt;
            results.lya_fs = 1 / lya_dt;
        end

        function [LLE, local_lya, finite_lya, t_lya] = ...
                benettin_algorithm_internal(X, t, dt, fs, d0, interval, ...
                lya_dt, lya_warmup, ode_options, dynamics_func, ode_solver, start_vector)
            % start_vector (optional): the initial perturbation direction;
            % empty or absent draws it with randn from the global stream.
            % Accumulation runs over [max(0,interval(1)), interval(2)];
            % iteration starts lya_warmup seconds earlier so the perturbation
            % can align with the leading direction first.
            decimation = round(lya_dt * fs);
            tau = dt * decimation;
            tol = dt * 1e-6;

            [idx_all, t_lya, acc_start] = SRNNCellTypePairs.lyapunov_sample_grid( ...
                t, dt, decimation, tau, interval, lya_warmup);
            n_intervals = numel(t_lya);

            local_lya = zeros(n_intervals, 1);
            finite_lya = nan(n_intervals, 1);
            if nargin < 12 || isempty(start_vector)
                perturbation = randn(size(X, 2), 1);
            else
                perturbation = start_vector(:);
            end
            perturbation = d0 .* perturbation ./ norm(perturbation);
            accumulated = 0;

            for k = 1:n_intervals
                start_index = idx_all(k);
                end_index = start_index + decimation;
                perturbed_start = X(start_index, :)' + perturbation;
                detailed_times = t_lya(k) + (0:dt:tau);
                [~, perturbed] = ode_solver( ...
                    dynamics_func, detailed_times, perturbed_start, ode_options);
                delta = perturbed(end, :)' - X(end_index, :)';
                distance = norm(delta);
                local_lya(k) = log(distance / d0) / tau;
                if ~isfinite(local_lya(k)) || distance <= eps
                    warning('SRNNCellTypePairs:LyapunovDiverged', ...
                        'Lyapunov trajectory diverged at t=%g.', t_lya(k));
                    local_lya(k:end) = [];
                    finite_lya(k:end) = [];
                    t_lya(k:end) = [];
                    break;
                end
                perturbation = d0 .* delta ./ distance;
                if t_lya(k) >= acc_start - tol && t_lya(k) < interval(2)
                    accumulated = accumulated + log(distance / d0);
                    elapsed = t_lya(k) + tau - acc_start;
                    finite_lya(k) = accumulated / max(elapsed, eps);
                end
            end
            valid = finite_lya(isfinite(finite_lya));
            if isempty(valid)
                % See SRNNModel2: a bare 0 would read as "edge of chaos"
                % rather than "not measured".
                warning('SRNNCellTypePairs:LyapunovWindowEmpty', ...
                    ['No Lyapunov segment fell inside lya_T_interval = [%g, %g] ' ...
                     '(segment length %g s); LLE is reported as 0. Widen the ' ...
                     'window or reduce lya_dt.'], interval(1), interval(2), tau);
                LLE = 0;
            else
                LLE = valid(end);
            end
        end

        function lya_dt = resolve_lya_dt(lya_dt, method, dt)
            % Empty lya_dt takes the per-method default. Twin of
            % SRNNModel2.resolve_lya_dt; see there for why the two differ.
            if isempty(lya_dt)
                if strcmpi(method, 'benettin')
                    lya_dt = 0.02;
                else
                    lya_dt = 0.1;
                end
            end

            if ~isscalar(lya_dt) || ~isnumeric(lya_dt) || ~isfinite(lya_dt) || lya_dt <= 0
                error('SRNNCellTypePairs:InvalidLyapunovStep', ...
                    'lya_dt must be a positive finite scalar (or empty for the %s default).', ...
                    lower(method));
            end

            factor = lya_dt / dt;
            if abs(round(factor) - factor) > 1e-11
                error('SRNNCellTypePairs:InvalidLyapunovStep', ...
                    ['lya_dt must be an integer multiple of dt = 1/fs. ' ...
                     'lya_dt = %g and dt = %g give a ratio of %g.'], lya_dt, dt, factor);
            end
            if factor < 3
                error('SRNNCellTypePairs:InvalidLyapunovStep', ...
                    ['lya_dt must be at least 3*dt. lya_dt = %g and dt = %g give a ' ...
                     'ratio of %g; increase fs or increase lya_dt.'], lya_dt, dt, factor);
            end
        end

        function [idx_all, t_lya, acc_start] = lyapunov_sample_grid( ...
                t, dt, decimation, tau, interval, lya_warmup)
            % Shared Benettin/QR segment grid. Twin of
            % SRNNModel2.lyapunov_sample_grid -- the two classes are duck-typed
            % siblings, so each carries its own copy.
            %
            % Accumulation begins at acc_start = max(0, interval(1)), so
            % lya_T_interval is honoured and a negative T_range pre-window never
            % counts. Iteration begins lya_warmup seconds earlier, CLAMPED to
            % t(1): a warmup reaching before the simulation start is shortened
            % (with a warning) rather than dropped.
            tol = dt * 1e-6;
            acc_start = max(0, interval(1));

            requested_start = acc_start - lya_warmup;
            if requested_start < t(1) - tol
                if lya_warmup > 0
                    warning('SRNNCellTypePairs:LyapunovWarmupClamped', ...
                        ['lya_warmup = %g s would start the Lyapunov iteration at ' ...
                         't = %g s, before the simulation start t = %g s. Using %g s ' ...
                         'of warmup instead.'], ...
                        lya_warmup, requested_start, t(1), max(0, acc_start - t(1)));
                end
                i_start = 1;
            else
                i_start = round((requested_start - t(1)) / dt) + 1;
                i_start = max(1, min(i_start, numel(t)));
            end

            idx_all = i_start:decimation:numel(t);
            t_lya = t(idx_all);
            t_lya = t_lya(:);

            last_allowed = min(t(end), interval(2));
            keep = (idx_all + decimation <= numel(t)) & ...
                (t_lya(:).' + tau <= last_allowed + tol);
            idx_all = idx_all(keep);
            t_lya = t_lya(keep);

            if isempty(t_lya)
                error('SRNNCellTypePairs:NoLyapunovIntervals', ...
                    ['No Lyapunov intervals fit in lya_T_interval = [%g, %g] with ' ...
                     'lya_dt giving tau = %g s over a trajectory spanning [%g, %g].'], ...
                    interval(1), interval(2), tau, t(1), t(end));
            end
        end

        function [spectrum, local_spectrum, finite_spectrum, t_lya] = ...
                lyapunov_spectrum_qr_internal(X, t, lya_dt, interval, ...
                lya_warmup, params, ~, ode_options, fs, start_vector)
            % start_vector (optional): the first column of the initial basis,
            % completed to an orthonormal basis by the Householder reflection
            % that maps e_1 onto it; empty or absent starts from eye(N).
            % Honours lya_T_interval the same way Benettin does: accumulate over
            % [max(0,interval(1)), interval(2)], iterate from lya_warmup seconds
            % earlier so Q can align with the leading subspace first.
            N = params.N_sys_eqs;
            interpolants = cell(N, 1);
            for state = 1:N
                interpolants{state} = griddedInterpolant(t, X(:, state), 'pchip');
            end
            dt = 1 / fs;
            decimation = round(lya_dt / dt);
            tau = decimation * dt;
            tol = dt * 1e-6;
            [~, t_lya, acc_start] = SRNNCellTypePairs.lyapunov_sample_grid( ...
                t, dt, decimation, tau, interval, lya_warmup);
            n_intervals = numel(t_lya);
            local_spectrum = zeros(n_intervals, N);
            finite_spectrum = nan(n_intervals, N);
            if nargin < 10 || isempty(start_vector)
                Q = eye(N);
            else
                Q = SRNNCellTypePairs.basis_from_vector(start_vector, N);
            end
            accumulated = zeros(N, 1);
            elapsed = 0;
            variational_options = odeset(ode_options, 'Jacobian', []);

            for k = 1:n_intervals
                t_start = t_lya(k);
                t_end = min(t_start + tau, t(end));
                psi0 = Q(:);
                variational = @(tt, psi) SRNNCellTypePairs.variational_equations( ...
                    tt, psi, interpolants, N, params);
                % ode45 rather than the model's ode_solver: this is a 2-POINT
                % span, which the fixed-step solvers reject (see ode_rk4.m), so
                % QR has only ever worked with an adaptive solver. The
                % variational equation is deterministic and independent of how
                % the fiducial trajectory was produced.
                [~, solution] = ode45(variational, [t_start, t_end], ...
                    psi0, variational_options);
                evolved = reshape(solution(end, :)', N, N);
                if any(~isfinite(evolved(:)))
                    warning('SRNNCellTypePairs:LyapunovDiverged', ...
                        'QR trajectory diverged at t=%g.', t_start);
                    t_lya(k:end) = [];
                    local_spectrum(k:end, :) = [];
                    finite_spectrum(k:end, :) = [];
                    break;
                end
                [Q, R] = qr(evolved);
                log_diag = log(max(abs(diag(R)), realmin));
                local_spectrum(k, :) = (log_diag ./ (t_end - t_start))';
                if t_start >= acc_start - tol && t_start < interval(2)
                    accumulated = accumulated + log_diag;
                    elapsed = elapsed + (t_end - t_start);
                    finite_spectrum(k, :) = (accumulated ./ elapsed)';
                end
            end
            if elapsed > 0
                spectrum = accumulated ./ elapsed;
            else
                warning('SRNNCellTypePairs:LyapunovWindowEmpty', ...
                    ['No QR segment fell inside lya_T_interval = [%g, %g]; ' ...
                     'the spectrum is all NaN.'], interval(1), interval(2));
                spectrum = nan(N, 1);
            end
        end

        function Q = basis_from_vector(v, N)
            % An orthonormal N x N basis whose first column is v / |v|: the
            % Householder reflection that maps e_1 onto it.
            v = v(:) / norm(v);
            if numel(v) ~= N
                error('SRNNCellTypePairs:BadStartVector', ...
                    'The start vector has %d entries; the system has %d states.', numel(v), N);
            end
            w = v;
            w(1) = w(1) - 1;                % w = v - e_1
            if norm(w) < eps
                Q = eye(N);
            else
                Q = eye(N) - 2 * (w * w') / (w' * w);
            end
        end

        function derivative = variational_equations(t, psi, interpolants, N, params)
            state = zeros(N, 1);
            for k = 1:N
                state(k) = interpolants{k}(t);
            end
            J = SRNNCellTypePairs.compute_Jacobian_fast(state, params);
            derivative = reshape(J * reshape(psi, N, N), [], 1);
        end

        function dimension = compute_kaplan_yorke_dimension_internal(lambda)
            lambda = sort(lambda, 'descend');
            sums = cumsum(lambda);
            j = find(sums >= 0, 1, 'last');
            if isempty(j)
                dimension = 0;
            elseif j == numel(lambda)
                dimension = numel(lambda);
            else
                dimension = j + sums(j) / abs(lambda(j + 1));
            end
        end
    end
end
