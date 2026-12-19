function out_dir = run_paper_illustrations(cfg,run_dir)
% RUN_PAPER_ILLUSTRATIONS Compute and save the revised explanatory traces.
% Called only by the analysis master when cfg.illustrations is true.
% Network: paired reference conditions; uniform positive step at the midpoint
% of the displayed [0,30] s interval. Starts at -15 s to settle before display.
% Single neuron: within-bundle n=1/W=0 preset, no adaptation / 1TS SFA / 1TS STD.
% Network example also saves leading local/finite top-K rates. Accumulation
% begins at t=0 with a separate negative-time alignment interval. Single-neuron
% mechanism columns still skip Lyapunov estimation.
% The saved `std` is each neuron's DEPRESSION FACTOR on its first outgoing
% route, from SRNNCellTypePairs.std_route_factor: prod(b) on a product route,
% the releasable pool b1 on a chained route (FD-006). `std_model` says which
% ('product', 'chain', or 'none' where no route is depressed), so a figure can
% label the row correctly.
% The saved `b1` is each neuron's FIRST DEPRESSION VARIABLE on the same route,
% b(:,1,:) as the model holds it: the available resources, 0 to 1, for every
% route model (the only b of a one-variable route, the releasable pool of a
% chain, the first factor of a product). Main Fig 2 row (F) plots it (FD-031
% item 12; Tom, 2026-11-17: b1 scales from 0 to 1 and is the synaptic
% depression). Ones where the route has no depression, like `std`.
% The saved `r_med` and `syn_med` (C x time, one row per cell type) are the
% medians over ALL neurons of each type of the rate and of the synaptic
% output on the first outgoing route, not over the saved neurons alone;
% Figure 2 draws them as the bold E and I traces of rows (C) and (D)
% (Plan 4, FD-059; Brian's comments C20, C21).
arguments
    cfg struct
    run_dir char
end
setup_paths();
out_dir=run_dir;
% Protocol knobs with the mu7revised defaults (TR, 2026-09-15 evening):
%   illustration_step_window   [on off] s of the uniform step; default the
%       display midpoint to the end (mu7revised). mu7revisedAgain states the
%       middle third of the display window.
%   illustration_neurons_per_type   neurons saved per cell type (default 4;
%       mu7revisedAgain saves 25 so the dynamics figure draws 50).
step_window=[mean(cfg.illustration_display_window) Inf];
if isfield(cfg,'illustration_step_window') && ~isempty(cfg.illustration_step_window)
    step_window=cfg.illustration_step_window;
end
n_per_type=4;
if isfield(cfg,'illustration_neurons_per_type') && ~isempty(cfg.illustration_neurons_per_type)
    n_per_type=cfg.illustration_neurons_per_type;
end
%   illustration_sigma_u   the Wiener noise sigma_u_noise of the NETWORK
%       illustration (Plan 4, FD-059). Absent or empty: the preset's value,
%       and the run is the one made before the option existed, to the bit.
%       The single-neuron illustration keeps its own preset's noise.
sigma_u=[];
if isfield(cfg,'illustration_sigma_u') && ~isempty(cfg.illustration_sigma_u)
    sigma_u=cfg.illustration_sigma_u;
    assert(isscalar(sigma_u) && isnumeric(sigma_u) && sigma_u>=0, ...
        'run_paper_illustrations:BadSigma','illustration_sigma_u must be a nonnegative scalar or empty.');
end
% Integration rate: the bundle's cfg.fs (FD-031 item 14), else 400 Hz as
% before. Both illustrations (network and single neuron) run at it.
fs=400;
if isfield(cfg,'fs'), fs=stage_fs(cfg.fs,400,'run_paper_illustrations'); end
% Integrator: the bundle's cfg.ode_solver (Tom, 2026-11-17: sra1 for every
% paper simulation, the noise-free single neuron too), else
% build_from_preset's choice (sra1 with noise, rk4 without) as before.
solver_args={};
if isfield(cfg,'ode_solver')
    solver=stage_solver(cfg.ode_solver,'','run_paper_illustrations');
    if ~isempty(solver), solver_args={'ode_solver',solver}; end
end
%   tau_d_spread   the bundle's per-neuron spread of the dendritic time
%       constant (bundle_tau_d_spread; absent, empty or 0: off, and both
%       runs are the ones made before the option existed, to the bit). It
%       goes to the NETWORK illustration only, like illustration_sigma_u:
%       the single neuron is another preset, a mechanism cartoon of one
%       neuron, and keeps its one time constant. The stage's results are
%       the model's traces and its top-K rates, defined whatever the time
%       constants are (tau_d_spread_stage_table). With the option the
%       network's results(c).tau_d_vector holds the realized n x 1 values
%       (the conditions share them: one network seed) and its
%       settings.tau_d_spread the setting; nothing is added otherwise.
tau_d_args=stage_tau_d_args(bundle_tau_d_spread(cfg,'paper_illustrations'),'run_paper_illustrations');
variants={'representative_dynamics','single_neuron'};
presets={cfg.preset_name,cfg.single_neuron_preset};
for j=1:2
    settings=struct('preset_name',presets{j},'display_window',cfg.illustration_display_window, ...
        'step_time',step_window(1),'step_off',step_window(2),'step_amplitude',cfg.illustration_step_amp, ...
        'neurons_per_type',n_per_type, ...
        'T_range',[-15 cfg.illustration_display_window(2)],'fs',fs,'seeds',[1 2], ...
        'protocol',sprintf('Uniform positive input step of %g to all neurons over [%g, %g] s; the first %d neurons of each type saved.', ...
            cfg.illustration_step_amp,step_window(1),step_window(2),n_per_type));
    lya_args={'lya_method','none'};
    settings.lya_method='none';
    if j==1
        settings.lya_method='topk'; settings.lya_K=15; settings.lya_dt=.05;
        settings.lya_T_interval=[cfg.illustration_lya_start_s settings.T_range(2)];
        settings.lya_warmup=cfg.illustration_lya_warmup_s;
        assert(settings.lya_T_interval(1)-settings.lya_warmup>=settings.T_range(1));
        lya_args={'lya_method','topk','lya_K',settings.lya_K,'lya_K_auto',false, ...
            'lya_dt',settings.lya_dt,'lya_T_interval',settings.lya_T_interval, ...
            'lya_warmup',settings.lya_warmup};
    end
    % The network's conditions are the bundle's (cfg.run_conditions, FD-030;
    % absent or empty = all the preset states). The single neuron keeps its
    % own preset's, all of them: its conditions are not the network's, it
    % costs seconds, and each figure set draws its own list from them.
    run_conditions={};
    noise_args={};
    if j==1
        run_conditions=bundle_run_conditions(cfg);
        if ~isempty(sigma_u), noise_args={'sigma_u_noise',sigma_u}; end
        noise_args=[noise_args,tau_d_args];   % {} when the spread is off
        if ~isempty(tau_d_args), settings.tau_d_spread=tau_d_args{2}; end
    end
    [~,~,conds]=preset_with_conditions(presets{j},run_conditions); titles=srnn_condition_titles();
    results=[];
    input=struct('intrinsic_drive',0,'step_time',settings.step_time,'step_off',settings.step_off, ...
        'amplitude',settings.step_amplitude,'generator',@paper_midpoint_input);
    for c=1:numel(conds)
        model=build_from_preset(presets{j},conds{c}.name,'T_range',settings.T_range, ...
            'input_config',input,'fs',settings.fs,'rng_seeds',settings.seeds, ...
            'plot_deci',2,'verbose',cfg.verbose,lya_args{:},solver_args{:},noise_args{:});
        model.run(); pd=model.plot_data; pp=model.get_params();
        settings.ode_solver=model.ode_solver;
        settings.sigma_u=model.sigma_u_noise;   % the noise the run used (preset's, or illustration_sigma_u)
        assert(SRNNCellTypePairs.routes_identical(pp),'Illustration requires identical outgoing routes.');
        r=struct('name',conds{c}.name,'title',titles(conds{c}.name),'t',pd.t, ...
            'u',[],'x',[],'r',[],'syn',[],'sfa',[],'std',[],'b1',[],'std_model','none','selected',{{}},'n',model.n, ...
            'cell_type_names',{model.cell_type_names},'t_lya',[],'local_lambda',[], ...
            'finite_lambda',[],'LLE',NaN,'r_med',[],'syn_med',[]);
        if j==1
            L=model.lya_results;
            % Label estimates at segment END, not before their first data exist.
            r.t_lya=L.t_lya(:)+round(settings.lya_dt*settings.fs)/settings.fs;
            r.local_lambda=L.local_LE_spectrum_t(:,1);
            r.finite_lambda=L.finite_LE_spectrum_t(:,1); r.LLE=L.LLE;
            valid=isfinite(r.finite_lambda);
            assert(any(valid) && min(r.t_lya(valid))>=settings.lya_T_interval(1)+settings.lya_dt-1e-8, ...
                'run_paper_illustrations:EarlyFiniteEstimate','Finite estimates must follow their first completed segment.');
        end
        for q=1:model.n_cellTypes
            name=model.cell_type_names{q}; ix=1:min(n_per_type,size(pd.x.(name),1)); r.selected{q}=ix;
            r.u=[r.u; pd.u.(name)(ix,:)];
            r.x=[r.x; pd.x.(name)(ix,:)];
            r.r=[r.r; pd.r.(name)(ix,:)];
            post=fieldnames(pd.synaptic_output.(name));
            r.syn=[r.syn; pd.synaptic_output.(name).(post{1})(ix,:)];
            % Medians over every neuron of the type, not the saved ones only.
            r.r_med=[r.r_med; median(pd.r.(name),1)];
            r.syn_med=[r.syn_med; median(pd.synaptic_output.(name).(post{1}),1)];
            A=pd.a.(name); B=pd.b.(name).(post{1});
            sa=zeros(numel(ix),numel(pd.t)); sb=ones(numel(ix),numel(pd.t)); s1=sb;
            if ~isempty(A), sa=pp.c_eff(q)*reshape(sum(A(ix,:,:),2),numel(ix),[]); end
            if ~isempty(B)
                % The route's depression factor from the model (FD-006): the
                % product of the b columns on a product route (same bits as the
                % prod(B,2) this used to form), the releasable pool b1 on a
                % chain route. Taken on every row of the route, then the saved
                % rows, because a per-neuron parameter is indexed by row.
                post_q=find(strcmp(model.cell_type_names,post{1}),1);
                Dq=SRNNCellTypePairs.std_route_factor(B,pp,q,post_q);
                sb=reshape(Dq(ix,:,:),numel(ix),[]);
                s1=reshape(B(ix,1,:),numel(ix),[]);   % b1, the first depression variable
                if pp.std_chain(q,post_q), r.std_model='chain'; elseif ~strcmp(r.std_model,'chain'), r.std_model='product'; end
            end
            r.sfa=[r.sfa;sa]; r.std=[r.std;sb]; r.b1=[r.b1;s1];
        end
        if j==1 && ~isempty(tau_d_args), r.tau_d_vector=model.tau_d_vector; end   % only with the option
        if c==1, results=r; else, results(c)=r; end   % struct([]) has no fields and cannot be indexed into
    end
    folder=fullfile(run_dir,variants{j}); if ~isfolder(folder), mkdir(folder); end
    save(fullfile(folder,[variants{j} '_data.mat']),'results','settings','-v7.3');
    vprintf(cfg.verbose,'minimal','  saved %s illustrations\n',variants{j});
end
end

