function files = rust_import_eigenvalue_density(run_dir, h5_files)
%RUST_IMPORT_EIGENVALUE_DENSITY The crate's eigenvalue_density stage as the file MATLAB's stage writes.
%
%   files = rust_import_eigenvalue_density(run_dir, h5_files)
%
%   run_dir    the run folder
%   h5_files   the crate's file, absolute:
%              <run_dir>/eigenvalue_density/eigenvalue_density.h5
%   files      what was written, relative to run_dir:
%              eigenvalue_density/eigenvalue_density_data.mat
%
% Writes the three variables of run_eigenvalue_density_stage (runs,
% networks, settings; saved without a version flag, as the stage saves
% them), field for field, so that eigdens_figure_data and the figures of S8
% read an imported run as they read MATLAB's own.
%
% NOTHING IS COMPUTED HERE. Every number is the crate's; what changes is
% where it sits and how it is typed:
%   - runs is a 1 x n struct array in the order of the crate's root
%     attribute runs (outlier_spectra's order), networks a 1 x m struct
%     array in the order of its attribute networks;
%   - the crate's [state][...] arrays are MATLAB's K x ... as they are;
%     its [measure][state] arrays likewise; the one that is turned is
%     gains, [state][neuron] there and n x K here, which is single, as
%     eigdens_run_measures keeps it;
%   - full is the crate's four rows as the four fields of a struct;
%   - type_of and k_example count from 1 (the crate's from 0);
%   - ev_example is the crate's two arrays as one complex column, real
%     where every imaginary part is zero, as eig returns it;
%   - measure_names (one list for the file in the crate) and the
%     measures' tau_d are written into every run, as MATLAB's stage does;
%   - settings.n_runs is the number of runs listed and seconds_per_run
%     their seconds in order (the crate's attribute of each run).
%
% WHAT THE CRATE DOES NOT HAVE and is left out (no figure reads it):
% runs.file and settings.input_index (the paths of what MATLAB's stage
% read) and settings.created (the date).
%
% See also: import_rust_run, h5_tree_read, eigdens_figure_data,
%           run_eigenvalue_density_stage

arguments
    run_dir (1,:) char
    h5_files (1,:) cell
end
FOLDER = 'eigenvalue_density';
FILE = 'eigenvalue_density_data.mat';
% A run's and a network's name need not be a MATLAB field name (the seeds'
% hyphen), so each group is read by itself.
ROW = {'^(t|R_eff|R_eff_saved|theory_gap|p0|cv_nz|pr|mean_gain|rms_gain|seed)$', '^harris/(r|rho|rho_rel)$'};
INDEX = {'^(type_of|k_example)$'};
file = h5_files{1};
G = h5_group_attrs(file, '/');
measure_names = rust_import_text_list(G.measure_names);

names = rust_import_text_list(G.runs);
rows = cell(1, numel(names));
for k = 1:numel(names)
    g = h5_tree_read(file, ['/runs/' names{k}], 'row', ROW, 'index', INDEX);
    r = struct();
    r.network = g.network;
    r.condition = g.condition;
    r.seed = g.seed;
    r.n = g.n;
    r.N = g.N;
    r.tau_d = g.tau_d;
    r.lambda_1 = g.lambda_1;
    r.t = g.t;
    r.R_eff = g.R_eff;
    r.R_eff_saved = g.R_eff_saved;
    for f = {'cdf_M', 'cdf_null', 'cdf_unigain', 'cdf_theory', 'dens_M', 'dens_null', 'dens_theory'}
        r.(f{1}) = g.(f{1});
    end
    r.theory_gap = g.theory_gap;
    r.measure_names = measure_names;
    for f = {'m_M', 'm_null', 'm_theory', 'm_uniform', 'm_unigain'}
        r.(f{1}) = g.(f{1});
    end
    r.full = struct('n_band', g.full(1, :), 'n_unstable', g.full(2, :), 'n_band_x', g.full(3, :), 'n_unstable_x', g.full(4, :));
    for f = {'p0', 'cv_nz', 'pr', 'mean_gain', 'rms_gain'}
        r.(f{1}) = g.(f{1});
    end
    r.gain_by_type = g.gain_by_type;
    r.gains = single(g.gains.');
    r.type_of = g.type_of;
    r.ev_example = g.ev_example_re;
    if any(g.ev_example_im); r.ev_example = complex(g.ev_example_re, g.ev_example_im); end
    r.R_eff_example = g.R_eff_example;
    r.k_example = g.k_example;
    r.seconds = g.seconds;
    if isfield(g, 'ev_example_tau_re')
        % A run with a dendritic time constant per neuron: the rate spectrum
        % of the same state (eigdens_run_measures; item 2).
        r.ev_example_tau = g.ev_example_tau_re;
        if any(g.ev_example_tau_im); r.ev_example_tau = complex(g.ev_example_tau_re, g.ev_example_tau_im); end
    end
    rows{k} = r;
end
runs = [rows{:}];

net_names = rust_import_text_list(G.networks);
nets = cell(1, numel(net_names));
for w = 1:numel(net_names)
    g = h5_tree_read(file, ['/networks/' net_names{w}], 'row', ROW);
    h = g.harris;
    harris = struct('R', h.R, 'r', h.r, 'rho', h.rho, 'rho_rel', h.rho_rel, 'v_e', h.v_e, 'v_i', h.v_i, 'g', h.g, ...
        'R_class', h.R_class);
    nets{w} = struct('name', net_names{w}, 's2', g.s2, 'mu', g.mu, 'R_struct', g.R_struct, 'harris', harris, ...
        'conditions', {rust_import_text_list(g.conditions)}, 'seeds', g.seeds);
end
networks = [nets{:}];

settings = struct();
settings.grids = struct('u', G.u.', 'u2_edges', G.u2_edges.', 'u_theory', G.u_theory.');
settings.measures = struct('shell_r', G.shell_r, 'band', G.band, 'tau_d', G.tau_d);
settings.n_runs = numel(names);
settings.seconds = G.seconds;
settings.seconds_per_run = [runs.seconds];

out_dir = fullfile(run_dir, FOLDER);
if ~isfolder(out_dir); mkdir(out_dir); end
save(fullfile(out_dir, FILE), 'runs', 'networks', 'settings');
files = {[FOLDER '/' FILE]};
end
