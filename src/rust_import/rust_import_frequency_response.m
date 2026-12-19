function files = rust_import_frequency_response(run_dir, h5_files)
%RUST_IMPORT_FREQUENCY_RESPONSE The crate's frequency_response stage as the file MATLAB's stage writes.
%
%   files = rust_import_frequency_response(run_dir, h5_files)
%
%   run_dir    the run folder
%   h5_files   the crate's file, absolute:
%              <run_dir>/frequency_response/frequency_response.h5
%   files      what was written, relative to run_dir:
%              frequency_response/frequency_response_data.mat
%
% Writes the three variables of run_frequency_response_stage (settings,
% runs, matched; -v7.3, as the stage saves them), field for field, so that
% fresp_fig_load and the figures of S8 read an imported run as they read
% MATLAB's own.
%
% NOTHING IS COMPUTED HERE. Every number is the crate's; what changes is
% where it sits and how it is typed:
%   - runs and matched are 1 x n struct arrays IN THE ORDER of the crate's
%     root attributes runs and matched (outlier_spectra's order, which the
%     figures read through runs(1) and unique(..., 'stable'));
%   - the crate's [state][frequency] arrays are MATLAB's K x nf as they
%     are; K_eig, [state][frequency][type] there, is C x nf x K here, and
%     K_inf and K_zero C x K (the dimensions turned, not the values);
%   - a complex array is the crate's two, <name>_re and <name>_im: complex
%     where MATLAB builds it so (cont, the roots, the responses), and for
%     the outputs of eig (K_struct_eig, K_theory_eig, a plane's lam, an
%     exactness check's z) real where every imaginary part is zero, as eig
%     returns them;
%   - states, cell types and neuron numbers count from 1 (the crate's from
%     0); a pick without a neuron is NaN (the crate's -1) and its summary a
%     struct without fields;
%   - has_slow, has_outlier and plane_all_states are logical;
%   - a plane's lam and R and a matched run's G are single, as MATLAB's
%     stage keeps them;
%   - the scalars the crate packs (a check's scalars and complex, a single
%     neuron's scalars and its summary's columns) are the fields they are
%     of, the summaries BY NAME (the root attribute summary_fields is not
%     written: the columns are the crate's fresp::Summary::FIELDS, stated
%     below);
%   - the frequency grids, which the crate holds once, are written into
%     every run (f), every matched run (f = f_single) and every exactness
%     check (exact_f), as MATLAB's stage does;
%   - settings.exact_states and shown_state are the plan's own values: []
%     where the plan leaves the choice to the stage.
%
% WHAT THE CRATE DOES NOT HAVE and is left out (no figure reads it):
% settings.input (a path) and the seconds of each exactness check.
%
% See also: import_rust_run, h5_group_datasets, h5_group_attrs, fresp_fig_load,
%           run_frequency_response_stage

arguments
    run_dir (1,:) char
    h5_files (1,:) cell
end
FOLDER = 'frequency_response';
FILE = 'frequency_response_data.mat';
SUMMARY = {'G0', 'dB0', 'f_half', 'f_3dB', 'f_90', 'phase_max', 'f_phase', 'peak'};   % the crate's columns
SUMMARY_ORDER = {'G0', 'dB0', 'f_half', 'f_90', 'f_3dB', 'phase_max', 'f_phase', 'peak'};   % fresp_summary's fields
file = h5_files{1};
G = h5_group_attrs(file, '/');
modes = rust_import_text_list(G.modes);

settings = struct();
settings.f = G.f.';
settings.f_single = G.f_single.';
settings.exact_states = zeros(1, 0);
if isnumeric(G.exact_states) && ~isempty(G.exact_states); settings.exact_states = G.exact_states.' + 1; end
settings.shown_state = [];
if G.shown_state >= 0; settings.shown_state = G.shown_state + 1; end
settings.n_lead = G.n_lead;
settings.n_sample = G.n_sample;
settings.exact_f = G.exact_f.';
settings.sigma = G.sigma.';
settings.w = G.w.';
settings.plane_all_states = logical(G.plane_all_states);
settings.r0 = G.r0;
settings.networks = rust_import_text_list(G.networks);
settings.conditions = rust_import_text_list(G.conditions);
settings.seeds = reshape(G.seeds, 2, []).';
settings.seconds = G.seconds;

names = rust_import_text_list(G.runs);
rows = cell(1, numel(names));
for k = 1:numel(names)
    g = ['/runs/' names{k}];
    A = h5_group_attrs(file, g);
    D = h5_group_datasets(file, g);
    r = struct();
    r.network = A.network;
    r.condition = A.condition;
    r.seed = A.seed.';
    r.n = A.n;
    r.N = A.N;
    r.tau_d = A.tau_d;
    r.has_slow = logical(A.has_slow);
    r.t_cal = D.t_cal.';
    r.f = settings.f;
    r.cont = complex(D.cont_re, D.cont_im).';
    r.exact_states = A.exact_states.' + 1;
    r.shown_state = A.shown_state + 1;
    r.R = struct('both', D.R_both, 'sfa', D.R_sfa, 'std', D.R_std);
    r.R_inf = D.R_inf;
    r.R_zero = struct('both', D.R_zero(1, :).', 'sfa', D.R_zero(2, :).', 'std', D.R_zero(3, :).');
    r.K_eig = permute(complex(D.K_eig_re, D.K_eig_im), [3 2 1]);
    r.K_inf = complex(D.K_inf_re, D.K_inf_im).';
    r.K_zero = complex(D.K_zero_re, D.K_zero_im).';
    r.max_re = D.max_re;
    r.max_re_inf = D.max_re_inf;
    r.edge = D.edge.';
    r.pop = struct('frac_on', D.frac_on.', 'slope_mean', D.slope_mean.', 'd_inf_rms', D.d_inf_rms.', ...
        'd_inf_mean', D.d_inf_mean.', 'route_diff', A.route_diff);
    r.structural = struct('K_struct_eig', as_eig(D.K_struct_eig_re, D.K_struct_eig_im), 'R_struct', A.R_struct, ...
        'K_theory_eig', as_eig(D.K_theory_eig_re, D.K_theory_eig_im), 'R_theory', A.R_theory, ...
        'has_outlier', logical(A.has_outlier));
    n_ex = numel(r.exact_states);
    exact = cell(1, n_ex); plane = cell(1, n_ex);
    for q = 1:n_ex
        E = h5_group_datasets(file, sprintf('%s/checks/%d', g, q - 1));
        exact{q} = struct('abscissa', E.scalars(3), 'z', as_eig(E.z_re, E.z_im), 'kind', E.kind, 'sigma', E.sigma, ...
            'eigd', E.eigd, 'dslow', E.dslow, 'exact_f', settings.exact_f, 'closed_diff', E.closed_diff.', ...
            'offdiag', E.offdiag.', 'state', E.scalars(1) + 1, 't', E.scalars(2));
        root = E.complex(3);
        if ~isnan(E.complex(3)) || ~isnan(E.complex(4)); root = complex(E.complex(3), E.complex(4)); end
        plane{q} = struct('state', E.scalars(1) + 1, 't', E.scalars(2), 'lam', single(as_eig(E.lam_re, E.lam_im)), ...
            'abscissa', E.scalars(3), 'R', single(E.R_plane), 'R_inf', E.scalars(4), 'edge', E.scalars(5), ...
            'cont', complex(E.complex(1), E.complex(2)), 'root', root, 'K_inf1', complex(E.complex(5), E.complex(6)));
    end
    r.exact = [exact{:}];
    r.plane = [plane{:}];
    r.single = [];
    if r.has_slow
        single_rows = cell(1, 3);
        for p = 1:3
            sg = sprintf('%s/single/%d', g, p - 1);
            P = h5_group_attrs(file, sg);
            S = h5_group_datasets(file, sg);
            neuron = NaN;
            if P.neuron >= 0; neuron = P.neuron + 1; end
            Gs = complex(S.G_re, S.G_im);
            one = struct('label', P.label, 'type', P.type + 1, 'neuron', neuron, 'slope', S.scalars(1), ...
                'rate', S.scalars(2), 'F', S.scalars(3), 'G', by_mode(modes, @(m) Gs(m, :)), ...
                'G0', by_mode(modes, @(m) S.G0(m)), 'max_diff', S.scalars(4), 'summary', struct());
            if ~isnan(neuron)
                for m = 1:numel(modes)
                    for c = 1:numel(SUMMARY_ORDER)
                        one.summary.(modes{m}).(SUMMARY_ORDER{c}) = S.summary(m, strcmp(SUMMARY, SUMMARY_ORDER{c}));
                    end
                end
            end
            single_rows{p} = one;
        end
        r.single = [single_rows{:}];
    end
    r.seconds = struct('curves', A.seconds(1), 'plane', A.seconds(2), 'exact', A.seconds(3), 'single', A.seconds(4), ...
        'all', A.seconds(5));
    if isfield(D, 'R_loop_both')
        % A dendritic time constant per neuron: the loop gain (fresp_run_one, item 9).
        r.R_loop = struct('both', D.R_loop_both, 'sfa', D.R_loop_sfa, 'std', D.R_loop_std);
        r.K_loop = permute(complex(D.K_loop_re, D.K_loop_im), [3 2 1]);
        r.tau_d_vector = D.tau_d_vector(:);
    end
    rows{k} = r;
end
runs = [rows{:}];

names = rust_import_text_list(G.matched);
rows = cell(1, numel(names));
for k = 1:numel(names)
    g = ['/matched/' names{k}];
    A = h5_group_attrs(file, g);
    D = h5_group_datasets(file, g);
    Gm = single(complex(D.G_re, D.G_im));                    % [mode][neuron][frequency]
    n_e = size(Gm, 2);
    rows{k} = struct('r0', A.r0, 'f', settings.f_single, 'F', D.F, ...
        'G', by_mode(modes, @(m) reshape(Gm(m, :, :), n_e, [])), 'G0', by_mode(modes, @(m) D.G0(m, :).'), ...
        'network', A.network, 'condition', A.condition, 'seed', A.seed.');
end
matched = [rows{:}];
if isempty(matched); matched = struct([]); end

out_dir = fullfile(run_dir, FOLDER);
if ~isfolder(out_dir); mkdir(out_dir); end
save(fullfile(out_dir, FILE), 'settings', 'runs', 'matched', '-v7.3');
files = {[FOLDER '/' FILE]};
end

%% ------------------------------------------------------------------------
function z = as_eig(re, im)
% An output of eig: real where every imaginary part is zero.
if any(im(:)); z = complex(re, im); else; z = re; end
end

function s = by_mode(modes, value)
% A struct with one field per mode (both, sfa, std), in the crate's order.
s = struct();
for m = 1:numel(modes); s.(modes{m}) = value(m); end
end
