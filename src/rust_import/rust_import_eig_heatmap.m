function files = rust_import_eig_heatmap(run_dir, h5_files)
%RUST_IMPORT_EIG_HEATMAP The crate's eig_heatmap stage as the file MATLAB's stage writes.
%
%   files = rust_import_eig_heatmap(run_dir, h5_files)
%
%   run_dir    the run folder
%   h5_files   the crate's file, absolute: <run_dir>/eig_heatmap/eig_heatmap.h5
%   files      what was written, relative to run_dir:
%              eig_heatmap/eig_heatmap_data.mat
%
% Writes the variables of run_eig_heatmap (-v7.3, as the stage saves them),
% field for field, so that draw_margin_and_gain (Figure 5 E) and the
% appendix figures read an imported run as they read MATLAB's own.
%
% NOTHING IS COMPUTED HERE. Every number is the crate's; what changes is
% where it sits and how it is typed:
%   - examples is a 1 x m struct array in the order of the crate's root
%     attribute examples (the crate's groups are named by label, which is
%     not a field name); the top-level variables are the reference
%     example's, as MATLAB saves them;
%   - a state's eigenvalues, the crate's [state][eigenvalue] pair, are one
%     column with the states one after another (MATLAB's evals(:)),
%     complex, and real where every imaginary part is zero, as eig returns
%     them;
%   - lya_by_cond{i} is the struct of lya_summary: the crate's 20 numbers
%     by the names of its root attribute lya_measures, then the leading
%     local rate and the starts of its intervals;
%   - mu_tilde_relative, which the crate writes [post][pre] row by row, is
%     C x C; overrides is struct('mu_EE_relative', v) where the crate
%     states the example's override, else struct() (settings.
%     example_overrides the same);
%   - a non-finite number the crate writes as text ('NaN') is the number;
%   - condition_titles is the stage's own display text, looked up by name
%     (rust_import_condition_titles; the stage's local function pretty).
%
% WHAT THE CRATE HAS AND MATLAB'S FILE NOT (the margins and their
% percentiles, the sampled rows, n_state, K_used, seconds) is not imported.
%
% See also: import_rust_run, h5_group_attrs, h5_group_datasets, run_eig_heatmap

arguments
    run_dir (1,:) char
    h5_files (1,:) cell
end
FOLDER = 'eig_heatmap';
FILE = 'eig_heatmap_data.mat';
file = h5_files{1};
G = h5_group_attrs(file, '/');
cond_names = rust_import_text_list(G.conditions);
labels = rust_import_text_list(G.examples);
measures = rust_import_text_list(G.lya_measures);
n_cond = numel(cond_names);
% A run with a dendritic time constant per neuron (the plan's tau_d_spread,
% the bundle's cfg.tau_d_spread): MATLAB's stage then saves the realized
% values per condition and the setting, and nothing of either otherwise.
with_tau_d = isfield(G, 'tau_d_spread');

rows = cell(1, numel(labels));
for e = 1:numel(labels)
    A = h5_group_attrs(file, ['/' labels{e}]);
    x = struct('label', A.label, 'overrides', struct(), 'mu_tilde_relative', [], 'n', A.n, ...
        'evals_by_cond', {cell(1, n_cond)}, 'lle_by_cond', nan(1, n_cond), 'mean_rate_by_cond', nan(1, n_cond), ...
        'B_E_by_cond', nan(1, n_cond), 'lya_by_cond', {cell(1, n_cond)}, 'num_abscissa_by_cond', {cell(1, n_cond)}, ...
        'spec_abscissa_by_cond', {cell(1, n_cond)}, 'J_times_by_cond', {cell(1, n_cond)});
    if isfield(A, 'override_mu_EE_relative'); x.overrides = struct('mu_EE_relative', A.override_mu_EE_relative); end
    C = round(sqrt(numel(A.mu_tilde_relative)));
    x.mu_tilde_relative = reshape(A.mu_tilde_relative, C, C).';
    for i = 1:n_cond
        g = ['/' labels{e} '/' cond_names{i}];
        a = h5_group_attrs(file, g);
        D = h5_group_datasets(file, g);
        x.evals_by_cond{i} = as_eig(reshape(D.eig_re.', [], 1), reshape(D.eig_im.', [], 1));
        x.lle_by_cond(i) = number(a.lle);
        x.mean_rate_by_cond(i) = a.mean_rate;
        x.B_E_by_cond(i) = a.weight_balance;
        lya = cell2struct(num2cell(D.lya(:)), measures(:), 1);
        lya.local_rate_lead = D.lead_rate;
        lya.t_lya_lead = D.lead_t;
        x.lya_by_cond{i} = lya;
        x.num_abscissa_by_cond{i} = D.num_abscissa;
        x.spec_abscissa_by_cond{i} = D.spec_abscissa;
        x.J_times_by_cond{i} = D.t;
        if with_tau_d; x.tau_d_by_cond{i} = D.tau_d; end
    end
    rows{e} = x;
end
examples = [rows{:}];

ref = examples(strcmp({examples.label}, G.reference));
evals_by_cond = ref.evals_by_cond; %#ok<NASGU>
condition_titles = rust_import_condition_titles(cond_names, 'manuscript_style'); %#ok<NASGU>
lle_by_cond = ref.lle_by_cond; %#ok<NASGU>
lya_by_cond = ref.lya_by_cond; %#ok<NASGU>
num_abscissa_by_cond = ref.num_abscissa_by_cond; %#ok<NASGU>
spec_abscissa_by_cond = ref.spec_abscissa_by_cond; %#ok<NASGU>
J_times_by_cond = ref.J_times_by_cond; %#ok<NASGU>
lle_window = G.lle_window;
lya_T_interval = G.lya_T_interval.';
settings = struct('preset_name', G.preset_name, 'run_mode', G.fracres_mode, 'T_range', [0 G.T], 'fs', G.fs, ...
    'n_samples', G.n_samples, 'lle_window', lle_window, 'lya_T_interval', lya_T_interval, ...
    'model_class', G.model_class, 'level_of_chaos', G.level_of_chaos, 'n', ref.n, 'ode_solver', G.ode_solver, ...
    'lya_method', G.lya_method, 'examples', {{examples.label}}, 'example_overrides', {{examples.overrides}}, ...
    'n_examples_override', G.n_examples_override, 'n_samples_examples', G.n_samples_examples);
saved = {'evals_by_cond', 'condition_titles', 'cond_names', 'lle_by_cond', 'lya_by_cond', ...
    'num_abscissa_by_cond', 'spec_abscissa_by_cond', 'J_times_by_cond', 'lle_window', 'lya_T_interval', ...
    'settings', 'examples'};
if with_tau_d
    settings.tau_d_spread = reshape(G.tau_d_spread, 1, []);
    tau_d_by_cond = ref.tau_d_by_cond; %#ok<NASGU>
    saved{end + 1} = 'tau_d_by_cond';
end

out_dir = fullfile(run_dir, FOLDER);
if ~isfolder(out_dir); mkdir(out_dir); end
save(fullfile(out_dir, FILE), saved{:}, '-v7.3');
files = {[FOLDER '/' FILE]};
end

%% ------------------------------------------------------------------------
function z = as_eig(re, im)
% An output of eig: real where every imaginary part is zero.
if any(im(:)); z = complex(re, im); else; z = re; end
end

function v = number(v)
% A number the crate writes as text when it is not finite ('NaN', 'inf').
if ischar(v); v = str2double(v); end
end
