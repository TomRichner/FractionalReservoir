function files = rust_import_concept_examples(run_dir, h5_files)
%RUST_IMPORT_CONCEPT_EXAMPLES The crate's concept_examples stage as the file MATLAB's stage writes.
%
%   files = rust_import_concept_examples(run_dir, h5_files)
%
%   run_dir    the run folder
%   h5_files   the crate's file, absolute:
%              <run_dir>/concept_examples/concept_examples.h5
%   files      what was written, relative to run_dir:
%              concept_examples/concept_examples.mat
%
% Writes the four variables of run_concept_examples_stage (examples,
% gallery, settings, kicked; -v7), field for field as cx_load documents
% them, so that fig_main_roadmap, fig_supp3_connectivity_gallery and
% fig_supp7_grouped read an imported run as they read MATLAB's own.
%
% NOTHING IS COMPUTED HERE. Every number is the crate's; what changes is
% where it sits and how it is typed (h5_tree_read does all of it, by the
% lists below):
%   - matrices come back in MATLAB's dimension order;
%   - the pairs the crate writes for complex numbers (ev, K_eig_rate,
%     rightmost, lowrank_rate) are complex, and real where every imaginary
%     part is zero, as MATLAB's eig and arithmetic return them. An absent
%     low-rank addition is the crate's pair of NaN and MATLAB's NaN;
%   - neuron numbers and cell types count from 1 (the crate's count from 0:
%     INDEX below, the one change of a value, a convention like the
%     dimension order);
%   - t, the population rates, the seeds and the Lyapunov window are rows,
%     kick.idx too; everything else of one dimension is a column;
%   - lya and trace_kicked are logical;
%   - the lists are 1 x m struct arrays in the order of the crate's key
%     lists (an empty gallery and an absent kicked run are struct([]));
%   - settings.folder and settings.file are the names of what is written
%     here. settings.verbose (how much MATLAB's stage printed) has no
%     counterpart and is left out; no figure reads it.
%
% What the crate's file has and MATLAB's has not (the group
% adaptation_diagram, the root attributes format, stage, generator, preset,
% model_class) is not imported.
%
% See also: import_rust_run, h5_tree_read, cx_load, run_concept_examples_stage

arguments
    run_dir (1,:) char
    h5_files (1,:) cell
end
FOLDER = 'concept_examples';
FILE = 'concept_examples.mat';
COMPLEX = {'/(ev|K_eig_rate|rightmost|lowrank_rate)$'};
ROW = {'/(t|rate_E|rate_I|seed|lya_interval)$', '^seed$', '^kicked/kick/idx$'};
INDEX = {'/(trace_idx|trace_type)$', '/sample/(idx|type)$', '^kicked/kick/idx$'};
LOGICAL = {'^lya$', '^kicked/trace_kicked$'};
% The fields of MATLAB's records, in MATLAB's order (run_concept_examples_stage).
STRUCTURE = {'key', 'name', 'label', 'target', 'level_of_chaos', 'seed', 'n', 'n_E', 'n_I', 'alpha', 'tau_d', 'ev', ...
    'center', 'R_struct', 'R_rate', 'R_theory_rate', 'rightmost', 'mu', 's2', 'density', 'nz_mean', 'nz_sd', ...
    'K_struct', 'K_eig_rate', 'lowrank_rate', 'sample', 'added_part'};
SAMPLE = {'W', 'idx', 'type', 'density', 'density_all', 'block_mean', 'block_sd', 'seed'};
ADDED = {'kind', 'W', 'base_W', 'delta_mu', 'max_abs'};
RUN = {'t', 'trace_idx', 'trace_type', 'x_trace', 'rate_trace', 'S_c_trace', 'S_a', 'activation', 'rate_E', 'rate_I', ...
    'mean_rate_E', 'mean_rate_I', 'frac_floor', 'frac_ceiling', 'x_sd', 'LLE', 'lya_interval'};
KICK = {'t_on', 'duration', 'amplitude', 'fraction', 'seed', 'idx', 'n_E', 'n_I'};
SETTINGS = {'seed', 'T', 'dt_sample', 'n_trace', 'lya', 'lya_from', 'n_image', 'image_seed', 'fs', 'n_override', ...
    'kick_example', 'kick_t', 'kick_duration', 'kick_amplitude', 'kick_fraction', 'kick_seed', 'ode_solver'};

R = h5_tree_read(h5_files{1}, '/', 'complex', COMPLEX, 'row', ROW, 'index', INDEX, 'logical', LOGICAL);

examples = network_list(R, 'examples', [STRUCTURE, RUN], SAMPLE, ADDED);
gallery = network_list(R, 'gallery', STRUCTURE, SAMPLE, ADDED);
if isempty(examples)
    error('rust_import_concept_examples:NoExamples', '%s holds no example.', h5_files{1});
end

kicked = struct([]);
if isfield(R, 'kicked')
    K = R.kicked;
    K.kick = take(K.kick, KICK, 'kicked/kick');
    kicked = take(K, [{'key', 'name', 'label', 'level_of_chaos', 'seed', 'n', 'kick'}, RUN, {'trace_kicked'}], 'kicked');
end

settings = take(R, SETTINGS, 'the root attributes');
settings.folder = FOLDER;
settings.file = FILE;
settings.preset_name = R.preset_name;
settings.condition = R.condition;

out_dir = fullfile(run_dir, FOLDER);
if ~isfolder(out_dir); mkdir(out_dir); end
save(fullfile(out_dir, FILE), 'examples', 'gallery', 'settings', 'kicked', '-v7');
files = {[FOLDER '/' FILE]};
end

%% ------------------------------------------------------------------------
function L = network_list(R, which, fields, sample_fields, added_fields)
% The groups of one list as a 1 x m struct array, in the order of the
% crate's key list (the root attribute, joined by commas); struct([]) for
% an empty list.
L = struct([]);
keys = {};
attr = [which '_attr'];                      % the attribute beside the group of the same name
if isfield(R, attr) && ~isempty(R.(attr)); keys = strsplit(R.(attr), ','); end
if isfield(R, which) && ~isstruct(R.(which)) && ~isempty(R.(which)); keys = strsplit(R.(which), ','); end
if isempty(keys); return; end
rows = cell(1, numel(keys));
for k = 1:numel(keys)
    g = R.(which).(keys{k});
    g.sample = take(g.sample, sample_fields, [which '/' keys{k} '/sample']);
    g.added_part = take(g.added_part, added_fields, [which '/' keys{k} '/added_part']);
    if all(isnan(g.lowrank_rate)); g.lowrank_rate = NaN; end       % nothing added: the crate's pair of NaN
    rows{k} = take(g, fields, [which '/' keys{k}]);
end
L = [rows{:}];
end

function s = take(g, fields, where)
% The named fields of g, in that order; an error names what the crate's
% file lacks.
missing = fields(~isfield(g, fields));
if ~isempty(missing)
    error('rust_import_concept_examples:Missing', ['The crate''s file lacks %s in %s: it was written by a crate ' ...
        'older than this importer.'], strjoin(missing, ', '), where);
end
s = struct();
for k = 1:numel(fields)
    s.(fields{k}) = g.(fields{k});
end
end
