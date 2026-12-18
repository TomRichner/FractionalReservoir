function files = rust_import_ied_stim_blocks(run_dir, h5_files)
%RUST_IMPORT_IED_STIM_BLOCKS The crate's ied_stim_blocks stage as the files MATLAB's ied_stim_blocks writes.
%
%   files = rust_import_ied_stim_blocks(run_dir, h5_files)
%
%   run_dir    the run folder: a run of the STIMULATION bundle (fracres
%              bundle --stages ied_stim_blocks,burst_mode), which is
%              MATLAB's cfg.run_dir of ied_stim_config
%   h5_files   the crate's file, absolute:
%              <run_dir>/ied_stim_blocks/ied_stim_blocks.h5
%   files      what was written, relative to run_dir
%
% Writes what ied_stim_blocks('data_dir', run_dir, ...) leaves in the run
% folder's ROOT, so that ied_stim_figures, fig_ied_stim_blocks and
% fig_supp10_grouped read an imported run as they read MATLAB's:
%   summary.mat        rows, the table of the blocks (one row per block,
%                      block after block, the networks within a block; psd
%                      and psd_f cell columns of 1 x n_f rows; stim
%                      logical), and opts, the stage's arguments
%   summary.csv        rows without psd and psd_f (writetable, as there)
%   run_settings.mat   settings: the arguments ied_stim_blocks records
%   seed%03d_block%d.mat   one per block (-v7.3, as there): summary (its
%                      row), signals and cfg
%
% NOTHING IS COMPUTED HERE. Of what is not a copy of a dataset:
%   - signals.t, module_x, mean_x_E, mean_x_I are written for the blocks of
%     the EXAMPLE network only (the crate's signals/b<block>, single
%     precision, the whole analysed block): the figures read no other
%     network's (fig_ied_stim_blocks loads the first seed's blocks), and
%     the crate does not keep them (all 96 blocks of the paper's run would
%     be 230 MB). The other block files hold signals.events and
%     signals.groups.
%   - signals.events is MATLAB's [] (0 x 0) for a block without events, as
%     [det.events.time] of an empty struct array is; signals.groups is the
%     crate's networks/groups, counted from 1.
%   - psd_f is the crate's one row of frequencies, put in every row's cell
%     (MATLAB keeps each block's, which are the same: one rate).
%   - cfg is MATLAB's own ied_base_config() with fs, seed, noise_seed and
%     duration set per block from the crate's file, as ied_stim_blocks sets
%     them. The crate states the network's n, groups, topology, noise and
%     warm-up; they are checked against ied_base_config here, and a file of
%     another network is refused. The other constants of the frozen network
%     are ied_base_config's by that check (the crate's IedConfig::default
%     is a port of it).
%   - opts.data_dir is run_dir, opts.overwrite false (properties of the
%     call); rows.seconds the crate's wall time of each block.
%
% See also: import_rust_run, rust_ied_stim_cfg, ied_stim_blocks, fig_ied_stim_blocks

arguments
    run_dir (1,:) char
    h5_files (1,:) cell
end
file = h5_files{1};
A = h5_group_attrs(file, '/');
base = ied_base_config();
for f = {'n', 'groups', 'topology', 'noise', 'warmup'}
    if ~isequal(A.(f{1}), base.(f{1}))
        error('rust_import_ied_stim_blocks:Network', ['The crate''s file is of a network with %s = %s; ' ...
            'ied_base_config has %s. The importer writes the block files'' cfg from ied_base_config.'], ...
            f{1}, mat2str(A.(f{1})), mat2str(base.(f{1})));
    end
end
D = h5_group_datasets(file, '/blocks');
N = h5_tree_read(file, '/networks', 'index', {'^groups$'});
n_rows = numel(D.seed);

%% summary.mat: rows and opts
rows = table(D.seed, D.block, logical(D.stim), D.amplitude, D.noise_seed, D.block_len, D.event_count, ...
    D.events_per_min, D.mean_rate, D.sfa_feedback, D.depression, D.seconds, ...
    'VariableNames', {'seed', 'block', 'stim', 'amplitude', 'noise_seed', 'block_len', 'event_count', ...
    'events_per_min', 'mean_rate', 'sfa_feedback', 'depression', 'seconds'});
rows.psd = mat2cell(D.psd, ones(n_rows, 1), size(D.psd, 2));
rows.psd_f = repmat({reshape(D.psd_f, 1, [])}, n_rows, 1);
opts = struct('data_dir', run_dir, 'seeds', reshape(A.seeds, 1, []), 'amplitude', A.amplitude, 'n_no', A.n_no, ...
    'n_stim', A.n_stim, 'block_len', A.block_len, 'settle', A.settle, 'fs', A.fs, 'overwrite', false);
save(fullfile(run_dir, 'summary.mat'), 'rows', 'opts');
writetable(removevars(rows, {'psd', 'psd_f'}), fullfile(run_dir, 'summary.csv'));
settings = rmfield(opts, {'data_dir', 'overwrite'}); %#ok<NASGU>
save(fullfile(run_dir, 'run_settings.mat'), 'settings');
files = {'summary.mat', 'summary.csv', 'run_settings.mat'};

%% One file per block
kept = struct();
if h5_has_group(file, '/signals')
    S = h5_tree_read(file, '/signals', 'row', {'(^|/)(t|mean_x_E|mean_x_I)$'});
    kept = S;
end
example = NaN;
if isfield(kept, 'seed'); example = kept.seed; end
offset = D.events_offset;
seeds = reshape(A.seeds, 1, []);
for k = 1:n_rows
    seed = D.seed(k); b = D.block(k);
    summary = rows(k, :); %#ok<NASGU>
    ev = reshape(D.events(offset(k) + 1:offset(k + 1)), 1, []);
    if isempty(ev); ev = []; end
    groups = reshape(N.groups(seeds == seed, :), [], 1);
    name = sprintf('b%d', b);
    if seed == example && isfield(kept, name)
        sig = kept.(name);
        signals = struct('t', sig.t, 'module_x', sig.module_x, 'mean_x_E', sig.mean_x_E, ...
            'mean_x_I', sig.mean_x_I, 'events', ev, 'groups', groups); %#ok<NASGU>
    else
        signals = struct('events', ev, 'groups', groups); %#ok<NASGU>
    end
    cfg = base;
    cfg.fs = A.fs;
    cfg.seed = seed;
    cfg.noise_seed = D.noise_seed(k);
    cfg.duration = A.duration; %#ok<STRNU>
    out = sprintf('seed%03d_block%d.mat', seed, b);
    save(fullfile(run_dir, out), 'summary', 'signals', 'cfg', '-v7.3');
    files{end + 1} = out; %#ok<AGROW>
end
end

function tf = h5_has_group(file, group)
tf = true;
try
    h5info(file, group);
catch
    tf = false;
end
end
