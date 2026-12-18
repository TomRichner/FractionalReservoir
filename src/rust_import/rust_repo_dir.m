function [repo, bin] = rust_repo_dir()
%RUST_REPO_DIR Where the Rust crate (FractionalReservoirRust) and its binary are on this machine, or '' for either.
%
%   [repo, bin] = rust_repo_dir()
%
%   repo   the environment variable FRACRES_RUST_REPO, else the folder
%          FractionalReservoirRust beside this repository's MAIN checkout
%          (a git worktree elsewhere finds the same one); '' when neither
%          is a folder
%   bin    the environment variable FRACRES_BIN, else
%          <repo>/target/release/fracres (fracres.exe on Windows); '' when
%          that file does not exist
%
% Nothing here needs the crate: the importer reads run folders, and its
% tests read stored copies of the crate's files. A test that finds the
% binary runs it instead, so that a stored copy cannot go stale unseen.
%
% See also: make_rust_import_reference, test_rust_import_concept_examples

repo = getenv('FRACRES_RUST_REPO');
if isempty(repo)
    root = fileparts(which('setup_paths'));
    main = root;
    [status, common] = system(sprintf('git -C "%s" rev-parse --path-format=absolute --git-common-dir', root));
    if status == 0; main = fileparts(strtrim(common)); end
    repo = fullfile(fileparts(main), 'FractionalReservoirRust');
end
if ~isfolder(repo); repo = ''; end
bin = getenv('FRACRES_BIN');
if isempty(bin) && ~isempty(repo)
    bin = fullfile(repo, 'target', 'release', 'fracres');
    if ispc; bin = [bin '.exe']; end
end
if ~isfile(bin); bin = ''; end
end
