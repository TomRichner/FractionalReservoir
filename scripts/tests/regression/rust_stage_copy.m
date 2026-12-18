function [stage, cleanup] = rust_stage_copy(name, edits)
%RUST_STAGE_COPY A copy of a stage function with one-line edits, for a reference MATLAB's stage cannot be asked for by its arguments.
%
%   [stage, cleanup] = rust_stage_copy('run_paper_illustrations', edits)
%   out = stage(args{:});
%   clear cleanup                     % removes the copy and its folder
%
%   name     a function on the path (its file is read, not changed)
%   edits    m x 2 cell {old, new}: each OLD must occur EXACTLY ONCE in the
%            file, and is replaced by NEW. Anything else fails, naming the
%            line: the stage has changed and the edits are to be looked at
%            again (this is how a copy is kept honest)
%   stage    a handle to the copy, which has a name of its own (the
%            function line is renamed; nothing else of the file moves)
%   cleanup  an onCleanup that takes the copy's folder off the path and
%            deletes it
%
% Some stages take no sizes (paper_illustrations' network is the preset's
% and its run starts at -15 s; numerics takes its run lengths from its
% run-mode table): their tiny references run a copy with the lines that
% fix those replaced, everything else being MATLAB's stage. The callers
% (make_rust_import_reference: run_paper_illustrations, run_numerics) list
% their edits and say why each; the crate's export_stage_numerics.m makes
% the same copy of run_numerics_verification for its cases at other sizes.
%
% See also: make_rust_import_reference

arguments
    name (1,:) char
    edits (:, 2) cell
end
file = which(name);
if isempty(file)
    error('rust_stage_copy:NotFound', 'No function %s on the path.', name);
end
text = fileread(file);
copy_name = sprintf('rsc_%s_%d_%s', name, feature('getpid'), char(datetime('now', 'Format', 'HHmmssSSS')));
copy_name = copy_name(1:min(end, namelengthmax));
first = regexp(text, '^\s*function[^\n]*', 'match', 'once');
if isempty(first) || numel(strfind(first, [name '('])) ~= 1
    error('rust_stage_copy:Header', 'The first line of %s does not declare the function %s.', file, name);
end
text = [strrep(first, [name '('], [copy_name '(']), text(numel(first) + 1:end)];
for e = 1:size(edits, 1)
    found = numel(strfind(text, edits{e, 1}));
    if found ~= 1
        error('rust_stage_copy:StageChanged', ['The line "%s" occurs %d times in %s, not once: the stage has changed, ' ...
            'and the edits of its reference have to be looked at again.'], edits{e, 1}, found, file);
    end
    text = strrep(text, edits{e, 1}, edits{e, 2});
end
work = tempname;
mkdir(work);
fid = fopen(fullfile(work, [copy_name '.m']), 'w');
fwrite(fid, text);
fclose(fid);
addpath(work);
stage = str2func(copy_name);
cleanup = onCleanup(@() remove(work));
end

function remove(work)
rmpath(work);
rmdir(work, 's');
end
