function started = rust_import_started(R, h5_file)
%RUST_IMPORT_STARTED When the crate's stage began, as the datetime MATLAB's stage would have taken at its start.
%
%   started = rust_import_started(R, h5_file)
%
%   R         the root of a stage file (h5_tree_read)
%   h5_file   that file
%   started   datetime without a time zone, in this machine's local time:
%             the root attribute fracres_started (seconds since 1970, which
%             the crate stamps on every stage file); for a file without one
%             (written outside fracres stage or bundle), the time the file
%             was last written
%
% A retyping of what the crate recorded, used where MATLAB's stage names a
% folder by its start time (ParamSpaceAnalysis2.run).
%
% See also: rust_import_psa, rust_import_sweeps

arguments
    R (1,1) struct
    h5_file (1,:) char
end
if isfield(R, 'fracres_started') && isfinite(R.fracres_started) && R.fracres_started > 0
    started = datetime(R.fracres_started, 'ConvertFrom', 'posixtime', 'TimeZone', 'local');
    started.TimeZone = '';
else
    d = dir(h5_file);
    started = datetime(d.datenum, 'ConvertFrom', 'datenum');
end
end
