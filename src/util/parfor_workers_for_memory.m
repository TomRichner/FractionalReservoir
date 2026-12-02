function [m, note] = parfor_workers_for_memory(gb_per_job, pool, opts)
% PARFOR_WORKERS_FOR_MEMORY How many jobs of a parfor may run at once so the machine keeps a reserve of free RAM.
%
%   m = PARFOR_WORKERS_FOR_MEMORY(gb_per_job, pool)
%   [m, note] = PARFOR_WORKERS_FOR_MEMORY(gb_per_job, pool, 'reserve_fraction', 0.25)
%
%   gb_per_job  what one job adds to an idle pool worker at its peak, in GiB
%               (the stage's own estimate, from a measurement it documents)
%   pool        the pool the parfor will use (pool_ensure), or [] for none
%   m           the second argument for parfor (k = 1:n, m): at least 1, at
%               most pool.NumWorkers; 0 when there is no pool (parfor then
%               runs in the client, as it would without the cap)
%   note        one line for the stage's transcript: the cap and why
%
% THE RULE. Available physical memory now (it already counts the idle pool
% workers, the client and every other process on the machine), less a
% reserve of reserve_fraction of the machine's total RAM, divided by the
% memory of one job: m = floor((available - reserve) / gb_per_job). With
% the default 0.25 on the 63.4 GB workstation the machine is kept at or
% below about 48 GB in use while the parfor runs, whatever else is
% running when it starts.
%
% WHY (FD-054). The pool budget counts workers, not memory, and on
% 2026-11-22 the dc_lle stage's twelve workers held 7.25 GB each, 87 GB on
% a 63 GB machine: the run paged for half an hour. A stage whose jobs are
% large calls this before its parfor. The cap changes nothing a job
% computes: every job seeds its own model and runs on a pool worker as
% before; only how many run side by side changes.
%
% The `memory` function exists on Windows only; elsewhere the pool size is
% used unchanged and the note says so.
%
% See also: run_dc_lle_analysis, ied_stim_blocks, run_outlier_spectra_stage
arguments
    gb_per_job (1,1) double {mustBePositive}
    pool
    opts.reserve_fraction (1,1) double {mustBeNonnegative, mustBeLessThan(opts.reserve_fraction, 1)} = 0.25
end
if isempty(pool)
    m = 0;
    note = 'no pool: the jobs run in the client, one at a time';
    return
end
m = pool.NumWorkers;
try
    [~, sys] = memory;
    total_gb = sys.PhysicalMemory.Total / 2^30;
    avail_gb = sys.PhysicalMemory.Available / 2^30;
catch
    note = sprintf('%d at once (the pool; no RAM query on this platform)', m);
    return
end
reserve_gb = opts.reserve_fraction * total_gb;
fit = floor((avail_gb - reserve_gb) / gb_per_job);
m = max(1, min(m, fit));
note = sprintf(['%d at once of a pool of %d (%.1f GiB a job; %.1f GiB available, ' ...
    '%.1f kept free of %.1f)'], m, pool.NumWorkers, gb_per_job, avail_gb, reserve_gb, total_gb);
end
