function args = stage_tau_d_args(spread, who)
% STAGE_TAU_D_ARGS The model arguments of a stage's 'tau_d_spread' option: none when it is off.
%
%   args = STAGE_TAU_D_ARGS(spread, who)
%
% spread is the 'tau_d_spread' option an opened stage was given
% (tau_d_spread_stage_table). Empty or all zeros means off: args is {} and
% the stage builds its network with the arguments it always used, so its
% results are what they were, to the bit. Otherwise args is
% {'tau_d_spread', spread}, appended to the model's arguments; spread must
% be a finite nonnegative real scalar or row (one value per cell type; the
% class checks the count). who names the caller for the error identifier
% (<who>:BadTauDSpread).
%
% The realized values are the model's tau_d_vector after build(), n x 1 in
% network order; a stage that takes the option saves them with its results
% when the option is on, and nothing more when it is off.
%
% See also: bundle_tau_d_spread, stage_fs, stage_solver
args = {};
if isempty(spread); return; end
if ~(isnumeric(spread) && isreal(spread) && isvector(spread) && all(isfinite(spread)) && all(spread >= 0))
    error([who ':BadTauDSpread'], ...
        'tau_d_spread must be empty (off), or a finite nonnegative scalar or one value per cell type.');
end
if ~any(spread > 0); return; end
args = {'tau_d_spread', reshape(double(spread), 1, [])};
end
