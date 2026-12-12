function mustBeStateVector(x)
%MUSTBESTATEVECTOR Validate a single state or position/velocity vector.
%   Accepts a real, finite, nonempty numeric vector, row OR column. Reshaping
%   to the toolbox convention (states are COLUMN vectors) is the caller's job;
%   this function only validates, because a validator that silently changed
%   the orientation of its input would hide exactly the bug it is meant to
%   catch.
%
%   WHO IT IS FOR. No toolbox entry point calls it: gjToolbox.propagate
%   checks r0 and v0 itself, with its own identifier. It is offered for
%   callers who take a state vector in their own arguments blocks.
%
%   SYNTAX
%     gjToolbox.mustBeStateVector(x)
%     arguments, x double {gjToolbox.mustBeStateVector}, end
%
%   INPUTS
%     x   double  [n x 1]    State vector, SI units (m, m/s). A [1 x n] row
%                            is accepted as well.
%
%   OUTPUTS
%     (none) Returns silently if X is valid, throws otherwise.
%
%   ERRORS
%     gjToolbox:validator:stateVector   X is not a real, finite, nonempty vector.
%
%   ALGORITHM
%     Uses ALLFINITE (R2022b+), which short-circuits and allocates nothing,
%     rather than ALL(ISFINITE(X)) which materialises a logical array.
%
%   EXAMPLE
%     gjToolbox.mustBeStateVector([6878e3; 0; 0]);   % ok
%
%   See also GJTOOLBOX.MUSTBESTATEMATRIX, GJTOOLBOX.MUSTBEMONOTONICTIME.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-07-31 21:05 UTC by Claude Opus 5 (Anthropic).

if ~(isnumeric(x) && isreal(x) && ~isempty(x) && isvector(x) && allfinite(x))
    error('gjToolbox:validator:stateVector', ...
        ['State vector must be a real, finite, nonempty numeric vector ' ...
         '(row or column); got %s.'], gjToolbox.valueSummary(x));
end
end
