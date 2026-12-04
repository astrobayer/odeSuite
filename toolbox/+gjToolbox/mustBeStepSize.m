function mustBeStepSize(h)
%MUSTBESTEPSIZE Validate a Gauss-Jackson step size.
%   Accepts a real, finite, nonzero scalar double. A NEGATIVE step size is
%   legal and means backward integration; zero is not, because the grid index
%   map k -> k*h would collapse. Integer and single types are rejected on
%   purpose: every time quantity in the toolbox is double, and an int32 step
%   would silently turn the node composition into integer arithmetic (design
%   rule R3).
%
%   WHO IT IS FOR. No toolbox entry point calls it: gjToolbox.Options
%   validates Step itself, with its own identifier. It is offered for
%   callers who take a step size in their own arguments blocks.
%
%   SYNTAX
%     gjToolbox.mustBeStepSize(h)
%     arguments, h (1,1) double {gjToolbox.mustBeStepSize}, end
%
%   INPUTS
%     h   double  [1 x 1]    Step size, seconds (TAI, project decision Q5).
%
%   OUTPUTS
%     (none) Returns silently if H is valid, throws otherwise.
%
%   ERRORS
%     gjToolbox:validator:stepSize   H is not a real, finite, nonzero scalar double.
%
%   ALGORITHM
%     One short-circuiting test; no allocation on the success path.
%
%   EXAMPLE
%     gjToolbox.mustBeStepSize(5);     % ok
%     gjToolbox.mustBeStepSize(-5);    % ok, backward integration
%
%   See also GJTOOLBOX.MUSTBEORDER, GJTOOLBOX.MUSTBEMONOTONICTIME.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-07-31 21:05 UTC by Claude Opus 5 (Anthropic).

if ~(isa(h, 'double') && isscalar(h) && isreal(h) && isfinite(h) && h ~= 0)
    error('gjToolbox:validator:stepSize', ...
        ['Step size must be a real, finite, nonzero scalar double; got %s. ' ...
         'Use a negative step for backward integration.'], ...
        gjToolbox.valueSummary(h));
end
end
