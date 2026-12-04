function mustBeMonotonicTime(t)
%MUSTBEMONOTONICTIME Validate a strictly monotonic vector of time offsets.
%   Accepts a real, finite, nonempty vector that is strictly increasing or
%   strictly decreasing; a decreasing vector is legal and means backward
%   integration. A scalar is accepted as trivially monotonic. Times are
%   OFFSETS IN SI SECONDS from a TAI epoch (project decision Q5): this
%   toolbox never applies a leap second and never converts a time scale.
%
%   WHO IT IS FOR. No toolbox entry point calls it: gjToolbox.propagate
%   validates its two-element tspan itself, with its own identifier. It is
%   offered for callers who take a time vector in their own arguments
%   blocks.
%
%   SYNTAX
%     gjToolbox.mustBeMonotonicTime(t)
%     arguments, t double {gjToolbox.mustBeMonotonicTime}, end
%
%   INPUTS
%     t   double  [1 x N]    Time offsets from the TAI epoch, seconds. A
%                            [N x 1] column is accepted as well.
%
%   OUTPUTS
%     (none) Returns silently if T is valid, throws otherwise.
%
%   ERRORS
%     gjToolbox:validator:monotonicTime   T is not a real, finite, nonempty vector,
%                                  or it is not strictly monotonic.
%
%   ALGORITHM
%     One DIFF and two ALL. DIFF allocates an N-1 vector; this validator runs
%     per call, never per step, so that is deliberate and cheap.
%
%   EXAMPLE
%     gjToolbox.mustBeMonotonicTime([0 60 120]);    % ok
%     gjToolbox.mustBeMonotonicTime([0 -60 -120]);  % ok, backward arc
%
%   See also GJTOOLBOX.MUSTBESTEPSIZE.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-07-31 21:05 UTC by Claude Opus 5 (Anthropic).

if ~(isnumeric(t) && isreal(t) && ~isempty(t) && isvector(t) && allfinite(t))
    error('gjToolbox:validator:monotonicTime', ...
        'Time vector must be real, finite, nonempty and a vector; got %s.', ...
        gjToolbox.valueSummary(t));
end

if ~isscalar(t)
    d = diff(t(:));
    if ~(all(d > 0) || all(d < 0))
        bad = find(sign(d) ~= sign(d(1)) | d == 0, 1) + 1;
        error('gjToolbox:validator:monotonicTime', ...
            ['Time vector must be strictly monotonic (increasing, or ' ...
             'decreasing for a backward arc); it breaks at index %d of %d.'], ...
            bad, numel(t));
    end
end
end
