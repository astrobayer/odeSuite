function [kMin, kMax] = orderRange()
%ORDERRANGE Return the supported Gauss-Jackson order range.
%   Single point of access for the order limits, which appear in the option
%   validator, in the coefficient generator and in the coefficient tables.
%   The ceiling is NOT a taste decision: exact coefficient generation runs in
%   int64 rational arithmetic (project decision Q7, no Symbolic Toolbox), and
%   the measured bit budget of the monomial system is 56 bits at order 14 -
%   seven bits of headroom in a signed 64-bit integer - rising to 70 bits at
%   order 16, which must ERROR rather than silently overflow. Order 14 is
%   already far past practical need: POD runs at order 8 to 12 and the
%   stability region shrinks as the order grows.
%
%   SYNTAX
%     lim          = gjToolbox.orderRange()
%     [kMin, kMax] = gjToolbox.orderRange()
%
%   INPUTS
%     (none)
%
%   OUTPUTS
%     kMin  double  [1 x 1]  Lowest supported order, 2 (dimensionless).
%     kMax  double  [1 x 1]  Highest supported order, 14 (dimensionless).
%           double  [1 x 2]  With one output: [kMin kMax].
%
%   ERRORS
%     (none)
%
%   ALGORITHM
%     Constant. Both even and odd orders in [kMin, kMax] are supported; for
%     odd orders the stencil carries its extra node on the trailing side
%     (project decision Q6).
%
%   EXAMPLE
%     [kMin, kMax] = gjToolbox.orderRange();
%     orders = kMin:kMax;
%
%   See also GJ.UTIL.MUSTBEORDER.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-07-31 21:05 UTC by Claude Opus 5 (Anthropic).

lo = 2;
hi = 14;
if nargout <= 1
    kMin = [lo hi];
else
    kMin = lo;
    kMax = hi;
end
end
