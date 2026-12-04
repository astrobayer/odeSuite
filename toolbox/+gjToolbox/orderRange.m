function [kMin, kMax] = orderRange()
%ORDERRANGE Return the supported Gauss-Jackson order range.
%   Single point of access for the order limits, which appear in the option
%   validator, in the coefficient generator and in the coefficient tables.
%   The ceiling is NOT a taste decision: exact coefficient generation runs in
%   int64 rational arithmetic (project decision Q7, no Symbolic Toolbox), and
%   the widest exact coefficient is 59 bits at order 14 against the 63 a
%   signed 64-bit integer holds, rising to 65 bits at order 15, which must
%   ERROR rather than silently overflow.
%
%   THE LIMIT IS A PROPERTY OF THE ANSWER, NOT OF THE METHOD. Measured
%   2026-08-20: the peak intermediate of the derivation equals the peak of
%   the final coefficients, so no better pivoting and no different basis can
%   raise it - the numbers themselves do not fit. Order 14 is in any case far
%   past practical need: POD runs at order 8 to 12 and the stability region
%   shrinks as the order grows.
%
%   SYNTAX
%     lim          = gjToolbox.orderRange()
%     [kMin, kMax] = gjToolbox.orderRange()
%
%   INPUTS
%     (none)
%
%   OUTPUTS
%     With TWO outputs:
%     kMin  double  [1 x 1]  Lowest supported order, 2 (dimensionless).
%     kMax  double  [1 x 1]  Highest supported order, 14 (dimensionless).
%     With ONE output (or none):
%     lim   double  [1 x 2]  [kMin kMax] = [2 14]. The output's class is the
%                            same but its SIZE depends on nargout, so
%                            k = gjToolbox.orderRange() is [2 14], not 2.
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
%   See also GJTOOLBOX.MUSTBEORDER.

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
