function mustBeOrder(k)
%MUSTBEORDER Validate a Gauss-Jackson integration order.
%   Accepts an integer-valued scalar in [2, 14], even or odd. The limits are
%   duplicated here as literals rather than fetched from gjToolbox.orderRange so
%   that no function call happens inside an arguments block; a [PROPERTY] test
%   asserts that the two agree, which keeps gjToolbox.orderRange the single
%   source of truth without paying for it at validation time.
%
%   SYNTAX
%     gjToolbox.mustBeOrder(k)
%     arguments, k (1,1) double {gjToolbox.mustBeOrder}, end
%
%   INPUTS
%     k   double  [1 x 1]    Integration order, dimensionless.
%
%   OUTPUTS
%     (none) Returns silently if K is valid, throws otherwise.
%
%   ERRORS
%     gjToolbox:validator:order   K is not an integer in [2, 14].
%
%   ALGORITHM
%     The ceiling is exact-arithmetic capacity, not taste: coefficients are
%     generated in int64 rational arithmetic (project decision Q7).
%
%     MEASURED, 2026-08-20, and it is a property of the ANSWER rather than of
%     any solution method: the widest exact coefficient of the summed tables
%     is 59 bits at order 14 and 65 bits at order 15, against the 63 a signed
%     64-bit integer holds. The peak intermediate of the derivation turns out
%     to EQUAL the peak of the final coefficients, so no better pivoting, no
%     different basis and no cleverer elimination can raise the limit - the
%     numbers themselves do not fit. Orders above 14 must therefore be
%     refused rather than rounded.
%
%     An earlier version of this text quoted 56 bits and seven bits of
%     headroom, from the specification's own table. Re-deriving that table,
%     as the specification asks, does not reproduce it.
%
%   EXAMPLE
%     gjToolbox.mustBeOrder(8);    % ok
%     gjToolbox.mustBeOrder(11);   % ok, odd orders are supported
%
%   See also GJTOOLBOX.ORDERRANGE, GJTOOLBOX.MUSTBESTEPSIZE.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-07-31 21:05 UTC by Claude Opus 5 (Anthropic).

if ~(isnumeric(k) && isscalar(k) && isreal(k) && isfinite(k) && ...
        k == fix(k) && k >= 2 && k <= 14)
    error('gjToolbox:validator:order', ...
        ['Integration order must be an integer in [2, 14]; got %s. ' ...
         'The upper limit is exact-arithmetic capacity: coefficients are ' ...
         'generated in int64 rational arithmetic, and the widest exact ' ...
         'coefficient is 59 bits at order 14 against the 63 an int64 ' ...
         'holds. Order 15 needs 65 and does not fit.'], ...
        gjToolbox.valueSummary(k));
end
end
