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
%     generated in int64 rational arithmetic (project decision Q7); the
%     monomial system needs 56 bits at order 14 and 70 bits at order 16, so
%     16 would overflow int64 and must be refused rather than rounded.
%
%   EXAMPLE
%     gjToolbox.mustBeOrder(8);    % ok
%     gjToolbox.mustBeOrder(11);   % ok, odd orders are supported
%
%   See also GJ.UTIL.ORDERRANGE, GJ.UTIL.MUSTBESTEPSIZE.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-07-31 21:05 UTC by Claude Opus 5 (Anthropic).

if ~(isnumeric(k) && isscalar(k) && isreal(k) && isfinite(k) && ...
        k == fix(k) && k >= 2 && k <= 14)
    error('gjToolbox:validator:order', ...
        ['Integration order must be an integer in [2, 14]; got %s. ' ...
         'The upper limit is exact-arithmetic capacity: coefficients are ' ...
         'generated in int64 rational arithmetic, which holds order 14 ' ...
         'with 7 bits of headroom but overflows at order 16 (70 bits).'], ...
        gjToolbox.valueSummary(k));
end
end
