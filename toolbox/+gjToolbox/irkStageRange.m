function [sMin, sMax] = irkStageRange()
%IRKSTAGERANGE The supported Gauss-Legendre stage counts, in ONE place.
%   The bounds are needed by gjToolbox.irkTables to validate a request, by
%   gjToolbox.irkData to refuse one, and by the tests to sweep the range.
%   Design rule R1: one authority per fact. gjToolbox.orderRange does exactly
%   this job for the Gauss-Jackson order bounds and this is its sibling.
%
%   WHY THE BOUNDS ARE WHERE THEY ARE. One stage is the implicit midpoint
%   rule - a fine method, and not a Gauss-Legendre COLLOCATION family member
%   worth a tableau file. Eight stages is order 16, already past what the
%   double-precision force model and state downstream can exploit; the
%   derivation itself would go further and there would be no use for it.
%
%   SYNTAX
%     [sMin, sMax] = gjToolbox.irkStageRange()
%
%   INPUTS
%     (none)
%
%   OUTPUTS
%     sMin  double  [1 x 1]  2
%     sMax  double  [1 x 1]  8
%
%   ERRORS
%     (none) It takes no arguments and returns two constants.
%
%   ALGORITHM
%     None. Two literals, in the only place they appear.
%
%   EXAMPLE
%     [lo, hi] = gjToolbox.irkStageRange();
%     for s = lo:hi
%         T = gjToolbox.irkTables(s);
%     end
%
%   See also GJTOOLBOX.IRKTABLES, GJTOOLBOX.ORDERRANGE.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-13 09:00 UTC by Claude (Anthropic).

sMin = 2;
sMax = 8;
end
