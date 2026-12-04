function T = irkTables(stages)
%IRKTABLES Cached Gauss-Legendre tableau, ready for the stepper to multiply.
%   The read-side companion to gjToolbox.irkData: it validates the request,
%   memoises per stage count for the session, and adds pre-transposed copies
%   (of which gjToolbox.altIrkGauss reads .bT). It SOLVES NOTHING - every
%   number here was derived offline (design rule R2), exactly as
%   gjToolbox.coeffTables solves nothing.
%
%   WHY A SEPARATE FILE FROM gjToolbox.coeffTables. The Gauss-Jackson tables
%   are keyed by ORDER and describe a fixed stencil of integer nodes; this one
%   is keyed by STAGES and describes a collocation tableau whose nodes are
%   irrational. They share no field, no key and no derivation, and
%   coeffTables(order) has no meaning for a stage count. Decision D-92.
%
%   SYNTAX
%     T = gjToolbox.irkTables(stages)
%
%   INPUTS
%     stages  double  [1 x 1]  Number of stages, 2 to 8. The order is 2*stages.
%
%   OUTPUTS
%     T  struct  [1 x 1]  Everything gjToolbox.irkData carries (.c and .b
%                         are ROWS, 1-by-s), plus:
%       .cT        double  [s x 1]      pre-transposed nodes
%       .bT        double  [s x 1]      pre-transposed weights
%       .interpBT  double  [(s+1) x s]  .interpB transposed
%       .interpAT  double  [(s+2) x s]  .interpA transposed
%     WHICH PRECOMPUTED COPIES A KERNEL READS (decision D-319). Only .bT,
%     which gjToolbox.altIrkGauss uses. NO KERNEL READS .cT, .interpBT or
%     .interpAT; altIrkGauss's dense output works from .interpB and .interpA.
%     They are kept as the documented contents of this struct, and the
%     tableau is not reshaped to a toolbox-wide orientation.
%
%   ERRORS
%     gjToolbox:irk:stages  STAGES is not an integer in [2, 8]. Raised BEFORE
%                           the cache is consulted, so the error behaviour
%                           cannot depend on what an earlier call memoised.
%
%   ALGORITHM
%     A persistent containers.Map keyed by stage count. The first call for a
%     given s reads gjToolbox.irkData and transposes; later calls return the
%     stored struct. The validation deliberately precedes the cache lookup.
%
%   EXAMPLE
%     T = gjToolbox.irkTables(6);
%     T.order                          % 12
%     size(T.A)                        % 6 6
%     max(abs(sum(T.A, 2) - T.cT))     % 0 to roundoff: A*e = c
%
%   REFERENCES
%     Hairer, E., Norsett, S. P. and Wanner, G. (1993). Solving Ordinary
%     Differential Equations I, Table II.7.1.
%
%   See also GJTOOLBOX.IRKDATA, GJTOOLBOX.COEFFTABLES.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-13 09:00 UTC by Claude (Anthropic).

persistent cache
if isempty(cache)
    cache = containers.Map('KeyType', 'double', 'ValueType', 'any');
end

% VALIDATE BEFORE CONSULTING THE CACHE, for the reason gjToolbox.coeffTables
% gives: a bad stage count must raise the documented identifier whether or not
% something happens to be memoised, or the error depends on session history.
[sMin, sMax] = gjToolbox.irkStageRange();
if ~(isnumeric(stages) && isscalar(stages) && isreal(stages) && ...
        isfinite(stages) && stages == fix(stages) && ...
        stages >= sMin && stages <= sMax)
    error('gjToolbox:irk:stages', ...
        ['Stages must be an integer in [%d, %d]; got %s. One stage is the ' ...
         'implicit midpoint rule and is not what this file is for; above ' ...
         '%d the order 2s already exceeds what the double-precision ' ...
         'arithmetic downstream can use.'], sMin, sMax, ...
        gjToolbox.valueSummary(stages), sMax);
end

if isKey(cache, stages)
    T = cache(stages);
    return
end

T = iBuild(stages);
cache(stages) = T;                                                %#ok<NASGU>
end

% =========================================================================
function T = iBuild(stages)
%IBUILD Read the constants and pre-transpose. Once per stage count per session.
T = gjToolbox.irkData(stages);
T.cT = T.c.';
T.bT = T.b.';
T.interpBT = T.interpB.';
T.interpAT = T.interpA.';
end
