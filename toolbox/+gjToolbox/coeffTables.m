function C = coeffTables(order)
%COEFFTABLES Cached, hot-path access to the constant coefficient tables.
%   What the kernels call. A pure lookup and reshape over gjToolbox.coeffData,
%   memoised so that the cost of reaching a coefficient is not paid per step.
%
%   IT SOLVES NOTHING. Not on the first call, not ever. Every number it
%   returns was derived offline in exact rational arithmetic and frozen into
%   coeffData (design rule R2). v1.8 solved the monomial system at run time in
%   double precision, at condition numbers reaching 2.2e12 by order 14, and
%   the restriction to even orders 4-10 was the scar left by that decision.
%   The only work here is transposing and packing, done once per order.
%
%   SYNTAX
%     C = gjToolbox.coeffTables(order)
%
%   INPUTS
%     order  double  [1 x 1]  Integration order, 2 to 14, even or odd.
%
%   OUTPUTS
%     C  struct  [1 x 1]  Doubles, ready to use. M = order+1. Everything
%                         gjToolbox.coeffData carries, plus:
%       .bPredictT  double [M x 1]  pre-transposed predictor row, velocity
%       .bPredictStepT double [M x 1]  pre-transposed STEP predictor row,
%                                   velocity. THIS IS THE ONE THE STEPPER
%                                   MULTIPLIES: the summed relation puts
%                                   a_(n+1)/2 inside s_(n+1), and the
%                                   predictor extrapolates it. Using
%                                   .bPredictT in the stepping loop loses a
%                                   whole order and looks plausible while
%                                   doing it, which is why both are carried
%                                   under names that cannot be confused.
%       .aPredictT  double [M x 1]  pre-transposed predictor row, position.
%                                   No step twin exists, because S_(n+1)
%                                   closes before a_(n+1) does.
%       .bCorrectT  double [M x 1]  pre-transposed corrector row, velocity
%       .aCorrectT  double [M x 1]  pre-transposed corrector row, position
%       .bOrdPredictT .aOrdPredictT .bOrdCorrectT .aOrdCorrectT
%                   double [M x 1]  pre-transposed ORDINATE rows, for the
%                                   non-summed Stormer-Cowell recursion of
%                                   gjToolbox.altStormerCowell. No
%                                   Gauss-Jackson kernel reads them; they are
%                                   here so that both formulations fetch
%                                   their coefficients identically and only
%                                   the recursion differs.
%       .interp     struct [1 x 1]  dense output, in the fractional step
%                                   variable sigma in [0,1]:
%         .b   double [M x (M+1)]  row k is int_0^sigma L_k(u) du as a
%                                  polynomial in sigma, ascending
%         .a   double [M x (M+2)]  row k is the double integral, likewise
%         .bT  double [(M+1) x M]  pre-transposed, so the interpolant is one
%         .aT  double [(M+2) x M]  matrix multiply and no transpose per call
%
%     THE PRE-TRANSPOSED COPIES EXIST BECAUSE OF WHERE THEY ARE USED. A
%     transpose is cheap; a transpose inside the step loop is paid once per
%     step for the length of an arc, and a 30-day arc at h = 5 s is 518,400
%     steps. Storing both orientations costs a few kilobytes once per order.
%
%   ERRORS
%     gjToolbox:coeff:order   ORDER is outside the supported range. The
%                             message lists it and says why the ceiling is
%                             where it is.
%
%   ALGORITHM
%     A persistent containers.Map keyed by order. The first call for an order
%     reads gjToolbox.coeffData, builds the transposes and the interp struct,
%     and stores the result; every later call returns the stored value.
%
%     THE CACHE HOLDS A VALUE, AND MATLAB'S COPY-ON-WRITE MAKES THAT SAFE.
%     A caller who modifies the returned struct modifies their own copy; the
%     cache is untouched. That is asserted explicitly in tCoeffTables rather
%     than assumed, because the failure would be silent and would corrupt
%     every later call in the session.
%
%     CLEAR FUNCTIONS EMPTIES THE CACHE. Standard persistent behaviour,
%     documented because it is the one way a long session's timings change
%     without any code changing.
%
%   EXAMPLE
%     C = gjToolbox.coeffTables(8);
%     v = h * (s + C.bCorrect * a);          % a is M-by-n
%     w = C.interp.bT(:, :)' * a;            % dense output at sigma
%
%   REFERENCES
%     Berry, M. M. and Healy, L. M. (2004). Implementation of Gauss-Jackson
%     integration for orbit propagation. J. Astronaut. Sci. 52(3), 331-357.
%
%   See also GJTOOLBOX.COEFFDATA, GJTOOLBOX.COEFFGENERATE, GJTOOLBOX.COEFFVERIFY.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-08-24 09:30 UTC by Claude Opus 5 (Anthropic).

arguments
    order (1, 1) double
end

persistent cache
if isempty(cache)
    cache = containers.Map('KeyType', 'double', 'ValueType', 'any');
end

% VALIDATE BEFORE CONSULTING THE CACHE. A bad order must raise the documented
% identifier whether or not something happens to be memoised, or the error
% behaviour would depend on the history of the session.
[kMin, kMax] = gjToolbox.orderRange();
if ~(isreal(order) && isfinite(order) && order == fix(order) && ...
        order >= kMin && order <= kMax)
    error('gjToolbox:coeff:order', ...
        ['Order must be an integer in [%d, %d]; got %s. The ceiling is ' ...
         'exact-arithmetic capacity: the widest exact coefficient is 59 ' ...
         'bits at order 14 and 65 at order 15, against the 63 an int64 ' ...
         'holds.'], kMin, kMax, gjToolbox.valueSummary(order));
end

if isKey(cache, order)
    C = cache(order);
    return
end

C = iBuild(order);
cache(order) = C;                                                 %#ok<NASGU>
end

% =========================================================================
function C = iBuild(order)
%IBUILD Read the constants and pack them. Called once per order per session.
C = gjToolbox.coeffData(order);

% Pre-transposed rows, so the stepper never transposes inside its loop.
C.bPredictT = C.bPredict.';
C.bPredictStepT = C.bPredictStep.';
C.aPredictT = C.aPredict.';
C.bCorrectT = C.bCorrect.';
C.aCorrectT = C.aCorrect.';

% THE ORDINATE ROWS, likewise. gjToolbox.altStormerCowell steps with these
% and no Gauss-Jackson kernel touches them; they are transposed here rather
% than there so that both formulations reach for their coefficients the same
% way and only the RECURSION differs, which is the whole point of shipping
% them at all.
C.bOrdPredictT = C.bOrdPredict.';
C.aOrdPredictT = C.aOrdPredict.';
C.bOrdCorrectT = C.bOrdCorrect.';
C.aOrdCorrectT = C.aOrdCorrect.';

% Dense output, packed into one struct so a caller passes one thing around.
interp = struct();
interp.b = C.interpB;
interp.a = C.interpA;
interp.bT = C.interpB.';
interp.aT = C.interpA.';
C.interp = interp;
end
