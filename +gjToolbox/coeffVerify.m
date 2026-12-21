function report = coeffVerify(varargin)
%COEFFVERIFY Check the SHIPPED coefficient tables against their defining laws.
%   A self-check on the constants in gjToolbox.coeffData, run in the build's
%   check task and available to a user who has to certify the toolbox for a
%   project. It reads the DOUBLES the kernels actually multiply, so what it
%   grades is the data file - not the generator, and not the exact rationals
%   the generator produced. Those two are compared elsewhere, in
%   tCoeffGenerate; a table can be exactly right and still be wrong by the
%   time a kernel reads it, and that gap is what this closes.
%
%   IT IS ONLY EVIDENCE IF IT CAN FAIL. The tolerances below are computed
%   from the conditioning of each contraction at the order being checked,
%   never chosen by eye: a residual is compared against the roundoff a
%   correctly implemented double-precision evaluation of that same expression
%   would produce, and nothing else. tCoeffVerify perturbs one entry by 1e-12
%   and requires this function to see it.
%
%   SYNTAX
%     report = gjToolbox.coeffVerify()
%     report = gjToolbox.coeffVerify(order)
%     report = gjToolbox.coeffVerify("all")
%     report = gjToolbox.coeffVerify(order, Tables = C)
%     gjToolbox.coeffVerify(...)
%
%   INPUTS
%     order   double [1 x 1]  Order to check, 2 to 14, even or odd. The
%                             string "all" checks every supported order.
%                             Default "all".
%     Tables  struct [1 x 1]  Grade THIS table set instead of the shipped
%                             one. It must carry the fields
%                             gjToolbox.coeffTables returns, and its .order
%                             must equal ORDER. One use: tCoeffVerify
%                             perturbs one entry and requires this function
%                             to see it. Without this seam the "does it have
%                             teeth" test could not be written at all,
%                             because the shipped data is reached through a
%                             memoised accessor with no way in.
%
%   OPTIONS
%     FileID        double  [1 x 1]  File identifier from fopen the report
%                                    printed without an output also goes
%                                    to; -1 (default) none (ci-admin R8).
%     ShowOnScreen  logical [1 x 1]  Print that report on screen. Default
%                                    true.
%
%   OUTPUTS
%     report  table  [K x 5]  Nine rows per order, one per property of the
%                             ALGORITHM list (K = 9 x number of orders), in
%                             that order. Variables:
%       Order      double  [1 x 1]  the order the row grades
%       Property   string  [1 x 1]  what was checked
%       Residual   double  [1 x 1]  the measured defect, in the units the
%                                   property is stated in. NaN means the
%                                   property does not apply at this order,
%                                   and Passed is then true - see SYMMETRY.
%       Tolerance  double  [1 x 1]  the bound the residual is judged against
%       Passed     logical [1 x 1]  Residual <= Tolerance, or not applicable
%
%     Called with NO output argument the table is printed and any failure
%     raises gjToolbox:coeff:verifyFailed.
%
%   ERRORS
%     gjToolbox:coeff:order          ORDER is neither "all" nor an integer in
%                                    the supported range, or Tables was given
%                                    for more than one order, or its .order
%                                    disagrees with ORDER.
%     gjToolbox:coeff:verifyFailed   At least one property failed, and no
%                                    output argument was requested to carry
%                                    the report. The message names the failed
%                                    properties and their residuals.
%
%   ALGORITHM
%     Nine properties, one report row each, each stated so that a wrong
%     coefficient cannot cancel. The Property string of each row is given in
%     quotes.
%
%     1 EXACTNESS, "exactness, summed recursions". For every monomial a(u) =
%       (u/scale)^d with d <= order, the summed recursions must reproduce the
%       exact motion with zero residual: s and S are DEFINED from the rows and
%       the exact integrals, and then required to satisfy s_n - s_{n-1} =
%       (a_{n-1} + a_n)/2 and S_n - S_{n-1} = s_{n-1} + a_{n-1}/2. The stencil
%       is scaled to [-1, 1] before the monomial is formed, so the check does
%       not fail at order 14 merely because 7^14 does not fit a double's
%       mantissa.
%
%     2 SYMMETRY, "symmetry, reversed stencil" (odd orders: "symmetry (n/a:
%       odd stencil trails)"). For an EVEN order the stencil is symmetric
%       about 0, so reversing both indices must negate the velocity rows and
%       preserve the position rows exactly - the correctly rounded double of
%       -x is exactly -double(x), so the tolerance here is genuinely zero. An
%       ODD order trails its extra node (decision Q6), the stencil is not
%       symmetric, and the property does not exist: the row then reports
%       Residual NaN and Passed true, which is the honest answer rather than a
%       vacuous pass at a tolerance nothing could fail.
%
%     3 SHIFT INVARIANCE, "shift invariance". s and S are global sequences, so
%       a node's correction may not depend on which window it sits in.
%       Concretely, the row at node i applied to a polynomial p must equal the
%       row at node j applied to p shifted by nodes(i) - nodes(j). Checked for
%       every pair.
%
%     4 PREDICTOR AND CORRECTOR, ONE STEP, "predictor and corrector, one
%       step". On every monomial of degree 0..order the predicted and
%       corrected values must BOTH be exact, which ties bPredictStep,
%       aPredict, bCorrect and aCorrect and the two recursions together in the
%       arrangement gjToolbox.internal.coreStep uses. This is the row that
%       would fail if the stepping formulas and the tables ever disagreed
%       about where the a_(n+1)/2 in s_(n+1) lives.
%
%     5 ERROR CONSTANTS, "error constants, one-step defects". Seed the sums
%       exactly at the last stencil node, take one step on an acceleration of
%       degree order+1, and the four shipped constants come out in closed form
%       as the four defects. With q = order+1, f = q!/sc^q and omega the node
%       polynomial:
%         r_corr - r_exact = f * vCorrect
%         r_pred - r_exact = f * (rCorrect + vCorrect - rPredict)
%         v_pred - v_exact = f * (vCorrect - vPredict) - omega(top+1)/(2sc^q)
%         v_corr - v_exact = 0
%       The POSITION corrector defect is governed by the VELOCITY constant,
%       because the seed carries its own defect into S through s. That is
%       not a typo, it is why the Milne coefficient in 6 is not the textbook
%       one, and it is the single most useful thing this function records.
%
%       THE h-EXPONENT IS NOT FITTED. The step is taken in index units at h =
%       1, because every h here is a pure scaling: a physical a(t) of degree q
%       has index-unit leading coefficient c h^q, so the position defect is
%       h^2 times the velocity defect and the local error is O(h^(order+3)).
%       The L1.3 specification (handover section 5) asks instead for a
%       measured order of convergence from a light integration. At the step
%       sizes where every supported order stays above the roundoff floor that
%       fit is not asymptotic - measured slopes ran 1.2 orders high at order
%       10 - so a fitted exponent would be grading the fit. The substitution
%       is recorded rather than glossed, in the same spirit as the generator's
%       Adams-Moulton oracle: an exact identity at every order, in place of an
%       approximate measurement at some of them.
%
%     6 THE MILNE DEVICE, "Milne device reproduces the defect", in the form
%       gjToolbox.internal.coreLte uses it:
%         lte = vCorrect / (rPredict - rCorrect) * (r_corr - r_pred)
%       must reproduce r_corr - r_exact. On a degree-(order+1) acceleration
%       the identity is EXACT, so the residual is roundoff and the check has
%       teeth; a factor-of-two criterion here could not fail.
%
%     7 ROW SUMS, "row identities, sums". Every velocity row (summed,
%       predictor, corrector) sums to 0, every position row to 1/12, and
%       bPredictStep to 1/2 - entry-wise checks, whose sensitivity does not
%       depend on the stencil value an entry multiplies.
%
%     8 EXACT ROW RELATIONS, "row identities, exact and ulp". bCorrect and
%       aCorrect equal the last summed rows bit for bit (tolerance zero), and
%       bPredictStep equals bPredict plus half the extrapolation weights to
%       one ulp.
%
%     9 THE ORDINATE ROWS, ONE STEP, "ordinate predictor and corrector, one
%       step" (decision D-196). The non-summed Stormer-Cowell recursion
%       gjToolbox.altStormerCowell steps with,
%         r* = r_n + v_n + aOrdPredict . W_n,  v* = v_n + bOrdPredict . W_n
%         r_(n+1) = r_n + v_n + aOrdCorrect . W_(n+1),
%         v_(n+1) = v_n + bOrdCorrect . W_(n+1)
%       in index units, must be exact on every monomial of degree 0..order,
%       both steps and both halves. The generator's own check covers these
%       rows only to order 10; this one covers every order.
%
%     TOLERANCES. Nothing here is judged against a number chosen by eye. Every
%     residual is compared against 8*M*eps times a BUDGET: the sum of the
%     magnitudes of every term that entered it, intermediate sums included.
%     M*eps bounds the accumulated rounding of an M-term sum and 8 is slack
%     for the operations that form the residual from those sums. MEASURED
%     SENSITIVITY, because a verifier's tolerance is only half the story and
%     its detection threshold is the other half. Bisection on every entry of
%     every table, at orders 2, 8 and 14, puts the worst single-entry
%     threshold at 1.1e-14 RELATIVE to the largest entry of the affected table
%     for the summed and corrector rows, and 1.4e-13 for the predictor rows,
%     whose entries reach 1.6e3 at order 14 and cancel. The error constants,
%     graded through the defect they predict, resolve 4.2e-10 relative in the
%     worst case, which is finer by six orders than anything the factor-of-two
%     Milne estimator they feed could notice. The L1.3 specification asks for
%     an absolute 1e-12 to be caught; it is, everywhere the entries are of
%     order one, and where they are not - a predictor row at order 14 - the
%     relative figure is the honest statement of the same thing, because a
%     functional of numbers near 1e3 cannot resolve 1e-12 any more than a
%     metre rule can resolve a micron.
%
%     The budget is what makes the criterion honest at high order: the
%     shift-invariance check evaluates its polynomial three stencil widths
%     from the origin, where the Horner sum of absolute terms is four orders
%     of magnitude above the answer, and a tolerance built from the answer
%     alone would report a correct table as broken. It is measured for each
%     check at each order rather than tabulated.
%
%   EXAMPLE
%     report = gjToolbox.coeffVerify(8);
%     disp(report(~report.Passed, :))       % empty on a healthy table
%     gjToolbox.coeffVerify("all");         % prints, and errors on a failure
%
%   REFERENCES
%     Berry, M. M. and Healy, L. M. (2004). Implementation of Gauss-Jackson
%     integration for orbit propagation. J. Astronaut. Sci. 52(3), 331-357.
%     Milne, W. E. (1926). Numerical integration of ordinary differential
%     equations. Amer. Math. Monthly 33(9), 455-460, for the device in 6.
%
%   See also GJTOOLBOX.COEFFDATA, GJTOOLBOX.COEFFTABLES, GJTOOLBOX.COEFFGENERATE.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 10:20 UTC by Claude Opus 5 (Anthropic).

[options, dataPairs, leading] = gjToolbox.internal.optionsEntry("coeffVerify", ...
    ["Tables"], varargin, 1);
order = leadingArguments(leading{:});
data = dataArguments(dataPairs{:});
orders = iResolveOrders(order);

if ~isempty(data.Tables)
    if numel(orders) ~= 1
        error('gjToolbox:coeff:order', ...
            ['Tables can only be supplied for a single order; got %s. ' ...
             'Call once per order.'], gjToolbox.valueSummary(order));
    end
    if data.Tables.order ~= orders
        error('gjToolbox:coeff:order', ...
            ['Tables carries order %g but %g was requested. The mismatch ' ...
             'would grade one order against another order''s ' ...
             'identities.'], data.Tables.order, orders);
    end
end

rows = cell(1, numel(orders));
for k = 1:numel(orders)
    rows{k} = iVerifyOne(orders(k), data.Tables);
end
report = vertcat(rows{:});

if nargout == 0
    gjToolbox.internal.logbook(formattedDisplayText(report), options.FileID, ...
        options.ShowOnScreen);                                  % R8
    bad = report(~report.Passed, :);
    if ~isempty(bad)
        names = strjoin(compose("%s (order %d, residual %.3g > %.3g)", ...
            bad.Property, bad.Order, bad.Residual, bad.Tolerance), "; ");
        error('gjToolbox:coeff:verifyFailed', ...
            ['%d of %d coefficient properties failed: %s. The shipped ' ...
             'tables are not usable; regenerate coeffData with ' ...
             '"buildtool coeff" and find out what changed.'], ...
            height(bad), height(report), names);
    end
    clear report
end
end

% =========================================================================
function orders = iResolveOrders(order)
%IRESOLVEORDERS Turn the ORDER argument into a list, or refuse it.
[kMin, kMax] = gjToolbox.orderRange();
if (isstring(order) || ischar(order)) && strcmpi(string(order), "all")
    orders = kMin:kMax;
    return
end
if ~(isnumeric(order) && isreal(order) && isfinite(order) && ...
        order == fix(order) && order >= kMin && order <= kMax)
    error('gjToolbox:coeff:order', ...
        'Order must be "all" or an integer in [%d, %d]; got %s.', ...
        kMin, kMax, gjToolbox.valueSummary(order));
end
orders = double(order);
end

% =========================================================================
function T = iVerifyOne(order, supplied)
%IVERIFYONE Every property, for one order, as a five-column table.
if isempty(supplied)
    C = gjToolbox.coeffTables(order);
else
    C = supplied;
end
r = iRowAccumulator();

r = iExactness(r, C);
r = iSymmetry(r, C);
r = iShiftInvariance(r, C);
r = iOneStep(r, C);
r = iErrorConstants(r, C);
r = iRowIdentities(r, C);
r = iOrdinateStep(r, C);

T = table(repmat(order, numel(r.name), 1), r.name(:), r.res(:), ...
    r.tol(:), r.pass(:), 'VariableNames', ...
    {'Order', 'Property', 'Residual', 'Tolerance', 'Passed'});
end

% =========================================================================
function r = iRowAccumulator()
%IROWACCUMULATOR An empty result set. One place that knows the shape.
r = struct('name', strings(1, 0), 'res', [], 'tol', [], 'pass', ...
    logical([]));
end

% =========================================================================
function r = iAdd(r, name, residual, tolerance)
%IADD Record one property. A NaN residual means "does not apply here".
r.name(end + 1) = string(name);
r.res(end + 1) = residual;
r.tol(end + 1) = tolerance;
r.pass(end + 1) = isnan(residual) || residual <= tolerance;
end

% =========================================================================
function w = iWorstInit()
%IWORSTINIT The empty "closest to failing" record.
w = struct('res', 0, 'tol', 0, 'ratio', 0);
end

% =========================================================================
function w = iWorse(w, res, tol)
%IWORSE Keep the residual that comes CLOSEST TO FAILING, not the largest.
%   Reporting the largest absolute residual would let a badly conditioned row
%   with a generous tolerance hide a small residual that broke a tight one.
%   The pair this returns is the one a reader has to look at.
ratio = res / max(tol, realmin);
if ratio > w.ratio
    w.res = res;
    w.tol = tol;
    w.ratio = ratio;
end
end

% =========================================================================
function tol = iRoundoff(M, budget)
%IROUNDOFF What a CORRECT double evaluation of this expression would leave.
%   BUDGET is the sum of the magnitudes of every term that entered the
%   residual, including the intermediate sums - not just the answer. That is
%   the difference between a tolerance and a guess: an expression that
%   cancels three digits is allowed three digits of residual, and one that
%   does not, is not.
%
%   The factor is 8*M*eps: M*eps bounds the accumulated rounding of an
%   M-term sum, and 8 is slack for the handful of further operations that
%   form the residual from those sums.
tol = 8 * M * eps * budget;
end

% =========================================================================
function [y, absY] = iHorner(w, x)
%IHORNER sum_d w(d+1) x^d, ascending, by Horner, with its own error budget.
%   ABSY is the same evaluation with every coefficient and the argument taken
%   positive. It is the quantity that bounds the rounding of Y, and at order
%   14 evaluated three stencil-widths away it is four orders of magnitude
%   larger than |Y| - which is exactly the cancellation a tolerance built
%   from |Y| alone would fail to allow for.
y = zeros(size(x));
absY = zeros(size(x));
for k = numel(w):-1:1
    y = y .* x + w(k);
    absY = absY .* abs(x) + abs(w(k));
end
end

% =========================================================================
function r = iExactness(r, C)
%IEXACTNESS The summed recursions on every monomial the order claims.
%   The stencil is scaled into [-1, 1] before the monomial is formed. At
%   order 14 the unscaled monomial reaches 7^14 and its second integral 7^16,
%   and a check written that way would be reporting the failure of its own
%   arithmetic rather than of the tables.
M = C.M;
nodes = C.nodes;
sc = max(abs(nodes));
worst = iWorstInit();
for d = 0:C.order
    a = (nodes ./ sc) .^ d;
    vEx = (nodes ./ sc) .^ d .* nodes ./ (d + 1);
    rEx = (nodes ./ sc) .^ d .* nodes .^ 2 ./ ((d + 1) * (d + 2));
    sSum = zeros(1, M);
    SSum = zeros(1, M);
    magB = zeros(1, M);
    magA = zeros(1, M);
    for i = 1:M
        magB(i) = abs(C.bSummed(i, :)) * abs(a(:));
        magA(i) = abs(C.aSummed(i, :)) * abs(a(:));
        sSum(i) = vEx(i) - C.bSummed(i, :) * a(:);
        SSum(i) = rEx(i) - C.aSummed(i, :) * a(:);
    end
    for i = 2:M
        d1 = (sSum(i) - sSum(i - 1)) - (a(i - 1) + a(i)) / 2;
        d2 = (SSum(i) - SSum(i - 1)) - (sSum(i - 1) + a(i - 1) / 2);
        b1 = magB(i) + magB(i - 1) + abs(vEx(i)) + abs(vEx(i - 1)) + ...
            abs(a(i - 1)) + abs(a(i));
        b2 = magA(i) + magA(i - 1) + abs(rEx(i)) + abs(rEx(i - 1)) + ...
            abs(sSum(i - 1)) + magB(i - 1) + abs(a(i - 1));
        worst = iWorse(worst, abs(d1), iRoundoff(M, b1));
        worst = iWorse(worst, abs(d2), iRoundoff(M, b2));
    end
end
r = iAdd(r, "exactness, summed recursions", worst.res, worst.tol);
end

% =========================================================================
function r = iSymmetry(r, C)
%ISYMMETRY Reversal antisymmetry of b and symmetry of a. Even orders only.
if mod(C.order, 2) ~= 0
    r = iAdd(r, "symmetry (n/a: odd stencil trails)", NaN, 0);
    return
end
db = max(abs(C.bSummed + rot90(C.bSummed, 2)), [], 'all');
da = max(abs(C.aSummed - rot90(C.aSummed, 2)), [], 'all');
r = iAdd(r, "symmetry, reversed stencil", max(db, da), 0);
end

% =========================================================================
function r = iShiftInvariance(r, C)
%ISHIFTINVARIANCE A node's correction may not depend on its window.
w = 1 ./ (1:(C.order + 1));                 % deterministic, degree = order
nodes = C.nodes;
sc = max(abs(nodes));
worst = iWorstInit();
for i = 1:C.M
    [pVal, ai] = iHorner(w, nodes(:) ./ sc);
    base = C.bSummed(i, :) * pVal;
    baseA = C.aSummed(i, :) * pVal;
    magBi = abs(C.bSummed(i, :)) * ai;
    magAi = abs(C.aSummed(i, :)) * ai;
    for j = 1:C.M
        [pj, aj] = iHorner(w, (nodes(:) + (nodes(i) - nodes(j))) ./ sc);
        db = C.bSummed(j, :) * pj - base;
        da = C.aSummed(j, :) * pj - baseA;
        bb = abs(C.bSummed(j, :)) * aj + magBi;
        ba = abs(C.aSummed(j, :)) * aj + magAi;
        worst = iWorse(worst, abs(db), iRoundoff(C.M, bb));
        worst = iWorse(worst, abs(da), iRoundoff(C.M, ba));
    end
end
r = iAdd(r, "shift invariance", worst.res, worst.tol);
end

% =========================================================================
function st = iIndexStep(C, degree)
%IINDEXSTEP One predictor-corrector step in INDEX UNITS, h = 1.
%   The test acceleration is a(u) = (u/sc)^DEGREE, and h is 1 because every
%   h in this scheme is a pure scaling: a physical a(t) of degree q has
%   index-unit leading coefficient c*h^q, so a defect measured here at h = 1
%   IS the h^(q+2) coefficient. Running it at two step sizes and fitting a
%   slope would measure the fit; running it once at h = 1 measures the
%   constants.
%
%   DEGREE <= order makes every returned defect zero - that is the exactness
%   arrangement. DEGREE = order+1 makes them the error constants.
nodes = C.nodes;
top = nodes(end);
sc = max(abs(nodes));
q = degree;
aFcn = @(u) (u ./ sc) .^ q;
vFcn = @(u) u .* (u ./ sc) .^ q ./ (q + 1);
rFcn = @(u) u .^ 2 .* (u ./ sc) .^ q ./ ((q + 1) * (q + 2));

A = aFcn(nodes(:));
st.sTop = vFcn(top) - C.bSummed(end, :) * A;
st.STop = rFcn(top) - C.aSummed(end, :) * A;
sHalf = st.sTop + A(end) / 2;               % s_(n+1) minus a_(n+1)/2
SNext = st.STop + sHalf;                    % closes before a_(n+1) exists

st.vPred = sHalf + C.bPredictStep * A;
st.rPred = SNext + C.aPredict * A;

% The corrector window is the stencil advanced one node. a_(n+1) is EXACT
% here because the test acceleration depends on time alone, so the predictor
% -corrector iteration decouples and what is left is the quadrature defect.
aNext = aFcn(top + 1);
A2 = [A(2:end); aNext];
st.vCorr = sHalf + aNext / 2 + C.bCorrect * A2;
st.rCorr = SNext + C.aCorrect * A2;

st.vExact = vFcn(top + 1);
st.rExact = rFcn(top + 1);
st.magPredV = abs(C.bPredictStep) * abs(A) + abs(st.sTop) + abs(A(end));
st.magPredR = abs(C.aPredict) * abs(A) + abs(st.STop) + abs(st.sTop);
st.magCorrV = abs(C.bCorrect) * abs(A2) + abs(st.sTop) + abs(aNext);
st.magCorrR = abs(C.aCorrect) * abs(A2) + abs(st.STop) + abs(st.sTop);
st.scale = sc;
end

% =========================================================================
function r = iOneStep(r, C)
%IONESTEP Predictor and corrector on a polynomial: both must be exact.
%   Arranged exactly as gjToolbox.internal.coreStep arranges them, so a disagreement
%   between the tables and the stepping formulas shows up here rather than as
%   a plausible trajectory later.
%
%   EVERY DEGREE, NOT JUST THE HIGHEST. A single test polynomial gives a
%   coefficient that happens to multiply a small stencil value almost no
%   leverage: at order 14 the entry at u = -5 carries (5/7)^15 = 0.007, so a
%   perturbation of 1e-12 there moves the answer by 7e-15 and hides under
%   roundoff. Degree 0 makes every stencil value exactly 1, so every entry of
%   every row is exercised at full weight. Fault injection found this - the
%   first version of this check missed a 1e-12 perturbation of aCorrect at
%   orders 8 and 14, and passing it was the finding.
worst = iWorstInit();
for d = 0:C.order
    st = iIndexStep(C, d);
    worst = iWorse(worst, abs(st.vPred - st.vExact), ...
        iRoundoff(C.M, st.magPredV + abs(st.vExact)));
    worst = iWorse(worst, abs(st.rPred - st.rExact), ...
        iRoundoff(C.M, st.magPredR + abs(st.rExact)));
    worst = iWorse(worst, abs(st.vCorr - st.vExact), ...
        iRoundoff(C.M, st.magCorrV + abs(st.vExact)));
    worst = iWorse(worst, abs(st.rCorr - st.rExact), ...
        iRoundoff(C.M, st.magCorrR + abs(st.rExact)));
end
r = iAdd(r, "predictor and corrector, one step", worst.res, worst.tol);
end

% =========================================================================
function r = iOrdinateStep(r, C)
%IORDINATESTEP The ordinate predictor and corrector on a polynomial: exact.
%   Arranged as gjToolbox.altStormerCowell arranges them, in index units at
%   h = 1, from the EXACT position and velocity at the top node, so the only
%   thing a defect can come from is the rows. Every degree from 0, for the
%   reason iOneStep gives: degree 0 weights every entry by exactly 1
%   (decision D-196).
nodes = C.nodes;
top = nodes(end);
sc = max(abs(nodes));
worst = iWorstInit();
for d = 0:C.order
    aFcn = @(u) (u ./ sc) .^ d;
    vFcn = @(u) u .* (u ./ sc) .^ d ./ (d + 1);
    rFcn = @(u) u .^ 2 .* (u ./ sc) .^ d ./ ((d + 1) * (d + 2));
    A = aFcn(nodes(:));
    A2 = [A(2:end); aFcn(top + 1)];
    v0 = vFcn(top);
    r0 = rFcn(top);
    vExact = vFcn(top + 1);
    rExact = rFcn(top + 1);
    steps = { ...
        v0 + C.bOrdPredict * A, abs(C.bOrdPredict) * abs(A) + abs(v0), vExact
        r0 + v0 + C.aOrdPredict * A, ...
            abs(C.aOrdPredict) * abs(A) + abs(r0) + abs(v0), rExact
        v0 + C.bOrdCorrect * A2, abs(C.bOrdCorrect) * abs(A2) + abs(v0), vExact
        r0 + v0 + C.aOrdCorrect * A2, ...
            abs(C.aOrdCorrect) * abs(A2) + abs(r0) + abs(v0), rExact};
    for k = 1:size(steps, 1)
        worst = iWorse(worst, abs(steps{k, 1} - steps{k, 3}), ...
            iRoundoff(C.M, steps{k, 2} + abs(steps{k, 3})));
    end
end
r = iAdd(r, "ordinate predictor and corrector, one step", worst.res, ...
    worst.tol);
end

% =========================================================================
function r = iErrorConstants(r, C)
%IERRORCONSTANTS The four shipped constants, against the defect they name.
%   DERIVED, NOT FITTED. Seed the sums exactly at the last stencil node, take
%   one step on an acceleration of degree order+1, and the four defects come
%   out in closed form:
%
%     r_corr - r_exact = f * vCorrect
%     r_pred - r_exact = f * (rCorrect + vCorrect - rPredict)
%     v_pred - v_exact = f * (vCorrect - vPredict) - omega(top+1)/(2 sc^q)
%     v_corr - v_exact = 0
%
%   with q = order+1, f = q! / sc^q and omega the node polynomial. The
%   POSITION corrector defect is governed by the VELOCITY constant, because
%   the seed carries its defect into S through s; that is not a typo and it
%   is the reason the Milne coefficient below is not the textbook one.
%
%   THE VELOCITY CORRECTOR IS EXACT AT THIS ORDER, and that is a property of
%   the summed form rather than an accident: the same defect enters the seed
%   and the reconstruction and cancels. Over an arc it does not cancel,
%   because the local Taylor coefficient changes from step to step, so the
%   velocity's global error is the usual one. Asserted here as zero because a
%   scheme that got it wrong would show a nonzero value.
q = C.order + 1;
st = iIndexStep(C, q);
f = iFactorial(q) / st.scale ^ q;
E = C.errorConst;

omega = 1;
for k = C.nodes
    omega = omega * (C.nodes(end) + 1 - k);
end

worst = iWorstInit();
worst = iWorse(worst, abs((st.rCorr - st.rExact) - f * E.vCorrect), ...
    iRoundoff(C.M, st.magCorrR + abs(st.rExact) + abs(f * E.vCorrect)));
worst = iWorse(worst, abs((st.rPred - st.rExact) - ...
    f * (E.rCorrect + E.vCorrect - E.rPredict)), ...
    iRoundoff(C.M, st.magPredR + abs(st.rExact) + ...
    f * (abs(E.rCorrect) + abs(E.vCorrect) + abs(E.rPredict))));
worst = iWorse(worst, abs((st.vPred - st.vExact) - ...
    (f * (E.vCorrect - E.vPredict) - omega / (2 * st.scale ^ q))), ...
    iRoundoff(C.M, st.magPredV + abs(st.vExact) + ...
    f * (abs(E.vCorrect) + abs(E.vPredict)) + ...
    abs(omega) / (2 * st.scale ^ q)));
worst = iWorse(worst, abs(st.vCorr - st.vExact), ...
    iRoundoff(C.M, st.magCorrV + abs(st.vExact)));
r = iAdd(r, "error constants, one-step defects", worst.res, worst.tol);

% THE MILNE DEVICE, in the form gjToolbox.internal.coreLte will use it. On this
% problem the identity is exact, so the residual is roundoff and nothing
% else - a factor-of-two criterion here would be a criterion that could not
% fail.
lte = E.vCorrect / (E.rPredict - E.rCorrect) * (st.rCorr - st.rPred);
res = abs(lte - (st.rCorr - st.rExact));
tol = iRoundoff(C.M, abs(lte) + st.magCorrR + st.magPredR + ...
    abs(st.rExact));
r = iAdd(r, "Milne device reproduces the defect", res, tol);
end

% =========================================================================
function r = iRowIdentities(r, C)
%IROWIDENTITIES The exact relations between the shipped rows.
%   WHY THESE EXIST AS A SEPARATE PROPERTY. Checks 1 to 6 grade a row through
%   a contraction, and a contraction's sensitivity to one entry is the size
%   of the value that entry multiplies. Exhaustive fault injection over every
%   entry of every table showed the cost: at order 14 a perturbation of 1e-12
%   in aCorrect was caught for six of fifteen entries and missed for the
%   other nine, because those entries multiply stencil values as small as
%   0.007. These identities are entry-wise, so their sensitivity is uniform.
%
%   FOUR IDENTITIES, all exact in the rationals the tables came from:
%     every velocity row sums to 0, and every position row to 1/12 - the
%     functional applied to the constant 1 is the degree-0 moment and does
%     not depend on which node the row belongs to, so the PREDICTOR rows obey
%     it too;
%     bPredictStep sums to 1/2, the extra half coming from the extrapolation
%     weights, which sum to 1 on a constant;
%     bCorrect and aCorrect ARE the last summed rows, bit for bit - the
%     corrector is the reconstruction at the last stencil node;
%     bPredictStep is bPredict plus half the extrapolation weights, to within
%     the one rounding that forming it in double would cost.
M = C.M;
worst = iWorstInit();

for i = 1:M
    worst = iWorse(worst, abs(sum(C.bSummed(i, :))), ...
        iRoundoff(M, sum(abs(C.bSummed(i, :)))));
    worst = iWorse(worst, abs(sum(C.aSummed(i, :)) - 1 / 12), ...
        iRoundoff(M, sum(abs(C.aSummed(i, :))) + 1 / 12));
end
for nm = ["bPredict", "bCorrect"]
    worst = iWorse(worst, abs(sum(C.(nm))), iRoundoff(M, sum(abs(C.(nm)))));
end
for nm = ["aPredict", "aCorrect"]
    worst = iWorse(worst, abs(sum(C.(nm)) - 1 / 12), ...
        iRoundoff(M, sum(abs(C.(nm))) + 1 / 12));
end
worst = iWorse(worst, abs(sum(C.bPredictStep) - 1 / 2), ...
    iRoundoff(M, sum(abs(C.bPredictStep)) + 1 / 2));
r = iAdd(r, "row identities, sums", worst.res, worst.tol);

% THE EXACT RELATIONS ARE A SEPARATE ROW, and the reason is that their
% tolerances are the SMALLEST REPRESENTABLE ones rather than a modelled
% allowance. A margin test - "no residual may sit within 10x of its
% tolerance, or the tolerance is doing the work" - is a sound rule for a
% roundoff model and a meaningless one for a criterion that is already at
% the floor. Mixing them into one row made the margin test fail at order 5
% on a residual of exactly one ulp, which was the test being wrong, not the
% table.
exact = iWorstInit();

% The corrector rows are the last summed rows. Both are correctly rounded
% doubles of the same rational, so the tolerance is genuinely zero.
exact = iWorse(exact, max(abs(C.bCorrect - C.bSummed(end, :))), 0);
exact = iWorse(exact, max(abs(C.aCorrect - C.aSummed(end, :))), 0);

% bPredictStep = bPredict + ext/2. The two doubles were rounded from
% different rationals, so one ulp of the larger is the right allowance.
ext = iExtrapolation(C.nodes);
delta = C.bPredictStep - (C.bPredict + ext / 2);
exact = iWorse(exact, max(abs(delta)), max(eps(C.bPredictStep)));

r = iAdd(r, "row identities, exact and ulp", exact.res, exact.tol);
end

% =========================================================================
function w = iExtrapolation(nodes)
%IEXTRAPOLATION L_k one step past the stencil, as doubles.
%   The same alternating binomials the generator derives in exact rationals.
%   Computed rather than stored because they are small integers a double
%   holds exactly - at order 14 the widest is nchoosek(15, 7) = 6435 - so
%   there is no rounding here to disagree about.
M = numel(nodes);
x = nodes(end) + 1;
w = zeros(1, M);
for i = 1:M
    k = nodes(i);
    others = nodes(nodes ~= k);
    w(i) = prod(x - others) / prod(k - others);
end
end

% =========================================================================
function f = iFactorial(n)
%IFACTORIAL Factorial as a double. n <= 15 here, so it is exact.
f = 1;
for k = 2:n
    f = f * k;
end
end

function order = leadingArguments(order)
% The optional positional arguments, as the arguments block declared them.
arguments
    order (1, 1) = "all"
end
end

function data = dataArguments(data)
% The data this function takes by name: what is no option (options standard, section 2).
arguments
    data.Tables struct = struct.empty(1, 0)
end
end
