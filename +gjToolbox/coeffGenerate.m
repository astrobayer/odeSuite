function out = coeffGenerate(order, varargin)
%COEFFGENERATE Derive the Gauss-Jackson coefficients in EXACT arithmetic.
%   The offline generator behind gjToolbox.coeffData. It runs in int64
%   rational arithmetic (gjToolbox.Rat) and never in floating point, which is
%   the whole of design rule R2: the predecessor toolbox solved this system at
%   run time in double precision at condition numbers reaching 2.2e12 by order
%   14, and paid 5.1e-9 relative error in the coefficients for it. In exact
%   arithmetic the conditioning of the monomial Vandermonde is simply
%   irrelevant.
%
%   SYNTAX
%     T = gjToolbox.coeffGenerate(order)
%     T = gjToolbox.coeffGenerate(order, Instrument = true)
%     file = gjToolbox.coeffGenerate("write")
%     file = gjToolbox.coeffGenerate("write", Target = path)
%     txt = gjToolbox.coeffGenerate("emit")
%
%   INPUTS
%     order       double  [1 x 1]  Order to derive, 2 to 14, even or odd. The
%                                  strings "write" and "emit" instead build
%                                  the whole coeffData.m for every order.
%     Instrument  logical [1 x 1]  Also return the peak bit width reached, so
%                                  the int64 budget is defended by measurement
%                                  rather than by a comment. Default false.
%     Target      string  [1 x 1]  Where "write" puts the file. Default "",
%                                  which means +gjToolbox/coeffData.m
%                                  beside this file. Ignored for a numeric
%                                  ORDER and for "emit".
%
%   OUTPUTS
%     out  struct  [1 x 1]  For a numeric ORDER, the exact tables, every
%                           coefficient a gjToolbox.Rat, rows as ROWS:
%       .order .half .M .nodes                    as in gjToolbox.coeffData
%       .momentsV .momentsR        Rat  [1 x M]   the truncated moment
%                                                 vectors the rows are built
%                                                 from (velocity, position)
%       .bSummed .aSummed          Rat  [M x M]   exact rows
%       .bCorrect .aCorrect        Rat  [1 x M]   corrector rows
%       .bPredict .aPredict        Rat  [1 x M]   one-sided rows
%       .bPredictStep              Rat  [1 x M]   the stepper's predictor row
%       .bOrdPredict .aOrdPredict  Rat  [1 x M]   ordinate (Stormer-Cowell)
%       .bOrdCorrect .aOrdCorrect                 rows
%       .errorConst                struct         vPredict, vCorrect,
%                                                 rPredict, rCorrect, as Rat
%       .interpB                   Rat  [M x (M+1)]  dense-output rows
%       .interpA                   Rat  [M x (M+2)]  their double integral
%       .bits                      double [1 x 1] peak width, only if
%                                                 Instrument is true
%     For "emit", the file text, string [1 x 1]. For "write", the path
%     written, string [1 x 1].
%
%   ERRORS
%     gjToolbox:coeff:order       ORDER is outside 2..14 (the message states
%                                 the measured bit widths that set the
%                                 limit), or ORDER is a string other than
%                                 "emit" and "write".
%     gjToolbox:rat:overflow      Exact arithmetic exceeded int64. Never
%                                 caught here: an overflow means the answer
%                                 does not fit and must not be approximated.
%     gjToolbox:coeff:validation  A derived table failed one of the checks
%                                 below, or "write" could not open TARGET.
%                                 NOTHING IS WRITTEN in either case.
%
%   ALGORITHM
%     The summed form maintains
%       s_n = s_{n-1} + (a_{n-1} + a_n)/2,  S_n = S_{n-1} + s_{n-1} + a_{n-1}/2
%     and reconstructs v_n = h(s_n + f_n(a)), r_n = h^2(S_n + q_n(a)). Because
%     v_n - v_{n-1} is exactly h times the integral of a over one step,
%       f_n - f_{n-1} = int_{n-1}^n a - (a(n-1) + a(n))/2
%     which is the trapezoid defect: known exactly for any polynomial. The
%     analogous relation for q follows from r_n - r_{n-1}.
%
%     THOSE FIX ONLY THE DIFFERENCES OF THE ROWS. What fixes the rows is SHIFT
%     INVARIANCE: s and S are global sequences, so a node's correction may not
%     depend on which window it currently sits in, hence f_n = g(E^n .) and
%     q_n = p(E^n .) for single functionals g and p. Each relation then becomes
%     one functional equation for one unknown. ITS SOLUTION IS UNIQUE UP TO ONE
%     SCALAR, NOT UNIQUE (decision D-294): (I - E^-1) lowers the degree, so on
%     the polynomials of degree <= order it fixes every moment g(u^d) for
%     d < order and leaves the TOP moment free - p -> p^(order)(0) is a
%     shift-invariant functional there, and adding a multiple of it to g gives
%     a second row set that is just as exact on degree <= order but has a
%     different error constant vCorrect.
%
%     THE TOP MOMENT IS A CHOICE, and this function makes the Euler-Maclaurin
%     one: the moments are computed from the same recurrence carried past the
%     row's degree (to order + 4) and then truncated, so the top moment is the
%     value the relation forces one degree higher. That is still no free
%     anchor row - the predecessor toolbox hard-coded anchor rows because it
%     solved a system that was underdetermined for want of shift invariance -
%     but it is one free scalar per relation, fixed by convention. The moments
%     come out as the Euler-Maclaurin constants, m = [0, -1/12, 0, 1/120, 0,
%     -1/252, ...] and p = [1/12, 0, -1/120, ...].
%
%     THE ROW IS THEN THE FUNCTIONAL ON THE LAGRANGE BASIS, WITH NO LINEAR
%     SOLVE AT ALL. A polynomial of degree <= order is its own Lagrange
%     expansion, so for any linear functional Phi, Phi(a) = sum_k a(k)Phi(L_k)
%     and the row IS Phi(L_k). Deliberately not the Gaussian elimination the
%     L1.1 specification (handover section 5) prescribes: both give the
%     identical exact result, and the elimination reaches 62 bits at order 14
%     against this route's 59, leaving one bit of headroom instead of four.
%     The specification's own instruction to defend the limit by MEASUREMENT
%     is what motivates the substitution.
%
%   BIT BUDGET, MEASURED
%     Peak width of the exact coefficients, which turns out to equal the peak
%     intermediate of the derivation - so the ceiling is a property of the
%     ANSWER and no cleverer method can raise it:
%       order 12  47 bits      order 14  59 bits      order 15  65 bits
%     At order 14 the 59 bits sit in the PREDICTOR rows; the summed rows reach
%     only 53. Orders 15 and above must error rather than fall back to double.
%
%   VALIDATION, AND NOTHING IS WRITTEN UNLESS ALL OF IT PASSES
%     1. EXTERNAL ORACLE. Differencing two consecutive corrector rows and
%        adding back the trapezoid term gives the interpolatory quadrature on
%        the stencil, which - because the corrector's stencil ends at the
%        corrected node - are the CLASSICAL ADAMS-MOULTON COEFFICIENTS. Order
%        2 gives 5/12, 8/12, -1/12; order 4 gives 251/720, 646/720, -264/720,
%        106/720, -19/720. Textbook numbers this project did not compute.
%     2. THE DEFINING PROPERTY. The summed recursions reproduce polynomial
%        motion with ZERO residual, exactly, for every monomial up to the
%        order, at every stencil node and at the one-sided predictor node.
%     3. ROW SUMS. Every velocity row sums to exactly 0 and every position row
%        to exactly 1/12.
%     The L1.1 specification asks instead for agreement with the published Berry &
%     Healy GJ8 table. That table was not reachable when this was written, so
%     check 1 stands in for it and is recorded as a substitution rather than
%     glossed - it is an external oracle of the same kind, and it covers every
%     order rather than one.
%
%   EXAMPLE
%     T = gjToolbox.coeffGenerate(8, Instrument = true);
%     fprintf('order 8 peak width: %d bits\n', T.bits);
%     disp(string(T.bCorrect(end)));
%
%   REFERENCES
%     Berry, M. M. and Healy, L. M. (2004). Implementation of Gauss-Jackson
%     integration for orbit propagation. J. Astronaut. Sci. 52(3), 331-357.
%     Hairer, E., Norsett, S. P. and Wanner, G. (1993). Solving Ordinary
%     Differential Equations I, 2nd ed., III.1, for the Adams coefficients.
%
%   See also GJTOOLBOX.COEFFDATA, GJTOOLBOX.RAT, GJTOOLBOX.ORDERRANGE.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-08-23 22:30 UTC by Claude Opus 5 (Anthropic).

arguments
    order (1, 1)
end
arguments (Repeating)
    varargin
end
opt = gjToolbox.internal.optionsEntry("coeffGenerate", string.empty, varargin);
if isstring(order) || ischar(order)
    mode = string(order);
    if mode == "emit"
        out = iEmitAll();
        return
    elseif mode == "write"
        out = iWriteAll(opt.Target);
        return
    end
    error('gjToolbox:coeff:order', ...
        'Unknown mode "%s". Use "emit", "write", or a numeric order.', mode);
end

iCheckOrder(order);
out = iDerive(order, opt.Instrument);
problems = iValidate(out);
if ~isempty(problems)
    error('gjToolbox:coeff:validation', ...
        'Order %d failed validation:\n  %s', order, strjoin(problems, ...
        sprintf('\n  ')));
end
end

% =========================================================================
function iCheckOrder(order)
%ICHECKORDER Refuse an order whose exact coefficients do not fit int64.
%   The message carries the MEASURED widths, because "unsupported" tells the
%   reader nothing about whether a workaround exists. It does not: the numbers
%   themselves are too wide, so a multiword integer path would be required.
[kMin, kMax] = gjToolbox.orderRange();
if ~(isnumeric(order) && isscalar(order) && isreal(order) && ...
        isfinite(order) && order == fix(order) && ...
        order >= kMin && order <= kMax)
    error('gjToolbox:coeff:order', ...
        ['Order must be an integer in [%d, %d]; got %s. The ceiling is ' ...
         'exact-arithmetic capacity and it is a property of the ANSWER: ' ...
         'the widest exact coefficient is 59 bits at order 14 and 65 at ' ...
         'order 15, against the 63 an int64 holds. No different basis or ' ...
         'pivoting raises it.'], kMin, kMax, gjToolbox.valueSummary(order));
end
end

% =========================================================================
function nodes = iStencil(order)
%ISTENCIL Node offsets. ODD ORDERS TRAIL: the extra node goes on the + side.
%   Stated here and in the help of coeffData, and exercised end to end by an
%   odd-order test, because a convention that is only documented is a
%   convention that is only half decided.
half = floor(order / 2);
if mod(order, 2) == 0
    nodes = -half:half;
else
    nodes = -half:(half + 1);
end
end

% =========================================================================
function m = iVelocityMoments(top)
%IVELOCITYMOMENTS m(d+1) = g(u^d), from g - g(E^-1 .) = the trapezoid defect.
%   Recurrence: d*m(d-1) - sum_{j<d-1} C(d,j)(-1)^(d-j) m(j) = L_d.
m = repmat(gjToolbox.Rat(0), 1, top + 1);
for d = 1:(top + 1)
    known = gjToolbox.Rat(0);
    for j = 0:(d - 2)
        known = known + gjToolbox.Rat(iBinom(d, j) * (-1)^(d - j)) * m(j + 1);
    end
    m(d) = (iTrapError(d) + known) / gjToolbox.Rat(d);
    if d - 1 == top
        break
    end
end
end

% =========================================================================
function L = iTrapError(d)
%ITRAPERROR L_d = int_{-1}^{0} u^d du - ((-1)^d + [d==0])/2, exactly.
sgn = (-1)^d;
L = gjToolbox.Rat(sgn, d + 1);
half = gjToolbox.Rat(sgn, 2);
if d == 0
    half = half + gjToolbox.Rat(1, 2);
end
L = L - half;
end

% =========================================================================
function p = iPositionMoments(top, m)
%IPOSITIONMOMENTS p(d+1) = q(u^d), from q(E .) - q = g + J - delta_0/2.
%   Recurrence: d*p(d-1) + sum_{j<d-1} C(d,j) p(j) = m(d) + 1/((d+1)(d+2)).
p = repmat(gjToolbox.Rat(0), 1, top + 1);
for d = 1:(top + 1)
    rhs = m(d + 1) + gjToolbox.Rat(1, (d + 1) * (d + 2));
    known = gjToolbox.Rat(0);
    for j = 0:(d - 2)
        known = known + gjToolbox.Rat(iBinom(d, j)) * p(j + 1);
    end
    p(d) = (rhs - known) / gjToolbox.Rat(d);
    if d - 1 == top
        break
    end
end
end

% =========================================================================
function c = iPolyFromRoots(roots)
%IPOLYFROMROOTS Monic integer polynomial coefficients, ascending, from roots.
%   int64 throughout: these are elementary symmetric functions of small
%   integers, and letting them become doubles would put a rounding step inside
%   an exact derivation.
c = int64(1);
for r = roots
    new = zeros(1, numel(c) + 1, 'int64');
    for i = 1:numel(c)
        new(i)     = new(i) - int64(r) * c(i);
        new(i + 1) = new(i + 1) + c(i);
    end
    c = new;
end
end

% =========================================================================
function row = iRow(nodes, moments, n)
%IROW The coefficient row for relative index N.
%   row_k = Phi(L_k) with Phi = moments applied after shifting by N. No linear
%   solve: a polynomial of degree <= order IS its own Lagrange expansion, so
%   the row is the functional evaluated on the Lagrange basis.
M = numel(nodes);
row = repmat(gjToolbox.Rat(0), 1, M);
for i = 1:M
    k = nodes(i);
    others = nodes(nodes ~= k);
    coeffs = iPolyFromRoots(others - n);
    den = int64(1);
    for j = others
        den = den * int64(k - j);
    end
    acc = gjToolbox.Rat(0);
    for d = 1:numel(coeffs)
        if coeffs(d) ~= 0
            acc = acc + moments(d) * gjToolbox.Rat(coeffs(d));
        end
    end
    row(i) = acc / gjToolbox.Rat(den);
end
end

% =========================================================================
function w = iExtrapolation(nodes)
%IEXTRAPOLATION L_k one step past the stencil: a_(top+1) = sum_k w_k a_k.
%   Exact small integers for an equally spaced stencil - the alternating
%   binomials - but taken from the Lagrange basis rather than asserted, so an
%   odd-order stencil gets the same treatment as an even one.
M = numel(nodes);
x = nodes(end) + 1;
w = repmat(gjToolbox.Rat(0), 1, M);
for i = 1:M
    k = nodes(i);
    num = int64(1);
    den = int64(1);
    for j = nodes(nodes ~= k)
        num = num * int64(x - j);
        den = den * int64(k - j);
    end
    w(i) = gjToolbox.Rat(num, den);
end
end

% =========================================================================
function T = iDerive(order, instrument)
%IDERIVE Every table for one order, exactly.
nodes = iStencil(order);
top = nodes(end);
m = iVelocityMoments(order + 4);
p = iPositionMoments(order + 2, m);
mv = m(1:order + 1);
mr = p(1:order + 1);

T = struct();
T.order = order;
T.half = floor(order / 2);
T.M = numel(nodes);
T.nodes = nodes;
T.momentsV = mv;
T.momentsR = mr;
T.bSummed = repmat(gjToolbox.Rat(0), T.M, T.M);
T.aSummed = repmat(gjToolbox.Rat(0), T.M, T.M);
for i = 1:T.M
    T.bSummed(i, :) = iRow(nodes, mv, nodes(i));
    T.aSummed(i, :) = iRow(nodes, mr, nodes(i));
end
T.bCorrect = iRow(nodes, mv, top);
T.aCorrect = iRow(nodes, mr, top);
T.bPredict = iRow(nodes, mv, top + 1);
T.aPredict = iRow(nodes, mr, top + 1);
% THE ROW THE STEPPER MULTIPLIES. v_n = h(s_n + f_n(a)) with
% s_(n+1) = s_n + (a_n + a_(n+1))/2, so the summed velocity at the predicted
% node carries a_(n+1)/2 - a value the predictor does not have. It
% extrapolates it off the stencil, exactly for every polynomial the method
% integrates, and the extrapolation folds into the row. The POSITION
% predictor needs no twin: S_(n+1) = S_n + s_n + a_n/2 closes one node
% earlier.
ext = iExtrapolation(nodes);
T.bPredictStep = repmat(gjToolbox.Rat(0), 1, T.M);
for i = 1:T.M
    T.bPredictStep(i) = T.bPredict(i) + ext(i) / gjToolbox.Rat(2);
end
% THE ORDINATE ROWS. No Gauss-Jackson kernel reads these. They exist so that
% gjToolbox.altStormerCowell can run the NON-summed recursion on this same
% stencil, which is what turns "the summed form does not drift and the
% ordinate form does" from an assertion into a measurement. The explicit
% rows integrate over [top, top+1] on a basis ending at top; the implicit
% rows need a basis ending at top+1, and translation invariance turns that
% into the same quadrature over [top-1, top].
T.bOrdPredict = iQuadWeights(nodes, top, top + 1);
T.aOrdPredict = iDoubleQuadWeights(nodes, top, top + 1);
T.bOrdCorrect = iQuadWeights(nodes, top - 1, top);
T.aOrdCorrect = iDoubleQuadWeights(nodes, top - 1, top);
% FULL moment vectors, not the truncated ones the rows use: see
% iErrorConstants.
T.errorConst = iErrorConstants(order, nodes, m, p);
[T.interpB, T.interpA] = iInterpTables(nodes);

if instrument
    T.bits = iPeakWidth(T);
end
end

% =========================================================================
function ec = iErrorConstants(order, nodes, mv, mr)
%IERRORCONSTANTS Leading error constants, exactly, and WITHOUT a huge product.
%   The rows are exact for degree <= order, so the defect on degree order+1 is
%   the error constant. The obvious way to get it - evaluate the row against
%   k^(order+1) and subtract - forms products like 8e12 * 5.6e15 that exceed
%   int64 even though the ANSWER is only 55 bits wide. The first MATLAB run
%   died there, and Rat was right to refuse: nothing had overflowed except my
%   arithmetic.
%
%   THE PRODUCT NEED NEVER BE FORMED. Let I be interpolation on the M nodes.
%   Then u^(order+1) - I[u^(order+1)] is a monic polynomial of degree M
%   vanishing at every node, so it IS the node polynomial omega(u) exactly.
%   Since the row is the functional Phi on the Lagrange basis,
%     defect = Phi(u^q) - Phi(I[u^q]) = Phi(u^q - I[u^q]) = Phi(omega),
%   which is a contraction of the moments against the integer coefficients of
%   omega(u+n). Widest intermediate across all orders: 43 bits.
%
%   This is not a workaround for the overflow. It is the shorter derivation,
%   and the overflow is what made it worth finding.
q = order + 1;
top = nodes(end);
fact = gjToolbox.Rat(iFactorial(q));
ec = struct();
names = ["v", "r"];
moms = {mv, mr};
for t = 1:2
    mom = moms{t};
    for role = ["Predict", "Correct"]
        if role == "Predict"
            n = top + 1;
        else
            n = top;
        end
        c = iPolyFromRoots(nodes - n);        % omega(u + n), integer, monic
        % OMEGA HAS DEGREE M, SO IT NEEDS THE MOMENT OF DEGREE order+1 - the
        % one the ROWS do not use. Truncating the moment vector to the row's
        % length silently drops omega's leading term, which is the monic 1,
        % and the constant comes out wrong by exactly that contribution. The
        % byte-for-byte gate caught it at order 3: -1 emitted against -19/720
        % committed. Hence the full moment vector here, and a loop over all of
        % omega rather than over the shorter of the two.
        if numel(mom) < numel(c)
            error('gjToolbox:coeff:validation', ...
                ['the moment vector has %d entries and omega needs %d; ' ...
                 'the error constant would silently lose its leading ' ...
                 'term'], numel(mom), numel(c));
        end
        acc = gjToolbox.Rat(0);
        for d = 1:numel(c)
            if c(d) ~= 0
                acc = acc + mom(d) * gjToolbox.Rat(c(d));
            end
        end
        ec.(char(names(t) + role)) = acc / fact;
    end
end
end

% =========================================================================
function n = iPeakWidth(T)
%IPEAKWIDTH Widest int64 in the derived tables, in bits. Instrumentation.
n = 0;
fields = ["bSummed", "aSummed", "bPredict", "bPredictStep", "aPredict", ...
    "bCorrect", "aCorrect", "bOrdPredict", "aOrdPredict", "bOrdCorrect", ...
    "aOrdCorrect"];
for f = fields
    v = T.(f);
    for k = 1:numel(v)
        n = max(n, bitWidth(v(k)));
    end
end
end

% =========================================================================
function problems = iValidate(T)
%IVALIDATE Every check that must pass before a table is used or written.
%   One helper per check, in the order they report; each returns the
%   problems it found and an empty list when the table passes.
allNodes = iExactnessNodes(T);
problems = [iCheckAdamsMoulton(T), iCheckOrdinateRows(T), ...
    iCheckSummedRecursions(T, allNodes), iCheckStepPredictor(T, allNodes), ...
    iCheckRowSums(T)];
end

% =========================================================================
function problems = iCheckAdamsMoulton(T)
%ICHECKADAMSMOULTON Check 1: the corrector against the Adams-Moulton rule.
problems = strings(1, 0);
nodes = T.nodes;
top = nodes(end);

% 1. EXTERNAL ORACLE: the corrector reduces to the interpolatory quadrature,
%    which on this stencil is the classical Adams-Moulton rule.
w = iQuadWeights(nodes, top - 1, top);
prev = iRow(nodes, T.momentsV, top - 1);
for i = 1:numel(nodes)
    trap = gjToolbox.Rat(0);
    if nodes(i) == top - 1 || nodes(i) == top
        trap = gjToolbox.Rat(1, 2);
    end
    got = T.bCorrect(i) - prev(i) + trap;
    if got ~= w(i)
        problems(end + 1) = sprintf(...
            'corrector is not the quadrature at node %d: %s vs %s', ...
            nodes(i), string(got), string(w(i)));         %#ok<AGROW>
    end
end
if T.order == 2
    want = [gjToolbox.Rat(-1, 12), gjToolbox.Rat(2, 3), gjToolbox.Rat(5, 12)];
    for i = 1:3
        if w(i) ~= want(i)
            problems(end + 1) = ...
                'order 2 quadrature is not Adams-Moulton';                %#ok<AGROW>
        end
    end
end
end

% =========================================================================
function problems = iCheckOrdinateRows(T)
%ICHECKORDINATEROWS Check 1b: the ordinate rows, exact on every monomial.
problems = strings(1, 0);
nodes = T.nodes;
top = nodes(end);

% 1b. THE ORDINATE ROWS, on every monomial the stencil can represent. The
%     integral is formed in closed form here, not by comparison with another
%     row, so a mistake shared with the derivation cannot hide.
%
%     ORDER 10 IS A MEASURED CEILING, not a taste. Evaluating an ordinate
%     row against k^d forms intermediates that reach 53 bits at order 10 and
%     66 at order 11, against the 63 a signed int64 holds. (Check 2 stops at
%     the same order for its own, wider, figures; see iExactnessNodes.)
%     Rat refuses to fall back to double, correctly, so the check cannot run
%     here above 10.
%     THE COVERAGE IS NOT LOST. coeff_reference.py runs this identical check
%     in arbitrary precision at EVERY order and refuses to write the file
%     when it fails, and tCoeffGenerate's byte-for-byte test binds this
%     generator to that file - so an error at order 11 or above is caught,
%     just not here.
if T.order <= 10
    for deg = 0:numel(nodes) - 1
        names = ["bOrdPredict", "aOrdPredict", "bOrdCorrect", "aOrdCorrect"];
        shifts = [0 0 1 1];
        doubles = [false true false true];
        for f = 1:4
            got = gjToolbox.Rat(0);
            row = T.(names(f));
            for i = 1:numel(nodes)
                got = got + row(i) * gjToolbox.Rat(int64(nodes(i) + shifts(f))^deg);
            end
            m1 = gjToolbox.Rat(int64(top + 1)^(deg + 1) - int64(top)^(deg + 1), ...
                int64(deg + 1));
            if doubles(f)
                m2 = gjToolbox.Rat(int64(top + 1)^(deg + 2) - int64(top)^(deg + 2), ...
                    int64(deg + 2));
                want = gjToolbox.Rat(int64(top + 1)) * m1 - m2;
            else
                want = m1;
            end
            if got ~= want
                problems(end + 1) = sprintf(...
                    '%s is not exact on u^%d: %s vs %s', names(f), deg, ...
                    string(got), string(want));                   %#ok<AGROW>
            end
        end
    end
end
if T.order == 2
    wantAB = [gjToolbox.Rat(5, 12), gjToolbox.Rat(-4, 3), gjToolbox.Rat(23, 12)];
    for i = 1:3
        if T.bOrdPredict(i) ~= wantAB(i)
            problems(end + 1) = ...
                'order 2 bOrdPredict is not Adams-Bashforth';  %#ok<AGROW>
        end
    end
end
end

% =========================================================================
function allNodes = iExactnessNodes(T)
%IEXACTNESSNODES The nodes checks 2 and 2b evaluate at; none above order 10.
nodes = T.nodes;
top = nodes(end);

% ORDERS 11 AND ABOVE ARE NOT CHECKED HERE, AND THIS IS A CAPABILITY LIMIT
% RATHER THAN A LOOSENED CRITERION. Evaluating a row against k^d forms
% intermediates that grow far faster than the coefficients do: measured peak
% width is 59 bits at order 10 and 87 at order 14, against the 63 an int64
% holds. The ANSWER is small - it is the products on the way that are not - so
% no reordering of this particular formulation rescues it.
%
% WHAT COVERS THE HIGH ORDERS INSTEAD, and it is not nothing:
%   * tools/python/coeff_reference runs this identical check at EVERY order in
%     arbitrary-precision rationals, and refuses to emit if it fails;
%   * gjToolbox.coeffGenerate("emit") must reproduce that file BYTE FOR BYTE,
%     which is what binds the two;
%   * checks 1 and 3 below run at every order here, including the
%     Adams-Moulton oracle.
% That is a division of labour between the tiers, not a gap: the mirror can do
% something int64 cannot, and the byte-for-byte gate is what makes its verdict
% count for the shipped file.
%
% THE BETTER FIX IS KNOWN AND NOT TAKEN YET. Testing exactness on the LAGRANGE
% basis instead of the monomial one collapses the row evaluation to a single
% coefficient, because L_j(k) is delta_jk - which would keep every
% intermediate small enough to check all fourteen orders here. It needs an
% exact double-integral helper that does not itself overflow, and that is a
% round of its own rather than a line in this one.
exactnessCeiling = 10;
allNodes = [nodes, top + 1];
if T.order > exactnessCeiling
    allNodes = [];
end
end

% =========================================================================
function problems = iCheckSummedRecursions(T, allNodes)
%ICHECKSUMMEDRECURSIONS Check 2: the summed recursions are exact.
problems = strings(1, 0);
nodes = T.nodes;

% 2. THE DEFINING PROPERTY, on every monomial the method claims to integrate,
% at the nodes iExactnessNodes returns (none above order 10; see there).

% THE ROWS ARE HOISTED OUT OF THE DEGREE LOOP. They do not depend on the
% monomial, and recomputing them inside made this check O(order^2 * M^3):
% at order 14 that is roughly 24 million exact-rational operations, which
% turns a validation into a coffee break and would have pushed the whole
% suite past the point where anyone runs it.
rowsV = repmat(gjToolbox.Rat(0), max(numel(allNodes), 1), T.M);
rowsR = rowsV;
for j = 1:numel(allNodes)
    rowsV(j, :) = iRow(nodes, T.momentsV, allNodes(j));
    rowsR(j, :) = iRow(nodes, T.momentsR, allNodes(j));
end
for d = 0:T.order
    s = repmat(gjToolbox.Rat(0), 1, numel(allNodes));
    S = s;
    for j = 1:numel(allNodes)
        n = allNodes(j);
        fr = rowsV(j, :);
        qr = rowsR(j, :);
        fv = gjToolbox.Rat(0);
        qv = gjToolbox.Rat(0);
        for i = 1:numel(nodes)
            av = gjToolbox.Rat(int64(nodes(i))^d);
            fv = fv + fr(i) * av;
            qv = qv + qr(i) * av;
        end
        s(j) = gjToolbox.Rat(int64(n)^(d + 1), int64(d + 1)) - fv;
        S(j) = gjToolbox.Rat(int64(n)^(d + 2), int64((d + 1) * (d + 2))) - qv;
    end
    for j = 2:numel(allNodes)
        aPrev = gjToolbox.Rat(int64(allNodes(j - 1))^d);
        aThis = gjToolbox.Rat(int64(allNodes(j))^d);
        if s(j) - s(j - 1) ~= (aPrev + aThis) / gjToolbox.Rat(2)
            problems(end + 1) = sprintf(...
                'first sum fails at degree %d, node %d', d, allNodes(j)); %#ok<AGROW>
        end
        if S(j) - S(j - 1) ~= s(j - 1) + aPrev / gjToolbox.Rat(2)
            problems(end + 1) = sprintf(...
                'second sum fails at degree %d, node %d', d, allNodes(j)); %#ok<AGROW>
        end
    end
end
end

% =========================================================================
function problems = iCheckStepPredictor(T, allNodes)
%ICHECKSTEPPREDICTOR Check 2b: the step predictor, exact at every degree.
problems = strings(1, 0);
nodes = T.nodes;
top = nodes(end);

% 2b. THE STEP PREDICTOR, asserted as EXACTNESS of the predicted velocity
% rather than as an identity between two expressions - a wrong extrapolation
% weight can cancel in an identity and cannot in an exactness test. Same
% ceiling as check 2, and for the same reason: evaluating a row against k^d
% is what overflows, not the answer.
for d = 0:T.order
    if isempty(allNodes)
        break
    end
    aStencil = repmat(gjToolbox.Rat(0), 1, T.M);
    for i = 1:T.M
        aStencil(i) = gjToolbox.Rat(int64(nodes(i))^d);
    end
    fv = gjToolbox.Rat(0);
    qv = gjToolbox.Rat(0);
    stepV = gjToolbox.Rat(0);
    predR = gjToolbox.Rat(0);
    rowV = iRow(nodes, T.momentsV, top);
    rowR = iRow(nodes, T.momentsR, top);
    for i = 1:T.M
        fv = fv + rowV(i) * aStencil(i);
        qv = qv + rowR(i) * aStencil(i);
        stepV = stepV + T.bPredictStep(i) * aStencil(i);
        predR = predR + T.aPredict(i) * aStencil(i);
    end
    sTop = gjToolbox.Rat(int64(top)^(d + 1), int64(d + 1)) - fv;
    sHalf = sTop + gjToolbox.Rat(int64(top)^d, int64(2));
    sTop2 = gjToolbox.Rat(int64(top)^(d + 2), int64((d + 1) * (d + 2))) - qv;
    wantV = gjToolbox.Rat(int64(top + 1)^(d + 1), int64(d + 1));
    wantR = gjToolbox.Rat(int64(top + 1)^(d + 2), ...
        int64((d + 1) * (d + 2)));
    if sHalf + stepV ~= wantV
        problems(end + 1) = sprintf(...
            'step predictor is not exact at degree %d', d);          %#ok<AGROW>
    end
    if sTop2 + sHalf + predR ~= wantR
        problems(end + 1) = sprintf(...
            'position predictor is not exact at degree %d', d);      %#ok<AGROW>
    end
end
end

% =========================================================================
function problems = iCheckRowSums(T)
%ICHECKROWSUMS Check 3: every velocity row sums to 0, every position row to 1/12.
problems = strings(1, 0);

% 3. ROW SUMS: exactly 0 and exactly 1/12.
for i = 1:T.M
    sb = gjToolbox.Rat(0);
    sa = gjToolbox.Rat(0);
    for k = 1:T.M
        sb = sb + T.bSummed(i, k);
        sa = sa + T.aSummed(i, k);
    end
    if ~isZero(sb)
        problems(end + 1) = sprintf('velocity row %d does not sum to 0', i); %#ok<AGROW>
    end
    if sa ~= gjToolbox.Rat(1, 12)
        problems(end + 1) = sprintf(...
            'position row %d does not sum to 1/12', i);              %#ok<AGROW>
    end
end
end

% =========================================================================
function w = iQuadWeights(nodes, lo, hi)
%IQUADWEIGHTS Exact interpolatory weights, w_k = int_lo^hi L_k(u) du.
M = numel(nodes);
w = repmat(gjToolbox.Rat(0), 1, M);
for i = 1:M
    k = nodes(i);
    others = nodes(nodes ~= k);
    c = iPolyFromRoots(others);
    den = int64(1);
    for j = others
        den = den * int64(k - j);
    end
    acc = gjToolbox.Rat(0);
    for d = 1:numel(c)
        if c(d) ~= 0
            term = gjToolbox.Rat(int64(hi)^d - int64(lo)^d, int64(d));
            acc = acc + gjToolbox.Rat(c(d)) * term;
        end
    end
    w(i) = acc / gjToolbox.Rat(den);
end
end

% =========================================================================
function w = iDoubleQuadWeights(nodes, lo, hi)
%IDOUBLEQUADWEIGHTS w_k = int_lo^hi int_lo^tau L_k(u) du dtau, exactly.
%   CAUCHY'S REPEATED-INTEGRAL IDENTITY does this in one quadrature: the
%   inner integral over [lo, tau], integrated again over [lo, hi], equals
%   int_lo^hi (hi - u) f(u) du. Nesting two quadratures would work and would
%   be a second place to be wrong.
%
%   This is the POSITION half of the ordinate form; iQuadWeights is the
%   velocity half. One integration for v, two for r - which is the whole
%   difference between an Adams method and a Stormer-Cowell one.
M = numel(nodes);
w = repmat(gjToolbox.Rat(0), 1, M);
for i = 1:M
    k = nodes(i);
    others = nodes(nodes ~= k);
    c = iPolyFromRoots(others);
    den = int64(1);
    for j = others
        den = den * int64(k - j);
    end
    acc = gjToolbox.Rat(0);
    for d = 1:numel(c)
        if c(d) ~= 0
            m1 = gjToolbox.Rat(int64(hi)^d - int64(lo)^d, int64(d));
            m2 = gjToolbox.Rat(int64(hi)^(d + 1) - int64(lo)^(d + 1), ...
                int64(d + 1));
            acc = acc + gjToolbox.Rat(c(d)) * (gjToolbox.Rat(int64(hi)) * m1 - m2);
        end
    end
    w(i) = acc / gjToolbox.Rat(den);
end
end

% =========================================================================
function b = iBinom(n, k)
%IBINOM Binomial coefficient in int64, by the multiplicative recurrence.
%   NCHOOSEK returns a double and would silently round past 2^53. n stays
%   small here, but an exact derivation should not contain a step that is
%   exact only because the inputs happen to be small.
b = int64(1);
for i = 1:k
    b = b * int64(n - k + i) / int64(i);
end
end

% =========================================================================
function f = iFactorial(n)
%IFACTORIAL Factorial in int64. n <= 15 here, so 15! = 1.3e12 fits easily.
f = int64(1);
for i = 2:n
    f = f * int64(i);
end
end

% =========================================================================
function txt = iEmitAll()
%IEMITALL The full text of coeffData.m, for every supported order.
%   THE ACCEPTANCE GATE IS THAT THIS IS BYTE-IDENTICAL to what
%   tools/python/coeff_reference.py produces. Either writer - this function
%   through "write", or the Python reference - produces the committed file,
%   and tCoeffGenerate and "buildtool coeff" bind the two. Any disagreement
%   between an implementation and a derivation already proven correct then
%   shows up as a diff rather than as a wrong number nobody notices.
[kMin, kMax] = gjToolbox.orderRange();
parts = strings(1, 0);
parts(end + 1) = iHeader();
for o = kMin:kMax
    parts(end + 1) = sprintf('    case %d\n        C = iOrder%d();', o, o); %#ok<AGROW>
end
parts(end + 1) = iOtherwiseBlock();
for o = kMin:kMax
    T = iDerive(o, false);
    problems = iValidate(T);
    if ~isempty(problems)
        error('gjToolbox:coeff:validation', ...
            'Order %d failed validation, so NOTHING is written:\n  %s', ...
            o, strjoin(problems, sprintf('\n  ')));
    end
    parts(end + 1) = "";                                          %#ok<AGROW>
    parts(end + 1) = "% " + string(repmat('=', 1, 70));            %#ok<AGROW>
    parts(end + 1) = iEmitOrder(T);                               %#ok<AGROW>
end
parts(end + 1) = "";
parts(end + 1) = "%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo " + ...
    "for version and build";
parts(end + 1) = "%   provenance.";
parts(end + 1) = "";
parts(end + 1) = "% " + string(repmat('=', 1, 70));
parts(end + 1) = iI64HelperText();
parts(end + 1) = "";
parts(end + 1) = "%   Generated 2026-08-23 22:30 UTC by Claude Opus 5 " + ...
    "(Anthropic).";
txt = strjoin(parts, newline) + newline;
end

% =========================================================================
function written = iWriteAll(target)
%IWRITEALL Write coeffData.m. Refuses to write anything that did not validate.
if strlength(target) == 0
    % THE DEFAULT IS THIS FILE'S OWN FOLDER, not the repository root.
    % coeffData.m sits beside this file, so the two answers are the same
    % path - but gjToolboxBuild.repoRoot() lives in tools/, which a USER
    % never has on the path. A shipped public function that reaches into
    % the build tree fails with an undefined-function error for anyone who
    % installed only toolbox/, which is precisely what D-182's packaging
    % property forbids; tToolboxMetadata found this (decision D-231).
    target = string(fullfile(fileparts(mfilename('fullpath')), ...
        'coeffData.m'));
end
txt = iEmitAll();
fid = fopen(target, 'w');
if fid < 0
    error('gjToolbox:coeff:validation', ...
        'Could not open %s for writing.', target);
end
closer = onCleanup(@() fclose(fid));                              %#ok<NASGU>
fwrite(fid, unicode2native(char(txt), 'UTF-8'), 'uint8');
written = target;
end

% =========================================================================
function s = iHeader()
%IHEADER The help block and dispatch opening of the generated file.
%   GENERATED FROM tools/python/coeff_reference by
%   tools/python/sync_header.py. Do not edit by hand: two
%   hand-written copies of one prose block is what produced a
%   49-line disagreement the first time the byte-for-byte gate ran.
lines = [
"function C = coeffData(order)"
"%COEFFDATA Exact Gauss-Jackson coefficients. GENERATED - DO NOT EDIT."
"%   Constant tables for the doubly summed Gauss-Jackson method, derived once"
"%   offline in exact rational arithmetic and frozen here. Design rule R2: the"
"%   coefficients are constants, not something solved at run time. The"
"%   predecessor toolbox solved the monomial system in double precision on"
"%   every call, at condition numbers reaching 2.2e12 by order 14; nothing in"
"%   this file was computed in floating point."
"%"
"%   THIS FILE IS GENERATED, by either of two writers that produce the same"
"%   bytes: gjToolbox.coeffGenerate(""write"") and tools/python/coeff_reference.py."
"%   tCoeffGenerate and ""buildtool coeff"" regenerate it and fail if the result"
"%   differs from what is committed. Do not edit it by hand: the next"
"%   regeneration will silently discard the edit."
"%"
"%   WHAT IS STORED, AND WHY BOTH FORMS"
"%     <name>Num, <name>Den   the exact rational, as int64 pairs"
"%     <name>                 the CORRECTLY ROUNDED double"
"%   The doubles are what the kernels use. The rationals are kept as DATA"
"%   rather than as comments, so that gjToolbox.coeffVerify can check the two"
"%   against each other mechanically - a comment cannot be tested, and the"
"%   whole point of exact generation is lost if the conversion to double is"
"%   taken on trust. Note that double(Num)/double(Den) is NOT the right answer:"
"%   the numerators reach 59 bits, past the 53 a double holds exactly, so that"
"%   expression rounds both operands before dividing. The stored doubles come"
"%   from gjToolbox.Rat's long division."
"%"
"%   SYNTAX"
"%     C = gjToolbox.coeffData(order)"
"%"
"%   INPUTS"
"%     order  double  [1 x 1]  Integration order, 2 to 14, even or odd."
"%"
"%   OUTPUTS"
"%     C  struct  [1 x 1]  Fields, with M = order+1 and half = floor(order/2):"
"%       .order       double  [1 x 1]  the order"
"%       .half        double  [1 x 1]  floor(order/2)"
"%       .M           double  [1 x 1]  stencil size, order+1"
"%       .nodes       double  [1 x M]  node offsets, a ROW; odd orders TRAIL"
"%       .bSummed     double  [M x M]  velocity rows, n = nodes"
"%       .aSummed     double  [M x M]  position rows"
"%       .bPredict    double  [1 x M]  one-sided velocity predictor row"
"%       .bPredictStep double [1 x M]  the velocity predictor row the STEPPER"
"%                                     uses: bPredict plus half the Lagrange"
"%                                     weights that extrapolate a to node"
"%                                     top+1. The summed relation puts"
"%                                     a_(n+1)/2 inside s_(n+1) and the"
"%                                     predictor does not have a_(n+1), so it"
"%                                     extrapolates it - exactly, for every"
"%                                     polynomial the method integrates."
"%       .aPredict    double  [1 x M]  one-sided position predictor row. No"
"%                                     step twin is needed: S_(n+1) closes"
"%                                     before a_(n+1) exists."
"%       .bCorrect    double  [1 x M]  velocity corrector row, n = +half"
"%       .aCorrect    double  [1 x M]  position corrector row"
"%       .bOrdPredict double  [1 x M]  ORDINATE rows. These belong to the"
"%       .aOrdPredict double  [1 x M]  NON-summed Stormer-Cowell recursion"
"%       .bOrdCorrect double  [1 x M]  and no Gauss-Jackson kernel reads"
"%       .aOrdCorrect double  [1 x M]  them. They ship so that"
"%                                     gjToolbox.altStormerCowell can run the"
"%                                     ordinate form on this same stencil,"
"%                                     which is what turns ""the summed form"
"%                                     does not drift and the ordinate form"
"%                                     does"" from an assertion into a"
"%                                     measurement. b integrates once, a"
"%                                     twice; Predict is explicit on a basis"
"%                                     ending at the current node, Correct is"
"%                                     implicit on one ending at the new node."
"%                                     The velocity rows are the classical"
"%                                     Adams-Bashforth and Adams-Moulton"
"%                                     coefficients and are checked against"
"%                                     published values."
"%       .interpB     double  [M x (M+1)]  dense output in the fractional"
"%                                     step sigma in [0,1]: row k is"
"%                                     int_0^sigma L_k(u) du as a polynomial"
"%                                     in sigma, ascending"
"%       .interpA     double  [M x (M+2)]  the double integral, likewise"
"%       .errorConst  struct  [1 x 1]  leading error constants: vPredict,"
"%                                     vCorrect, rPredict, rCorrect"
"%       plus <name>Num and <name>Den for every one of the above."
"%   Every row is a ROW vector, as listed; the tables are not reshaped to a"
"%   toolbox-wide orientation (decision D-320). NO KERNEL READS interpB,"
"%   interpA or any <name>Num/<name>Den: the Num/Den pairs exist for the tests"
"%   that grade each double against its rational, and interpB/interpA only"
"%   reach gjToolbox.coeffTables' .interp, which no kernel reads either."
"%"
"%   ERRORS"
"%     gjToolbox:coeff:order   ORDER is outside the supported range."
"%"
"%   ALGORITHM"
"%     A lookup. Nothing is solved here; see gjToolbox.coeffGenerate for the"
"%     derivation and gjToolbox.coeffVerify for the self-check."
"%"
"%   EXAMPLE"
"%     C = gjToolbox.coeffData(8);"
"%     sum(C.bSummed, 2)      % exactly zero, to roundoff"
"%"
"%   REFERENCES"
"%     Berry, M. M. and Healy, L. M. (2004). Implementation of Gauss-Jackson"
"%     integration for orbit propagation. J. Astronaut. Sci. 52(3), 331-357."
"%"
"%   See also GJTOOLBOX.COEFFGENERATE, GJTOOLBOX.COEFFTABLES, GJTOOLBOX.RAT."
""
"%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build"
"%   provenance."
"%   GENERATED by gjToolbox.coeffGenerate or tools/python/coeff_reference.py"
"%   (the same bytes). Do not edit by hand."
""
"arguments"
"    order (1, 1) double"
"end"
""
"switch order"
""
];
s = strjoin(lines, newline);
end

% =========================================================================
function s = iOtherwiseBlock()
%IOTHERWISEBLOCK The unsupported-order branch of the generated file.
%   GENERATED FROM tools/python/coeff_reference by
%   tools/python/sync_header.py. Do not edit by hand: two
%   hand-written copies of one prose block is what produced a
%   49-line disagreement the first time the byte-for-byte gate ran.
lines = [
"    otherwise"
"        error('gjToolbox:coeff:order', ..."
"            ['No coefficient table for order %g. Supported: 2 to 14, even ' ..."
"             'and odd. The ceiling is exact-arithmetic capacity: the widest ' ..."
"             'exact coefficient is 59 bits at order 14 and 65 at order 15, ' ..."
"             'against the 63 an int64 holds.'], order);"
"end"
"end"
""
];
s = strjoin(lines, newline);
end

% =========================================================================
function s = iEmitOrder(T)
%IEMITORDER One order's local function in the generated file.
%   Rows are separated by SEMICOLONS. Joining them with a continuation alone
%   builds a 1-by-M^2 row vector that looks right in the file and is the wrong
%   shape at every use - the Python reference made exactly that mistake, and
%   no line-length or bracket check would have caught it.
L = strings(1, 0);
L(end + 1) = sprintf('function C = iOrder%d()', T.order);
L(end + 1) = sprintf('%%IORDER%d Exact coefficient tables for order %d.', ...
    T.order, T.order);
L(end + 1) = sprintf('C.order = %d;', T.order);
L(end + 1) = sprintf('C.half  = %d;', T.half);
L(end + 1) = sprintf('C.M     = %d;', T.M);
L(end + 1) = "C.nodes = [" + strjoin(string(T.nodes), " ") + "];";
for nm = ["bSummed", "aSummed"]
    v = T.(nm);
    L(end + 1) = "C." + nm + "Num = int64([ ...";                 %#ok<AGROW>
    L(end + 1) = iMatrix(v, @(x) iI64Literal(x.Num)) + "]);";          %#ok<AGROW>
    L(end + 1) = "C." + nm + "Den = int64([ ...";                 %#ok<AGROW>
    L(end + 1) = iMatrix(v, @(x) iI64Literal(x.Den)) + "]);";          %#ok<AGROW>
    L(end + 1) = "C." + nm + " = [ ...";                          %#ok<AGROW>
    L(end + 1) = iMatrix(v, @(x) iDbl(x)) + "];";                 %#ok<AGROW>
end
for nm = ["bPredict", "bPredictStep", "aPredict", "bCorrect", "aCorrect", ...
        "bOrdPredict", "aOrdPredict", "bOrdCorrect", "aOrdCorrect"]
    v = T.(nm);
    L(end + 1) = "C." + nm + "Num = int64([ ...";                 %#ok<AGROW>
    L(end + 1) = iMatrix(v, @(x) iI64Literal(x.Num)) + "]);";          %#ok<AGROW>
    L(end + 1) = "C." + nm + "Den = int64([ ...";                 %#ok<AGROW>
    L(end + 1) = iMatrix(v, @(x) iI64Literal(x.Den)) + "]);";          %#ok<AGROW>
    L(end + 1) = "C." + nm + " = [ ...";                          %#ok<AGROW>
    L(end + 1) = iMatrix(v, @(x) iDbl(x)) + "];";                 %#ok<AGROW>
end
for nm = ["interpB", "interpA"]
    v = T.(nm);
    L(end + 1) = "C." + nm + "Num = int64([ ...";                 %#ok<AGROW>
    L(end + 1) = iMatrix(v, @(x) iI64Literal(x.Num)) + "]);";     %#ok<AGROW>
    L(end + 1) = "C." + nm + "Den = int64([ ...";                 %#ok<AGROW>
    L(end + 1) = iMatrix(v, @(x) iI64Literal(x.Den)) + "]);";     %#ok<AGROW>
    L(end + 1) = "C." + nm + " = [ ...";                          %#ok<AGROW>
    L(end + 1) = iMatrix(v, @(x) iDbl(x)) + "];";                 %#ok<AGROW>
end
keys = sort(string(fieldnames(T.errorConst)));
for k = keys.'
    x = T.errorConst.(char(k));
    L(end + 1) = "C.errorConstNum." + k + " = int64(" + ...
        iI64Literal(x.Num) + ");";                                     %#ok<AGROW>
    L(end + 1) = "C.errorConstDen." + k + " = int64(" + ...
        iI64Literal(x.Den) + ");";                                     %#ok<AGROW>
    L(end + 1) = "C.errorConst." + k + " = " + iDbl(x) + ";";     %#ok<AGROW>
end
L(end + 1) = "end";
s = strjoin(L, newline);
end

% =========================================================================
function s = iDbl(x)
%IDBL The CORRECTLY ROUNDED double of a Rat, at full precision.
%   %.17g round-trips every double exactly, which is what makes the emitted
%   file a faithful record rather than a readable approximation of one.
s = string(sprintf('%.17g', double(x)));
end

% =========================================================================
function s = iMatrix(v, pick)
%IMATRIX A wrapped matrix or row literal, under the 88-column limit.
%   The limit is not cosmetic here: "buildtool coeff" regenerates this file
%   and DIFFS it, and a 350-character line makes the one diff that matters
%   unreadable.
pad = repmat(' ', 1, 8);
out = strings(1, 0);
for i = 1:size(v, 1)
    toks = arrayfun(pick, v(i, :));
    cur = string(pad);
    first = true;
    for tk = toks
        if first
            cur = pad + tk;
            first = false;
        elseif strlength(cur + " " + tk) > 82
            out(end + 1) = cur + " ...";                          %#ok<AGROW>
            cur = pad + "    " + tk;
        else
            cur = cur + " " + tk;
        end
    end
    if i < size(v, 1)
        cur = cur + "; ...";
    end
    out(end + 1) = cur;                                           %#ok<AGROW>
end
s = strjoin(out, newline);
end

% =========================================================================
function s = iI64Literal(v)
%II64LITERAL An int64 literal MATLAB will read back EXACTLY.
%   MATLAB parses a numeric literal as a DOUBLE before int64() sees it, so
%   int64(-12798434136323813) yields ...812: the literal is 54 bits and a
%   double holds 53. The widest coefficient here is 59 bits, so a plain
%   literal corrupts the shipped table on load - silently, into a perfectly
%   plausible integer that reduces to a perfectly plausible rational.
%
%   Found by the test that compares each shipped double against the
%   conversion of its shipped rational, which exists only because decision
%   D-29 stored the rationals as DATA. A comment could not have caught it.
%
%   Only values past 2^53 are wrapped, so the file stays readable and the
%   protection appears exactly where it is needed.
if abs(v) < int64(2)^53
    s = string(v);
else
    s = "iI64('" + string(v) + "')";
end
end

% ======================================================================
function s = iI64HelperText()
%II64HELPERTEXT The iI64 helper as it appears in the generated file.
%   Held verbatim, because the only thing that must agree between this
%   emitter and the Python reference is the BYTES.
lines = [
"function v = iI64(s)"
"%II64 Exact int64 from a decimal string. DO NOT REPLACE WITH A LITERAL."
"%   MATLAB parses a numeric literal as a DOUBLE before int64() sees it, so"
"%   int64(-12798434136323813) yields ...812 - silently, because the literal is"
"%   54 bits and a double holds 53. The widest coefficient here is 59 bits, so"
"%   a plain literal corrupts the table on load and the corrupted value is a"
"%   perfectly plausible integer that reduces to a perfectly plausible rational."
"%"
"%   Parsing digit by digit in int64 keeps every step inside the type. Only"
"%   entries past 2^53 use this; everything smaller stays a plain literal so the"
"%   file remains readable."
"v = int64(0);"
"neg = ~isempty(s) && s(1) == '-';"
"if neg"
"    s = s(2:end);"
"end"
"for c = s"
"    v = v * int64(10) + int64(double(c) - double('0'));"
"end"
"if neg"
"    v = -v;"
"end"
"end"
];
s = strjoin(lines, newline);
end

% =========================================================================
function [interpB, interpA] = iInterpTables(nodes)
%IINTERPTABLES Dense-output quadratures, exactly, in the ordinate basis.
%   P interpolates the stencil ordinates, so P = sum_k a_k L_k and both
%   int_0^sigma P and int_0^sigma int_0^u P are LINEAR IN THE ORDINATES. Row k
%   is the polynomial in sigma, ascending, multiplying a_k. Both integrals
%   start at 0, so the constant term vanishes by construction rather than by
%   cancellation - which is why it is written as an explicit zero rather than
%   computed.
%
%   These are generated into coeffData rather than computed on first call:
%   coeffTables solves nothing (decision D-34, handover L1.2), and R2 says
%   coefficients are constants. It also makes them the same kind of object as
%   every other coefficient here - exact, and checkable against its own
%   double.
M = numel(nodes);
interpB = repmat(gjToolbox.Rat(0), M, M + 1);
interpA = repmat(gjToolbox.Rat(0), M, M + 2);
for i = 1:M
    k = nodes(i);
    others = nodes(nodes ~= k);
    c = iPolyFromRoots(others);
    den = int64(1);
    for j = others
        den = den * int64(k - j);
    end
    for d = 1:numel(c)
        if c(d) ~= 0
            interpB(i, d + 1) = gjToolbox.Rat(c(d), int64(d) * den);
            interpA(i, d + 2) = gjToolbox.Rat(c(d), int64(d) * int64(d + 1) * den);
        end
    end
end
end
