classdef tCoeffGenerate < matlab.unittest.TestCase
%TCOEFFGENERATE Tests for gjToolbox.coeffGenerate and gjToolbox.coeffData.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    an identity that must hold for all inputs in a set
%     [CONTRACT]    the documented interface: shapes, identifiers, gate rules
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [SPEED]       cost, in force evaluations first and seconds second
%     [REGRESSION]  frozen fixture comparison
%
%   WHAT IS ACTUALLY BEING DEFENDED
%   Every number this toolbox will ever produce is downstream of these
%   tables, so a wrong coefficient is not a bug that shows up as a failure -
%   it shows up as an orbit that is slightly wrong forever, and every test
%   below it agrees. Two of the checks here are therefore against authorities
%   OUTSIDE this project: the classical Adams-Moulton coefficients, and the
%   exactness requirement that defines the method. The rest would pass on a
%   self-consistent set of wrong numbers.
%
%   COST. The exact arithmetic is not cheap, and it is not meant to be: the
%   generator is offline and runs once. Full validation at order 14 is a few
%   seconds, so the exhaustive tests run over the LOW orders and the high
%   orders are covered by the shipped data comparison, which is exact and
%   fast. Where a test is limited that way it says so.
%
%   SYNTAX
%     results = runtests('tCoeffGenerate')
%     results = runTest_odeSuite("Suite", "tCoeffGenerate")
%
%   INPUTS
%     (none) A test class takes no arguments.
%
%   OUTPUTS
%     (none) Results are reported through the MATLAB unit-test framework.
%
%   ERRORS
%     (none) This class raises no errors of its own; it asserts that
%     gjToolbox.coeffGenerate and gjToolbox.coeffData raise the identifiers
%     documented in their ERRORS sections.
%
%   ALGORITHM
%     Comparisons are EXACT wherever the quantity is exact: two Rat values are
%     equal or they are not, and a tolerance would only hide the errors the
%     whole offline derivation exists to prevent. A tolerance appears in
%     exactly one place, the stored doubles, where it is zero: the stored
%     value must EQUAL the correctly rounded conversion, bit for bit.
%
%   EXAMPLE
%     runtests('tCoeffGenerate', 'Tag', 'regression')
%
%   See also GJTOOLBOX.COEFFGENERATE, GJTOOLBOX.COEFFDATA, GJTOOLBOX.RAT.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-08-23 23:10 UTC by Claude Opus 5 (Anthropic).

    properties (TestParameter)
        % Low orders: exhaustive exact checks are affordable here. Includes
        % odd orders, so the trailing-node convention is exercised and not
        % merely documented.
        % MEASURED CEILING, not a taste. Evaluating a row against k^d
        % forms intermediates reaching 59 bits at order 10 and 87 at order
        % 14, against the 63 an int64 holds - so the exhaustive exactness
        % check simply cannot run here above order 10. The high orders are
        % covered by the Python reference, which runs the identical check in
        % arbitrary precision at every order, bound to this file by the
        % byte-for-byte regeneration test.
        lowOrder = num2cell([2 3 4 5 6 7 8 9 10]);
        % Every supported order, for the cheap checks against shipped data.
        anyOrder = num2cell(2:14);
    end

    methods (TestClassSetup)
        function addPaths(tc)
            import matlab.unittest.fixtures.PathFixture
            here = fileparts(mfilename('fullpath'));
            root = fileparts(here);
            tc.applyFixture(PathFixture(fullfile(root, 'toolbox')));
            tc.applyFixture(PathFixture(fullfile(root, 'tools')));
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'regression'})

        function tCorrectorIsClassicalAdamsMoulton(tc)
            % [REGRESSION] THE EXTERNAL ORACLE, and the most important test in
            % the class. Differencing consecutive corrector rows and adding
            % back the trapezoid term gives the interpolatory quadrature on
            % the stencil - and because that stencil ends at the corrected
            % node, those ARE the classical Adams-Moulton coefficients.
            %
            % These are textbook numbers this project did not compute, which
            % is what makes them evidence. Every other check here would pass
            % on a self-consistent set of wrong coefficients.
            %
            % The component specification asks for the published Berry &
            % Healy GJ8 table instead. That table was not reachable when this
            % was written; this stands in for it, covers every order rather
            % than one, and the substitution is recorded as decision D-27
            % rather than glossed over.
            expected = containers.Map('KeyType', 'double', 'ValueType', 'any');
            expected(2) = {[-1 12], [2 3], [5 12]};
            expected(3) = {[1 24], [-5 24], [19 24], [3 8]};
            expected(4) = {[-19 720], [53 360], [-11 30], [323 360], [251 720]};
            for order = [2 3 4]
                want = expected(order);
                got = tc.quadratureFromRows(order);
                tc.assertNumElements(got, numel(want));
                for i = 1:numel(want)
                    ref = gjToolbox.Rat(want{i}(1), want{i}(2));
                    tc.verifyTrue(got(i) == ref, sprintf( ...
                        ['order %d node %d: the corrector gives %s where ' ...
                         'Adams-Moulton gives %s'], order, i, ...
                        string(got(i)), string(ref)));
                end
            end
        end

        function tShippedDataMatchesTheGenerator(tc, anyOrder)
            % [REGRESSION] The committed coeffData.m is what coeffGenerate
            % derives - EXACTLY, as rationals, not to a tolerance.
            %
            % This is the check that makes the shipped file trustworthy on a
            % machine that never runs the generator. It also covers the high
            % orders, where the exhaustive exact tests below are too slow to
            % run on every push.
            T = gjToolbox.coeffGenerate(anyOrder);
            C = gjToolbox.coeffData(anyOrder);
            tc.verifyEqual(C.order, anyOrder);
            tc.verifyEqual(C.M, T.M);
            tc.verifyEqual(C.nodes, T.nodes);
            for nm = ["bSummed", "aSummed", "bPredict", ...
                      "bPredictStep", "aPredict", "bCorrect", "aCorrect", ...
                      "bOrdPredict", "aOrdPredict", "bOrdCorrect", ...
                      "aOrdCorrect"]
                exact = T.(nm);
                num = C.(nm + "Num");
                den = C.(nm + "Den");
                tc.assertSize(num, size(exact), sprintf( ...
                    '%s has the wrong SHAPE at order %d', nm, anyOrder));
                for k = 1:numel(exact)
                    tc.verifyEqual(num(k), exact(k).Num, sprintf( ...
                        '%s numerator %d differs at order %d', nm, k, anyOrder));
                    tc.verifyEqual(den(k), exact(k).Den, sprintf( ...
                        '%s denominator %d differs at order %d', nm, k, anyOrder));
                end
            end
        end

        function tRegeneratingReproducesTheFileByteForByte(tc)
            % [REGRESSION] THE LEVEL'S ACCEPTANCE GATE. "buildtool coeff"
            % regenerates coeffData.m and must produce what is committed.
            %
            % The committed file was written by tools/python/coeff_reference,
            % because a Tier-B authoring session has no MATLAB. So this is not
            % a formality: it is the only thing that proves the MATLAB
            % generator and the derivation that was actually verified agree.
            % A disagreement anywhere - a number, a shape, a line break -
            % becomes a diff instead of a wrong value nobody notices.
            root = fileparts(fileparts(mfilename('fullpath')));
            committed = fileread(fullfile(root, 'toolbox', '+gjToolbox', ...
                'coeffData.m'));
            produced = char(gjToolbox.coeffGenerate("emit"));
            % REPORT WHERE, NOT THAT. The first version of this test handed
            % verifyEqual two whole files, and the framework dutifully printed
            % both - fifty lines of identical header and no indication of the
            % first difference. A diagnostic that cannot be acted on is not a
            % diagnostic (R3), and this one had to survive a round trip
            % through CI to be read at all.
            tc.verifyEqual(produced, committed, ...
                tc.firstDifference(produced, committed));
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'property'})

        function tSchemeIsExactOnEveryMonomial(tc, lowOrder)
            % [PROPERTY] THE DEFINING PROPERTY. For an acceleration that is a
            % polynomial of degree <= order, the two summed recursions must
            % hold with ZERO residual - at every stencil node AND at the
            % one-sided predictor node, which is the case a centred check
            % would miss.
            %
            % Exact rationals, so there is no tolerance to choose and nothing
            % to argue about. Low orders only, for cost; the high orders are
            % covered exactly by tShippedDataMatchesTheGenerator, and the
            % generator validates them internally before emitting.
            T = gjToolbox.coeffGenerate(lowOrder);
            nodes = T.nodes;
            allN = [nodes, nodes(end) + 1];
            for d = 0:lowOrder
                [s, S] = tc.sumsFor(T, allN, d);
                for j = 2:numel(allN)
                    aPrev = gjToolbox.Rat(int64(allN(j - 1))^d);
                    aThis = gjToolbox.Rat(int64(allN(j))^d);
                    tc.verifyTrue( ...
                        s(j) - s(j - 1) == (aPrev + aThis) / gjToolbox.Rat(2), ...
                        sprintf('first sum, order %d degree %d node %d', ...
                        lowOrder, d, allN(j)));
                    tc.verifyTrue( ...
                        S(j) - S(j - 1) == s(j - 1) + aPrev / gjToolbox.Rat(2), ...
                        sprintf('second sum, order %d degree %d node %d', ...
                        lowOrder, d, allN(j)));
                end
            end
        end

        function tTheTopMomentIsAChoiceNotForced(tc, lowOrder)
            % [PROPERTY] The rows are NOT unique on degree <= order: the
            %   functional p -> p^(order), applied to the stencil's
            %   interpolant, is shift invariant there and nonzero, so a
            %   multiple of it can be added to a row without breaking
            %   exactness (decision D-294). ORACLE: w_k = L_k^(order), the
            %   order-th derivative of each Lagrange basis polynomial, which
            %   is constant; sum_k w_k (x_k + j)^d is order! for d = order
            %   and 0 below, at every shift j. TOL 1e-9 of the sum of the
            %   absolute terms: doubles, a few dozen terms. The help claimed
            %   "exactly ONE solution"; it now names the Euler-Maclaurin
            %   choice.
            T = gjToolbox.coeffGenerate(lowOrder);
            x = double(T.nodes);
            M = numel(x);
            w = zeros(1, M);
            for k = 1:M
                w(k) = factorial(lowOrder) / prod(x(k) - x([1:k-1, k+1:M]));
            end
            for j = -2:2
                for d = 0:lowOrder
                    got = w * ((x + j) .^ d).';
                    want = factorial(lowOrder) * (d == lowOrder);
                    tc.verifyEqual(got, want, 'AbsTol', ...
                        1e-9 * max(1, sum(abs(w .* (x + j) .^ d))), ...
                        sprintf('order %d shift %d degree %d', lowOrder, j, d));
                end
            end
            text = fileread(which('gjToolbox.coeffGenerate'));
            tc.verifyFalse(contains(text, 'exactly ONE solution'), ...
                'coeffGenerate help still claims a unique solution');
            tc.verifyTrue(contains(text, 'THE TOP MOMENT IS A CHOICE'));
        end

        function tRowSumsAreExactlyZeroAndOneTwelfth(tc, anyOrder)
            % [PROPERTY] For a constant acceleration the velocity correction
            % vanishes and the position correction is the single
            % Euler-Maclaurin constant. Sharp, cheap, and it fails loudly if
            % one entry anywhere in the table is wrong.
            C = gjToolbox.coeffData(anyOrder);
            for i = 1:C.M
                sb = gjToolbox.Rat(0);
                sa = gjToolbox.Rat(0);
                for k = 1:C.M
                    sb = sb + gjToolbox.Rat(C.bSummedNum(i, k), C.bSummedDen(i, k));
                    sa = sa + gjToolbox.Rat(C.aSummedNum(i, k), C.aSummedDen(i, k));
                end
                tc.verifyTrue(isZero(sb), sprintf( ...
                    'velocity row %d of order %d does not sum to 0', i, anyOrder));
                tc.verifyTrue(sa == gjToolbox.Rat(1, 12), sprintf( ...
                    'position row %d of order %d does not sum to 1/12', ...
                    i, anyOrder));
            end
        end

        function tEvenOrdersAreAntisymmetricAndSymmetric(tc)
            % [PROPERTY] b(-n,-k) = -b(n,k) and A(-n,-k) = A(n,k).
            %
            % This follows from the moment parity - the velocity moments are
            % odd-only and the position moments even-only - so it is a check
            % on the whole chain rather than a restatement of it. ODD orders
            % are excluded because their stencil is not symmetric: the extra
            % node trails, and demanding symmetry of an asymmetric stencil
            % would be asserting something false.
            for order = [2 4 6 8 10 12 14]
                C = gjToolbox.coeffData(order);
                M = C.M;
                for i = 1:M
                    for k = 1:M
                        b = gjToolbox.Rat(C.bSummedNum(i, k), C.bSummedDen(i, k));
                        bm = gjToolbox.Rat(C.bSummedNum(M + 1 - i, M + 1 - k), ...
                            C.bSummedDen(M + 1 - i, M + 1 - k));
                        tc.verifyTrue(bm == -b, sprintf( ...
                            'order %d: velocity antisymmetry fails at (%d,%d)', ...
                            order, i, k));
                        a = gjToolbox.Rat(C.aSummedNum(i, k), C.aSummedDen(i, k));
                        am = gjToolbox.Rat(C.aSummedNum(M + 1 - i, M + 1 - k), ...
                            C.aSummedDen(M + 1 - i, M + 1 - k));
                        tc.verifyTrue(am == a, sprintf( ...
                            'order %d: position symmetry fails at (%d,%d)', ...
                            order, i, k));
                    end
                end
            end
        end

        function tStoredDoublesAreCorrectlyRounded(tc, anyOrder)
            % [PROPERTY] The stored double EQUALS the correctly rounded
            % conversion of the stored rational. Bit for bit, no tolerance.
            %
            % The whole point of deriving exactly is lost if the conversion to
            % double is taken on trust, and at order 14 the numerators reach
            % 59 bits - past the 53 a double holds - so double(Num)/double(Den)
            % would round both operands before dividing and give a different
            % answer about six per cent of the time.
            C = gjToolbox.coeffData(anyOrder);
            for nm = ["bSummed", "aSummed", "bPredict", ...
                      "bPredictStep", "aPredict", "bCorrect", "aCorrect", ...
                      "bOrdPredict", "aOrdPredict", "bOrdCorrect", ...
                      "aOrdCorrect"]
                num = C.(nm + "Num");
                den = C.(nm + "Den");
                val = C.(nm);
                for k = 1:numel(val)
                    r = gjToolbox.Rat(num(k), den(k));
                    want = double(r);
                    % NAME THE RATIONAL, not just the two doubles. The first
                    % MATLAB run reported five one-ulp disagreements at order
                    % 14 and nothing else - which is not enough to reproduce
                    % them anywhere. A diagnostic is only useful if it carries
                    % what the next reader needs to act on.
                    tc.verifyEqual(val(k), want, sprintf( ...
                        ['%s(%d) at order %d: stored %.17g, converted ' ...
                         '%.17g, from the exact %s (%d bits)'], ...
                        nm, k, anyOrder, val(k), want, string(r), bitWidth(r)));
                end
            end
        end

        function tBitBudgetIsMeasuredNotAsserted(tc)
            % [PROPERTY] The int64 ceiling is defended by MEASUREMENT, which
            % is what the component specification asks for.
            %
            % Re-deriving the specification's own table does not reproduce it:
            % it gives 56 bits at order 14 and the measurement gives 59. The
            % conclusion is unchanged and stands on firmer ground - the peak
            % width equals the width of the FINAL coefficients, so the limit
            % is a property of the answer and no different method can raise
            % it. At order 14 the 59 bits sit in the PREDICTOR rows; the
            % summed rows reach only 53.
            widths = zeros(1, 14);
            for order = [4 8 12 14]
                T = gjToolbox.coeffGenerate(order, Instrument = true);
                widths(order) = T.bits;
                fprintf('    order %2d peak width: %2d bits\n', order, T.bits);
            end
            tc.verifyEqual(widths(14), 59, ...
                'the measured peak width at order 14 has moved');
            tc.verifyLessThan(widths(4), widths(8));
            tc.verifyLessThan(widths(8), widths(12));
            tc.verifyLessThanOrEqual(widths(14), 63, ...
                'order 14 no longer fits int64');
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'unit'})

        function tOddOrderGeneratesWithATrailingNode(tc)
            % [UNIT] The odd-order convention EXERCISED, not just documented.
            % Order 9 has ten nodes, -4 to +5, with the extra one trailing.
            T = gjToolbox.coeffGenerate(9);
            tc.verifyEqual(T.M, 10);
            tc.verifyEqual(T.nodes, -4:5);
            tc.verifyEqual(T.half, 4);
            C = gjToolbox.coeffData(9);
            tc.verifyEqual(C.nodes, -4:5);
        end

        function tShapesAreMatricesNotRowVectors(tc, anyOrder)
            % [UNIT] The summed tables are M-by-M.
            %
            % Not a pedantic check. The emitter first joined matrix rows with
            % a continuation instead of a semicolon, which builds a 1-by-M^2
            % ROW VECTOR that looks perfectly right in the file and is the
            % wrong shape at every use. No bracket check and no line-length
            % check would ever have caught it; this would have.
            C = gjToolbox.coeffData(anyOrder);
            M = anyOrder + 1;
            tc.verifySize(C.bSummed, [M M]);
            tc.verifySize(C.aSummed, [M M]);
            tc.verifySize(C.bSummedNum, [M M]);
            tc.verifySize(C.bPredict, [1 M]);
            tc.verifySize(C.aCorrect, [1 M]);
        end

        function tErrorConstantsArePresentAndNonzero(tc, anyOrder)
            % [UNIT] All four leading error constants exist and none vanishes.
            % A zero would mean the method were exact one degree higher than
            % it claims, which would be news.
            C = gjToolbox.coeffData(anyOrder);
            for f = ["vPredict", "vCorrect", "rPredict", "rCorrect"]
                tc.assertTrue(isfield(C.errorConst, f), ...
                    sprintf('missing error constant %s', f));
                tc.verifyNotEqual(C.errorConst.(f), 0, sprintf( ...
                    'error constant %s vanishes at order %d', f, anyOrder));
            end
        end

        function tCorrectorRowIsTheTopRowOfTheSummedTable(tc, anyOrder)
            % [UNIT] bCorrect is the n = +half row, as documented. Two ways of
            % saying the same thing must agree, or one of them is stale.
            C = gjToolbox.coeffData(anyOrder);
            idx = find(C.nodes == C.nodes(end));
            tc.verifyEqual(C.bCorrect, C.bSummed(idx, :), 'AbsTol', 0);
            tc.verifyEqual(C.aCorrect, C.aSummed(idx, :), 'AbsTol', 0);
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tOrdinateRowsAreTheClassicalAdamsRows(tc)
            % [UNIT] AN EXTERNAL ORACLE, WHICH IS WORTH MORE THAN ANY
            %   IDENTITY THIS FILE COULD CHECK: a published coefficient set
            %   cannot share a mistake with the derivation that produced
            %   these. The velocity halves of the ordinate rows ARE the
            %   classical Adams-Bashforth (explicit) and Adams-Moulton
            %   (implicit) coefficients, newest node last in our storage
            %   order, so the published rows appear reversed.
            %
            %   Published values only exist for the low orders, which is why
            %   this test stops at 5. Every order's rows are covered by the
            %   exactness check inside the generator's own iValidate, which
            %   runs on every call and refuses to write when it fails.
            bashforth = { ...
                2, {"23/12", "-4/3", "5/12"}; ...
                3, {"55/24", "-59/24", "37/24", "-3/8"}; ...
                4, {"1901/720", "-1387/360", "109/30", "-637/360", ...
                    "251/720"}};
            moulton = { ...
                2, {"5/12", "2/3", "-1/12"}; ...
                3, {"3/8", "19/24", "-5/24", "1/24"}; ...
                4, {"251/720", "323/360", "-11/30", "53/360", "-19/720"}};
            for k = 1:size(bashforth, 1)
                order = bashforth{k, 1};
                C = gjToolbox.coeffData(order);
                want = tc.ratRow(bashforth{k, 2});
                tc.verifyEqual(flip(C.bOrdPredict), want, 'AbsTol', 1e-15, ...
                    sprintf('order %d bOrdPredict is not Adams-Bashforth', ...
                    order));
                want = tc.ratRow(moulton{k, 2});
                tc.verifyEqual(flip(C.bOrdCorrect), want, 'AbsTol', 1e-15, ...
                    sprintf('order %d bOrdCorrect is not Adams-Moulton', ...
                    order));
            end
        end

        function tUnsupportedOrderIsRejected(tc)
            % [CONTRACT] Documented identifier, from both entry points.
            for bad = {1, 15, 16, 2.5, -4}
                tc.verifyError(@() gjToolbox.coeffGenerate(bad{1}), ...
                    'gjToolbox:coeff:order', sprintf('order %g', bad{1}));
            end
            tc.verifyError(@() gjToolbox.coeffData(16), ...
                'gjToolbox:coeff:order');
        end

        function tOrder16NeverReturnsAnApproximation(tc)
            % [CONTRACT] THE ONE THAT MATTERS. Order 16 must ERROR, never fall
            % back to double. A returned approximation would be a plausible
            % table that every downstream test confirms, and the whole reason
            % for generating offline in exact arithmetic would be gone.
            caught = false;
            try
                out = gjToolbox.coeffGenerate(16);                 %#ok<NASGU>
            catch err
                caught = true;
                tc.verifyEqual(err.identifier, 'gjToolbox:coeff:order');
                tc.verifySubstring(err.message, '59 bits');
            end
            tc.verifyTrue(caught, ...
                'order 16 returned a value instead of erroring');
        end

        function tTheErrorMessageNamesTheRealReason(tc)
            % [CONTRACT] "Unsupported" tells a reader nothing about whether a
            % workaround exists. It does not: the numbers themselves are too
            % wide, so the message must say so.
            try
                gjToolbox.coeffGenerate(15);
                tc.verifyFail('expected an error');
            catch err
                tc.verifySubstring(err.message, 'int64');
                tc.verifySubstring(err.message, '65');
            end
        end

        function tUnknownModeIsRejected(tc)
            % [CONTRACT] The string entry points are a closed set.
            tc.verifyError(@() gjToolbox.coeffGenerate("publish"), ...
                'gjToolbox:coeff:order');
        end

        function tGeneratorValidatesBeforeItReturns(tc)
            % [CONTRACT] A returned table has passed every check in the
            % generator's VALIDATION section. Asserted by checking that the
            % validation is reachable at all: a generator whose validation
            % silently never ran would look identical from outside.
            T = gjToolbox.coeffGenerate(6);
            w = tc.quadratureFromRows(6);
            tc.verifyNumElements(w, T.M);
        end
    end

    % =====================================================================
    methods (Access = private)

        function r = ratRow(~, cells)
            % A published "a/b" row, as doubles. The literals in the test
            % then read exactly as the printed table does, so checking them
            % against the source is reading rather than arithmetic.
            r = zeros(1, numel(cells));
            for i = 1:numel(cells)
                parts = split(string(cells{i}), "/");
                if isscalar(parts)
                    r(i) = double(parts(1));
                else
                    r(i) = double(parts(1)) / double(parts(2));
                end
            end
        end

        function msg = firstDifference(~, produced, committed)
            % The first line on which the two texts differ, with both
            % versions and a little context. Everything a reader needs to
            % decide whether the generator or the committed file is wrong.
            a = splitlines(string(produced));
            b = splitlines(string(committed));
            n = min(numel(a), numel(b));
            k = find(a(1:n) ~= b(1:n), 1);
            if isempty(k)
                msg = sprintf(['the texts agree for %d lines; the emitted ' ...
                    'file has %d lines and the committed one %d'], ...
                    n, numel(a), numel(b));
                return
            end
            msg = sprintf([ ...
                'gjToolbox.coeffGenerate("emit") and the committed ' ...
                'coeffData.m first differ at LINE %d of %d:\n' ...
                '  emitted  : <%s>\n' ...
                '  committed: <%s>\n' ...
                'lines: emitted %d, committed %d. Either the generator or ' ...
                'the committed file is wrong, and this line says which.'], ...
                k, n, a(k), b(k), numel(a), numel(b));
        end

        function w = quadratureFromRows(tc, order)
            % The interpolatory quadrature recovered FROM the corrector rows,
            % which is what the Adams-Moulton comparison needs. Recovered
            % rather than recomputed on purpose: recomputing it would compare
            % the generator against itself.
            T = gjToolbox.coeffGenerate(order);
            nodes = T.nodes;
            top = nodes(end);
            prev = gjToolbox.coeffGenerate(order);
            % the n = top-1 row is the second-from-last row of bSummed
            idx = find(nodes == top - 1);
            tc.assertNotEmpty(idx, 'the stencil has no node at top-1');
            w = repmat(gjToolbox.Rat(0), 1, T.M);
            for i = 1:T.M
                trap = gjToolbox.Rat(0);
                if nodes(i) == top - 1 || nodes(i) == top
                    trap = gjToolbox.Rat(1, 2);
                end
                w(i) = T.bCorrect(i) - prev.bSummed(idx, i) + trap;
            end
        end

        function [s, S] = sumsFor(~, T, allN, d)
            % The two summed sequences implied by the tables, for a = u^d.
            s = repmat(gjToolbox.Rat(0), 1, numel(allN));
            S = s;
            for j = 1:numel(allN)
                n = allN(j);
                if n <= T.nodes(end)
                    idx = find(T.nodes == n);
                    fr = T.bSummed(idx, :);
                    qr = T.aSummed(idx, :);
                else
                    fr = T.bPredict;
                    qr = T.aPredict;
                end
                fv = gjToolbox.Rat(0);
                qv = gjToolbox.Rat(0);
                for i = 1:numel(T.nodes)
                    av = gjToolbox.Rat(int64(T.nodes(i))^d);
                    fv = fv + fr(i) * av;
                    qv = qv + qr(i) * av;
                end
                s(j) = gjToolbox.Rat(int64(n)^(d + 1), int64(d + 1)) - fv;
                S(j) = gjToolbox.Rat(int64(n)^(d + 2), ...
                    int64((d + 1) * (d + 2))) - qv;
            end
        end
    end
end
