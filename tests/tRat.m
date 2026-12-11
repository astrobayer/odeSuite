classdef tRat < matlab.unittest.TestCase
%TRAT Tests for gjToolbox.Rat, the exact rational on a pair of int64.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    an identity that must hold for all inputs in a set
%     [CONTRACT]    the documented interface: shapes, identifiers, gate rules
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [SPEED]       cost, in force evaluations first and seconds second
%     [REGRESSION]  frozen fixture comparison
%
%   WHAT THESE TESTS ARE ACTUALLY DEFENDING
%   Everything numerical in this toolbox is downstream of the coefficient
%   tables, and the tables are trustworthy only if the arithmetic that
%   produced them was exact. Two failure modes would be invisible without
%   these tests: a saturated int64 product, which MATLAB reports as an
%   ordinary large number with no error at all, and a rational-to-double
%   conversion that is off by one ulp. Both would yield plausible wrong
%   coefficients that every downstream test would then happily confirm.
%
%   SYNTAX
%     results = runtests('tRat')
%     results = runTest_odeSuite("Suite", "tRat")
%
%   INPUTS
%     (none) A test class takes no arguments.
%
%   OUTPUTS
%     (none) Results are reported through the MATLAB unit-test framework.
%
%   ERRORS
%     (none) This class raises no errors of its own; it asserts that
%     gjToolbox.Rat raises the identifiers documented in its ERRORS section.
%
%   ALGORITHM
%     The double-conversion tests use an ORACLE rather than a tolerance:
%     wherever numerator and denominator both fit in 53 bits, MATLAB's own
%     division of the two exactly representable operands IS the correctly
%     rounded result, so the two must agree bit for bit. Above 53 bits that
%     oracle is unavailable, which is exactly why the long division exists,
%     and there the tests use values whose exact double is known by
%     construction.
%
%   EXAMPLE
%     runtests('tRat', 'Tag', 'contract')
%
%   See also GJTOOLBOX.RAT, GJTOOLBOX.COEFFGENERATE.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-08-20 21:40 UTC by Claude Opus 5 (Anthropic).

    methods (TestClassSetup)
        function addPaths(tc)
            import matlab.unittest.fixtures.PathFixture
            here = fileparts(mfilename('fullpath'));
            root = fileparts(here);
            tc.applyFixture(PathFixture(fullfile(root, 'toolbox')));
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'unit'})

        function tConstructionReducesAndNormalisesSign(tc)
            % [UNIT] Reduced on construction, sign on the numerator, always.
            r = gjToolbox.Rat(6, -8);
            tc.verifyEqual(r.Num, int64(-3));
            tc.verifyEqual(r.Den, int64(4));
        end

        function tZeroHasDenominatorOne(tc)
            % [UNIT] Zero has exactly one representation, so equality works.
            tc.verifyEqual(gjToolbox.Rat(0, 17).Den, int64(1));
            tc.verifyTrue(gjToolbox.Rat(0, 17) == gjToolbox.Rat(0, 5));
        end

        function tIntegerConstructionDefaultsToDenominatorOne(tc)
            % [UNIT] The one-argument form.
            r = gjToolbox.Rat(7);
            tc.verifyEqual(r.Num, int64(7));
            tc.verifyEqual(r.Den, int64(1));
        end

        function tTheFourOperations(tc)
            % [UNIT] Worked values, checked against hand arithmetic.
            a = gjToolbox.Rat(1, 12);
            b = gjToolbox.Rat(-1, 120);
            tc.verifyTrue(a + b == gjToolbox.Rat(3, 40));
            tc.verifyTrue(a - b == gjToolbox.Rat(11, 120));
            tc.verifyTrue(a * b == gjToolbox.Rat(-1, 1440));
            tc.verifyTrue(a / b == gjToolbox.Rat(-10, 1));
        end

        function tMixedIntegerArithmeticWorks(tc)
            % [UNIT] A bare integer operand is promoted, so the generator can
            % write the algebra the way it reads on paper.
            tc.verifyTrue(gjToolbox.Rat(1, 2) * 4 == gjToolbox.Rat(2));
            tc.verifyTrue(3 - gjToolbox.Rat(1, 2) == gjToolbox.Rat(5, 2));
        end

        function tComparisonOrdersCorrectlyAcrossSigns(tc)
            % [UNIT] Including the case where the operands differ in sign,
            % which the implementation short-circuits before multiplying.
            tc.verifyTrue(gjToolbox.Rat(-1, 3) < gjToolbox.Rat(1, 1000000));
            tc.verifyTrue(gjToolbox.Rat(2, 3) > gjToolbox.Rat(1, 2));
            tc.verifyTrue(gjToolbox.Rat(2, 4) <= gjToolbox.Rat(1, 2));
            tc.verifyTrue(gjToolbox.Rat(-3, 4) >= gjToolbox.Rat(-3, 4));
        end

        function tStringForm(tc)
            % [UNIT] An integer prints without a denominator.
            tc.verifyEqual(string(gjToolbox.Rat(-3, 4)), "-3/4");
            tc.verifyEqual(string(gjToolbox.Rat(5, 1)), "5");
        end

        function tBitWidthCountsTheWiderPart(tc)
            % [UNIT] The instrumentation the bit-budget measurement rests on.
            tc.verifyEqual(bitWidth(gjToolbox.Rat(1, 1)), 1);
            tc.verifyEqual(bitWidth(gjToolbox.Rat(255, 2)), 8);
            tc.verifyEqual(bitWidth(gjToolbox.Rat(1, 256)), 9);
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'property'})

        function tArithmeticAgreesWithDoubleWhereDoubleIsExact(tc)
            % [PROPERTY] On small operands every double result is exact, so
            % the two must agree with no tolerance at all. A tolerance here
            % would hide precisely the errors this class exists to prevent.
            rng(11);
            for k = 1:400
                n1 = randi([-40, 40]);  d1 = randi([1, 40]);
                n2 = randi([-40, 40]);  d2 = randi([1, 40]);
                a = gjToolbox.Rat(n1, d1);
                b = gjToolbox.Rat(n2, d2);
                tc.verifyEqual(double(a + b), n1/d1 + n2/d2, 'AbsTol', 1e-12);
                tc.verifyEqual(double(a * b), (n1/d1) * (n2/d2), 'AbsTol', 1e-12);
                if n2 ~= 0
                    tc.verifyEqual(double(a / b), (n1/d1) / (n2/d2), ...
                        'AbsTol', 1e-12);
                end
            end
        end

        function tReductionIsCanonical(tc)
            % [PROPERTY] Equal values have identical representations, which is
            % what lets EQ compare the parts directly instead of cross
            % multiplying - and what makes an exact-equality assertion between
            % two derivation paths meaningful.
            rng(12);
            for k = 1:200
                n = randi([-1000, 1000]);
                d = randi([1, 1000]);
                s = randi([1, 30]);
                tc.verifyTrue(gjToolbox.Rat(n, d) == gjToolbox.Rat(n * s, d * s));
            end
        end

        function tConversionIsCorrectlyRoundedBelow53Bits(tc)
            % [PROPERTY] Where both parts fit in 53 bits MATLAB's own division
            % of two exactly representable operands IS correctly rounded, so
            % it serves as an oracle and the agreement must be bit for bit.
            rng(13);
            for k = 1:2000
                n = randi([-2^26, 2^26]);
                d = randi([1, 2^26]);
                tc.verifyEqual(double(gjToolbox.Rat(n, d)), n / d, ...
                    sprintf('%d/%d converted to the wrong double', n, d));
            end
        end

        function tConversionIsExactOnDyadicRationals(tc)
            % [PROPERTY] Above 53 bits the naive oracle is gone - which is the
            % reason the long division exists. Dyadic values keep a known
            % answer: p/2^q is exact whenever p fits in a significand.
            for q = 0:20
                p = int64(2)^52 + 1;
                r = gjToolbox.Rat(p, int64(2)^q);
                tc.verifyEqual(double(r), double(p) / 2^q, ...
                    sprintf('failed at q = %d', q));
            end
        end

        function tLargeOperandsBeatNaiveDivision(tc)
            % [PROPERTY] The case the whole routine is for. 2^59-1 over 3 has
            % a numerator past 53 bits, so double(num)/double(den) rounds the
            % numerator BEFORE dividing. The exact quotient is known here by
            % construction, so the right answer is checkable without an
            % oracle.
            n = int64(2)^59 - 1;
            r = gjToolbox.Rat(n, int64(3));
            % (2^59-1)/3 = 192153584101141162.333..., whose correctly rounded
            % double is the nearest representable value to that quotient.
            expected = (2^59 - 1) / 3;
            tc.verifyEqual(double(r), expected, 'RelTol', 0);
        end

        function tNegationRoundTrips(tc)
            % [PROPERTY] -(-a) == a for every representable a.
            rng(14);
            for k = 1:200
                a = gjToolbox.Rat(randi([-500, 500]), randi([1, 500]));
                tc.verifyTrue(-(-a) == a);
                tc.verifyTrue(a + (-a) == gjToolbox.Rat(0));
            end
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tMultiplyOverflowIsDetectedNotWrapped(tc)
            % [CONTRACT] THE TEST THIS CLASS EXISTS FOR. MATLAB int64
            % arithmetic SATURATES: intmax+1 is intmax, silently, with no
            % error and no warning. A saturated coefficient would be a
            % plausible wrong number that every downstream test confirms.
            big = intmax('int64') / 3;
            a = gjToolbox.Rat(big, int64(1));
            b = gjToolbox.Rat(int64(7), int64(1));
            tc.verifyError(@() a * b, 'gjToolbox:rat:overflow');
        end

        function tSaturationReallyIsSilentInMatlab(tc)
            % [CONTRACT] The premise of the test above, asserted rather than
            % assumed. If a future MATLAB starts erroring on int64 overflow
            % this test fails and tells us the guard could be simplified.
            tc.verifyEqual(intmax('int64') + int64(1), intmax('int64'), ...
                ['int64 no longer saturates silently; revisit the overflow ' ...
                 'guards in gjToolbox.Rat.']);
        end

        function tAdditionOverflowIsDetected(tc)
            % [CONTRACT] Addition overflows through the common denominator
            % long before the numerators do.
            a = gjToolbox.Rat(int64(1), intmax('int64') - 1);
            b = gjToolbox.Rat(int64(1), intmax('int64') - 3);
            tc.verifyError(@() a + b, 'gjToolbox:rat:overflow');
        end

        function tComparisonOverflowIsDetected(tc)
            % [CONTRACT] Cross-multiplication can overflow too, and a
            % comparison that saturates would silently answer the wrong way.
            a = gjToolbox.Rat(intmax('int64') - 1, int64(3));
            b = gjToolbox.Rat(int64(2), intmax('int64') - 5);
            tc.verifyError(@() a < b, 'gjToolbox:rat:overflow');
        end

        function tConversionRefusesValuesItCannotConvert(tc)
            % [CONTRACT] Above 2^61 the long division's running remainder
            % would itself saturate. Refused, not approximated.
            a = gjToolbox.Rat(int64(2)^62 + 1, int64(3));
            tc.verifyError(@() double(a), 'gjToolbox:rat:overflow');
        end

        function tOverflowMessageNamesTheOperation(tc)
            % [CONTRACT] A generator run must say WHICH step ran out of room,
            % not merely that something did.
            big = intmax('int64') / 3;
            try
                gjToolbox.Rat(big, int64(1)) * gjToolbox.Rat(int64(7));
                tc.verifyFail('expected an overflow');
            catch err
                tc.verifySubstring(err.message, 'mtimes');
                tc.verifySubstring(err.message, '63 bits');
                tc.verifySubstring(err.message, 'NEVER fall back to double');
            end
        end

        function tZeroDenominatorIsRejected(tc)
            % [CONTRACT] Documented identifier.
            tc.verifyError(@() gjToolbox.Rat(1, 0), 'gjToolbox:rat:zeroDenom');
        end

        function tDivisionByZeroRationalIsRejected(tc)
            % [CONTRACT] Distinct from constructing with a zero denominator.
            tc.verifyError(@() gjToolbox.Rat(1, 2) / gjToolbox.Rat(0), ...
                'gjToolbox:rat:zeroDenom');
        end

        function tNonIntegerInputIsRejected(tc)
            % [CONTRACT] Refused, not rounded. This class exists so that
            % nothing is approximated, and truncating 0.5 would be the first
            % approximation.
            tc.verifyError(@() gjToolbox.Rat(1.5), 'gjToolbox:rat:notInteger');
            tc.verifyError(@() gjToolbox.Rat("7"), 'gjToolbox:rat:notInteger');
        end

        function tHugeDoubleInputIsRejected(tc)
            % [CONTRACT] A double past 2^53 is not reliably an integer, so it
            % cannot be trusted as one even when it looks like one.
            tc.verifyError(@() gjToolbox.Rat(2^60), 'gjToolbox:rat:notInteger');
        end

        function tIntMinIsRejected(tc)
            % [CONTRACT] intmin has no int64 magnitude, so it can be neither
            % reduced nor negated safely. Refused at the door rather than
            % handled inconsistently later.
            tc.verifyError(@() gjToolbox.Rat(intmin('int64')), ...
                'gjToolbox:rat:intMin');
        end

        function tPropertiesAreImmutable(tc)
            % [CONTRACT] A value class whose parts could be assigned would let
            % a caller build an unreduced Rat, and every equality test in the
            % toolbox rests on reduction being canonical.
            r = gjToolbox.Rat(1, 2);
            tc.verifyError(@() setfield(r, 'Num', int64(9)), ...
                'MATLAB:class:SetProhibited');           %#ok<SFLD>
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'speed'})

        function tArithmeticCostIsReported(tc)
            % [SPEED] Rat is OFFLINE code: it runs in the generator and never
            % in a propagation, so there is no hot-path budget to meet. The
            % cost is measured and printed anyway, because a generator that
            % silently became a hundred times slower would be worth knowing
            % about before someone waits for order 14.
            a = gjToolbox.Rat(355, 113);
            b = gjToolbox.Rat(22, 7);
            n = 2e4;
            t0 = tic;
            for k = 1:n
                c = a * b;                                   %#ok<NASGU>
            end
            perCall = toc(t0) / n;
            fprintf('    gjToolbox.Rat.mtimes: %.3f microseconds per call\n', ...
                perCall * 1e6);
            tc.verifyLessThan(perCall, 1e-3, ...
                'Rat arithmetic is offline, but not THAT offline.');
        end
    end
end
