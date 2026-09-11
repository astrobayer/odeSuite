classdef tCoeffTables < matlab.unittest.TestCase
%TCOEFFTABLES Tests for gjToolbox.coeffTables, the cached hot-path accessor.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    an identity that must hold for all inputs in a set
%     [CONTRACT]    the documented interface: shapes, identifiers, gate rules
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [PERF]        cost, in force evaluations first and seconds second
%     [REGRESSION]  frozen fixture comparison
%
%   THE TEST THAT MATTERS MOST IS THE CACHE ONE. A memoised accessor that
%   handed out a shared reference would let any caller corrupt every later
%   call in the session, silently, with no failure anywhere near the mutation.
%   MATLAB's copy-on-write makes that safe, and P-06 asks for it to be
%   VERIFIED rather than assumed - which is the right instinct: "the language
%   guarantees it" is exactly the kind of premise that turns out to have an
%   exception.
%
%   SYNTAX
%     results = runtests('tCoeffTables')
%     results = run_gjToolbox("Suite", "tCoeffTables")
%
%   INPUTS
%     (none) A test class takes no arguments.
%
%   OUTPUTS
%     (none) Results are reported through the MATLAB unit-test framework.
%
%   ERRORS
%     (none) This class raises no errors of its own; it asserts that
%     gjToolbox.coeffTables raises the identifier documented in its ERRORS
%     section.
%
%   ALGORITHM
%     The dense-output tables are checked against properties that hold for
%     ALL sigma, not at sampled points: summing the single integral over the
%     nodes must give sigma exactly, and the double integral must give
%     sigma^2/2. Those are polynomial identities, so they are asserted on the
%     COEFFICIENTS rather than by evaluating at a few places - a sampled check
%     can miss a wrong coefficient that happens to cancel where it was
%     sampled.
%
%   EXAMPLE
%     runtests('tCoeffTables', 'Tag', 'perf')
%
%   See also GJTOOLBOX.COEFFTABLES, GJTOOLBOX.COEFFDATA.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-08-24 09:30 UTC by Claude Opus 5 (Anthropic).

    properties (TestParameter)
        anyOrder = num2cell(2:14);
    end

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

        function tFieldsAndDimensions(tc, anyOrder)
            % [UNIT] Every documented field, at the documented size.
            C = gjToolbox.coeffTables(anyOrder);
            M = anyOrder + 1;
            tc.verifyEqual(C.order, anyOrder);
            tc.verifyEqual(C.M, M);
            tc.verifyEqual(C.half, floor(anyOrder / 2));
            tc.verifySize(C.nodes, [1 M]);
            tc.verifySize(C.bSummed, [M M]);
            tc.verifySize(C.aSummed, [M M]);
            for f = ["bPredictT", "bPredictStepT", "aPredictT", ...
                    "bCorrectT", "aCorrectT"]
                tc.verifySize(C.(f), [M 1], sprintf('%s', f));
            end
            tc.verifySize(C.interp.b,  [M, M + 1]);
            tc.verifySize(C.interp.a,  [M, M + 2]);
            tc.verifySize(C.interp.bT, [M + 1, M]);
            tc.verifySize(C.interp.aT, [M + 2, M]);
        end

        function tTransposesAreTransposes(tc, anyOrder)
            % [UNIT] The pre-transposed copies are the same numbers.
            % They exist to save a transpose inside the step loop, not to be
            % a second version of the data.
            C = gjToolbox.coeffTables(anyOrder);
            tc.verifyEqual(C.bPredictT, C.bPredict.', 'AbsTol', 0);
            tc.verifyEqual(C.bPredictStepT, C.bPredictStep.', 'AbsTol', 0);
            tc.verifyEqual(C.aCorrectT, C.aCorrect.', 'AbsTol', 0);
            tc.verifyEqual(C.interp.bT, C.interp.b.', 'AbsTol', 0);
            tc.verifyEqual(C.interp.aT, C.interp.a.', 'AbsTol', 0);
        end

        function tDenseOutputStartsAtZero(tc, anyOrder)
            % [UNIT] Both quadratures run from 0, so the constant term is
            % exactly zero - and the linear term of the double integral is
            % too. Not nearly zero: it is written as a zero, never computed.
            C = gjToolbox.coeffTables(anyOrder);
            tc.verifyEqual(C.interp.b(:, 1), zeros(C.M, 1), 'AbsTol', 0);
            tc.verifyEqual(C.interp.a(:, 1:2), zeros(C.M, 2), 'AbsTol', 0);
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'property'})

        function tDenseOutputSumsToSigma(tc, anyOrder)
            % [PROPERTY] For a constant acceleration the interpolant must
            % integrate to sigma exactly. Asserted on the COEFFICIENTS, which
            % makes it a statement about all sigma rather than about the few
            % points a sampled check would try - a wrong coefficient can
            % cancel at a sample and cannot cancel in the polynomial.
            C = gjToolbox.coeffTables(anyOrder);
            got = sum(C.interp.b, 1);
            want = zeros(1, C.M + 1);
            want(2) = 1;                      % sigma^1
            tc.verifyEqual(got, want, 'AbsTol', 1e-12, ...
                'the single integral does not sum to sigma');
        end

        function tDenseOutputDoubleSumsToHalfSigmaSquared(tc, anyOrder)
            % [PROPERTY] The same argument one integral further: the double
            % integral of a constant is sigma^2/2.
            C = gjToolbox.coeffTables(anyOrder);
            got = sum(C.interp.a, 1);
            want = zeros(1, C.M + 2);
            want(3) = 0.5;                    % sigma^2
            tc.verifyEqual(got, want, 'AbsTol', 1e-12, ...
                'the double integral does not sum to sigma^2/2');
        end

        function tDenseOutputAtSigmaOneMatchesTheSummedRows(tc, anyOrder)
            % [PROPERTY] At sigma = 1 the dense output must agree with the
            % one-step quadrature it interpolates, or the interpolant and the
            % stepper disagree at the node they share - which is exactly where
            % a dense-output defect hides.
            C = gjToolbox.coeffTables(anyOrder);
            atOne = sum(C.interp.b, 2).';     % evaluate the polynomial at 1
            % THE INTERVAL IS [0,1], NOT THE LAST STEP, and the first version
            % of this test got that wrong. P-06 defines the dense output as
            % int_0^sigma, so sigma spans the interval between stencil nodes
            % 0 and 1. Comparing against the quadrature over [top-1, top]
            % passed at order 2 - where top-1 IS 0 - and failed at every
            % other order, which is what a wrong premise looks like when one
            % case accidentally satisfies it.
            %
            % The independent route to the same weights: the summed-form
            % velocity increment across [0,1] is f_1 - f_0 plus the trapezoid
            % term, which comes from the ROWS and never touches the interp
            % tables.
            i1 = find(C.nodes == 1);
            i0 = find(C.nodes == 0);
            trap = zeros(1, C.M);
            trap(i1) = 0.5;
            trap(i0) = trap(i0) + 0.5;
            want = C.bSummed(i1, :) - C.bSummed(i0, :) + trap;
            % Both are the interpolatory quadrature over [0,1], reached by
            % completely different routes - one through the interpolation
            % polynomial, one through the summed rows.
            tc.verifyEqual(atOne, want, 'AbsTol', 1e-10, ...
                ['the dense output at sigma=1 disagrees with the summed ' ...
                 'form''s own one-step quadrature']);
        end

        function tMatchesTheExactRationals(tc, anyOrder)
            % [PROPERTY] Every double in the interp tables is the correctly
            % rounded conversion of its stored rational. Same check as for the
            % coefficient rows, and it is the one that caught MATLAB's literal
            % parsing corrupting numerators past 2^53 (D-30).
            C = gjToolbox.coeffTables(anyOrder);
            for nm = ["interpB", "interpA"]
                num = C.(nm + "Num");
                den = C.(nm + "Den");
                val = C.(nm);
                for k = 1:numel(val)
                    r = gjToolbox.Rat(num(k), den(k));
                    tc.verifyEqual(val(k), double(r), sprintf( ...
                        '%s(%d) at order %d: stored %.17g, exact %s', ...
                        nm, k, anyOrder, val(k), string(r)));
                end
            end
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tReturnedStructIsAValueCopy(tc)
            % [CONTRACT] THE ONE P-06 ASKS TO BE VERIFIED EXPLICITLY, and the
            % reason is the failure mode: an accessor handing out a shared
            % reference would let any caller corrupt every later call in the
            % session, silently, with nothing failing near the mutation.
            %
            % MATLAB's copy-on-write makes this safe. "The language guarantees
            % it" is exactly the kind of premise that turns out to have an
            % exception, so it is asserted rather than trusted.
            first = gjToolbox.coeffTables(8);
            original = first.bCorrect;
            first.bCorrect(:) = 999;
            first.interp.b(:) = -1;
            first.nodes(1) = 12345;

            second = gjToolbox.coeffTables(8);
            tc.verifyEqual(second.bCorrect, original, 'AbsTol', 0, ...
                'mutating the returned struct corrupted the cache');
            tc.verifyNotEqual(second.interp.b(1), -1);
            tc.verifyNotEqual(second.nodes(1), 12345);
        end

        function tCachedValueEqualsTheFreshOne(tc, anyOrder)
            % [CONTRACT] The cache returns the same numbers as the first call,
            % not merely something the same shape. A cache that quietly served
            % a different order would pass every dimension check above.
            a = gjToolbox.coeffTables(anyOrder);
            b = gjToolbox.coeffTables(anyOrder);
            tc.verifyEqual(b.order, anyOrder);
            tc.verifyEqual(b.bSummed, a.bSummed, 'AbsTol', 0);
            tc.verifyEqual(b.interp.a, a.interp.a, 'AbsTol', 0);
        end

        function tUnsupportedOrderIsRejected(tc)
            % [CONTRACT] The documented identifier, and the message says why
            % the ceiling is where it is rather than merely that it exists.
            for bad = {1, 15, 16, 2.5, -2, Inf, NaN}
                tc.verifyError(@() gjToolbox.coeffTables(bad{1}), ...
                    'gjToolbox:coeff:order', sprintf('%g', bad{1}));
            end
            try
                gjToolbox.coeffTables(15);
                tc.verifyFail('expected an error');
            catch err
                tc.verifySubstring(err.message, '59 bits');
            end
        end

        function tValidationHappensBeforeTheCache(tc)
            % [CONTRACT] A bad order must raise whether or not something is
            % memoised, or the error behaviour would depend on the history of
            % the session - which is the kind of bug that reproduces on one
            % machine and not another.
            gjToolbox.coeffTables(6);            % warm the cache
            tc.verifyError(@() gjToolbox.coeffTables(15), ...
                'gjToolbox:coeff:order');
        end

        function tSolvesNothing(tc)
            % [CONTRACT] R2, asserted structurally: this function must contain
            % no linear solve, no inversion and no polynomial fit. A future
            % edit that "just computes it here" is the exact regression v1.8
            % was, and it would pass every numerical test in this class.
            root = fileparts(fileparts(mfilename('fullpath')));
            src = string(fileread(fullfile(root, 'toolbox', '+gjToolbox', ...
                'coeffTables.m')));
            code = splitlines(src);
            code = code(~startsWith(strtrim(code), "%"));
            body = strjoin(code, newline);
            for banned = ["mldivide", "inv(", "polyfit", "linsolve", "\\"]
                tc.verifyFalse(contains(body, banned), sprintf( ...
                    ['gjToolbox.coeffTables contains "%s". It is a lookup: ' ...
                     'solving here is what v1.8 did, at condition numbers ' ...
                     'reaching 2.2e12.'], banned));
            end
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'perf'})

        function tCachedCallIsCheap(tc)
            % [PERF] P-06 asks for a repeat call under 1 microsecond.
            %
            % TOLERANCE ORIGIN. Unlike the Budget counter, this one is a
            % genuine per-step cost: the stepper reaches for the tables every
            % step, and a 30-day arc at h = 5 s is 518,400 steps. At 1 us that
            % is half a second of lookup against roughly 31 s of force model -
            % acceptable. The figure is the specification's and it is
            % reachable here, unlike the 100 ns asked of Budget.
            gjToolbox.coeffTables(8);                 % warm
            n = 2e4;
            t0 = tic;
            for k = 1:n
                C = gjToolbox.coeffTables(8);         %#ok<NASGU>
            end
            perCall = toc(t0) / n;
            fprintf('    gjToolbox.coeffTables cached: %.3f microseconds\n', ...
                perCall * 1e6);
            tc.verifyLessThan(perCall, 1e-6, sprintf( ...
                'cached lookup cost %.3f us against the 1 us budget', ...
                perCall * 1e6));
        end

        function tFirstCallIsUnderAMillisecond(tc)
            % [PERF] The uncached path, measured on an order nothing else in
            % the suite touches so the cache really is cold. Reported as well
            % as gated: a first call that quietly grew would mean somebody had
            % started computing something here.
            clear gjToolbox.coeffTables                            %#ok<CLFUNC>
            t0 = tic;
            C = gjToolbox.coeffTables(13);                         %#ok<NASGU>
            first = toc(t0);
            fprintf('    gjToolbox.coeffTables first call: %.3f ms\n', ...
                first * 1e3);
            tc.verifyLessThan(first, 1e-3, sprintf( ...
                'first call took %.3f ms against the 1 ms budget', ...
                first * 1e3));
        end
    end
end
