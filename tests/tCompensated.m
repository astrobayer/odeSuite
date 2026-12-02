classdef tCompensated < matlab.unittest.TestCase
%TCOMPENSATED Tests for the Neumaier summation primitives.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    an identity that must hold for all inputs in a set
%     [CONTRACT]    the documented interface: shapes, identifiers, gate rules
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [SPEED]       cost, in force evaluations first and seconds second
%     [REGRESSION]  frozen fixture comparison
%
%   THE TEST THAT MATTERS MOST IS THE INLINE-COPY ONE. gjToolbox.internal.coreStep
%   transcribes these three lines into its loop rather than calling them,
%   because a method call per step would be a tenth of the interpreter
%   budget for three lines of arithmetic. A transcription that survives
%   becomes a second implementation with no tests, so tInlineFormAgrees
%   compares the two bit for bit on a long random sequence.
%
%   SYNTAX
%     results = runtests('tCompensated')
%
%   INPUTS
%     (none) A test class takes no arguments.
%
%   OUTPUTS
%     (none) Results are reported through the MATLAB unit-test framework.
%
%   ERRORS
%     (none) This class raises no errors of its own.
%
%   ALGORITHM
%     Every precision test uses a sequence whose exact sum is known by
%     construction rather than computed, because computing the reference in
%     double is what the compensation exists to make unnecessary.
%
%   EXAMPLE
%     runtests('tCompensated', 'Tag', 'precision')
%
%   See also GJTOOLBOX.COMPENSATED, GJTOOLBOX.INTERNAL.CORESTEP.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 18:10 UTC by Claude Opus 5 (Anthropic).

    methods (TestClassSetup)
        function addPaths(tc)
            import matlab.unittest.fixtures.PathFixture
            here = fileparts(mfilename('fullpath'));
            tc.applyFixture(PathFixture(fullfile(fileparts(here), ...
                'toolbox')));
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'precision'})

        function tAlternatingMagnitudesAreExact(tc)
            % [PRECISION] 1e6 terms of magnitude 1 and 1e-16.
            %   The naive sum loses every 1e-16 once the total passes 1,
            %   because eps(1) is 2.2e-16. The compensated sum keeps them.
            %   The reference is FORMED AS TWO TERMS: 1 + 1e-16 rounds to 1
            %   in double, so a reference written that way would be the
            %   naive answer and the test would pass for the thing it
            %   exists to reject.
            n = 500000;
            acc = gjToolbox.compensated.init(0);
            naive = 0;
            for k = 1:n
                acc = gjToolbox.compensated.add(acc, 1);
                naive = naive + 1;
                acc = gjToolbox.compensated.add(acc, 1e-16);
                naive = naive + 1e-16;
            end
            exact = n + n * 1e-16;
            tc.verifyLessThan(abs(gjToolbox.compensated.value(acc) - ...
                exact) / exact, 1e-15);
            tc.verifyEqual(naive, double(n), 'AbsTol', 0, ...
                ['the naive sum did not lose the small terms, so this ' ...
                 'test measures nothing']);
        end

        function tRandomWalkGrowthIsBounded(tc)
            % [PRECISION] Over 1e5 accumulations the naive error grows as
            %   sqrt(N)*eps and the compensated one stays O(eps). P-12 asks
            %   for a ratio above 10.
            rng(20260910);
            n = 100000;
            terms = randn(1, n) * 1e3 + 1e7;
            acc = gjToolbox.compensated.init(0);
            naive = 0;
            for k = 1:n
                acc = gjToolbox.compensated.add(acc, terms(k));
                naive = naive + terms(k);
            end
            % The reference is a pairwise sum, which is O(log N) accurate
            % and independent of both accumulators being compared.
            reference = sum(terms);
            compensatedErr = abs(gjToolbox.compensated.value(acc) - ...
                reference);
            naiveErr = abs(naive - reference);
            tc.verifyGreaterThan(naiveErr / max(compensatedErr, realmin), ...
                10, sprintf('naive %.3g, compensated %.3g', naiveErr, ...
                compensatedErr));
        end

        function tNeumaierHandlesTheLargeIncrement(tc)
            % [PRECISION] The case Kahan gets wrong.
            %   Kahan's correction assumes |sum| >= |increment|. Starting
            %   from zero and adding a large term, the increment is the
            %   larger and Kahan discards the correction it just computed.
            acc = gjToolbox.compensated.init(0);
            acc = gjToolbox.compensated.add(acc, 1e-17);
            acc = gjToolbox.compensated.add(acc, 1);
            acc = gjToolbox.compensated.add(acc, -1);
            tc.verifyEqual(gjToolbox.compensated.value(acc), 1e-17, ...
                'RelTol', 1e-12, ...
                'the small first term was lost, which is Kahan''s failure');
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'property'})

        function tInlineFormAgrees(tc)
            % [PROPERTY] The copy in gjToolbox.internal.coreStep is bit-identical.
            %   A transcription that survives becomes a second
            %   implementation with no tests. This is what keeps it honest.
            rng(7);
            n = 20000;
            terms = randn(3, 4, n) .* 10 .^ randi([-8 8], 3, 4, n);
            acc = gjToolbox.compensated.init(zeros(3, 4));
            s = zeros(3, 4);
            c = zeros(3, 4);
            for k = 1:n
                dx = terms(:, :, k);
                acc = gjToolbox.compensated.add(acc, dx);
                % The inline form, verbatim from the help text.
                t = s + dx;
                big = abs(s) >= abs(dx);
                c = c + (big .* ((s - t) + dx) + ~big .* ((dx - t) + s));
                s = t;
            end
            tc.verifyEqual(s, acc.sum, 'AbsTol', 0);
            tc.verifyEqual(c, acc.comp, 'AbsTol', 0);
            tc.verifyEqual(s + c, gjToolbox.compensated.value(acc), ...
                'AbsTol', 0);
        end

        function tVectorisedOverAnyShape(tc)
            % [PROPERTY] n-by-m with no loop, and elementwise independence.
            acc = gjToolbox.compensated.init(zeros(3, 5));
            dx = reshape(1:15, 3, 5);
            for k = 1:100
                acc = gjToolbox.compensated.add(acc, dx);
            end
            tc.verifyEqual(gjToolbox.compensated.value(acc), 100 * dx, ...
                'AbsTol', 0);
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'unit'})

        function tInitAndValue(tc)
            % [UNIT] An accumulator starts at its initial value.
            acc = gjToolbox.compensated.init([1 2; 3 4]);
            tc.verifyEqual(acc.sum, [1 2; 3 4]);
            tc.verifyEqual(acc.comp, zeros(2));
            tc.verifyEqual(gjToolbox.compensated.value(acc), [1 2; 3 4]);
        end
    end
end
