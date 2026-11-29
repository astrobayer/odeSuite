classdef tIrkTables < matlab.unittest.TestCase
%TIRKTABLES Tests for the Gauss-Legendre tableau and its cached accessor.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    an identity that must hold for all inputs in a set
%     [CONTRACT]    the documented interface: shapes, identifiers, gate rules
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [SPEED]       cost, in force evaluations first and seconds second
%     [REGRESSION]  frozen fixture comparison
%
%   WHAT THIS FILE IS FOR, AND WHY IT CARRIES MORE WEIGHT THAN THE GJ
%   EQUIVALENT. gjToolbox.coeffData stores every coefficient twice - as an
%   exact rational and as its correctly rounded double - so
%   gjToolbox.coeffVerify can compare the two mechanically. The
%   Gauss-Legendre tableau CANNOT be stored that way: its nodes are roots of
%   the shifted Legendre polynomial, algebraic irrationals, and
%   gjToolbox.Rat holds int64 over int64. Decisions D-92 and D-94.
%
%   So there is no rational beside the double to check against, and this file
%   is what replaces it: the shipped DOUBLES are re-checked against rational
%   identities, in MATLAB, on the values the kernel will actually multiply. A
%   wrong digit in the generated file fails here whatever produced it.
%
%   AND THE CHECKS ARE NOT EQUAL, which decision D-93 measured rather than
%   assumed. Interpolatory quadrature is exact to degree s-1 for ANY node set,
%   and the Butcher matrix IS the collocation integrals, so C(s), the row sums
%   and the low-degree conditions are tautologies of the construction. What
%   pins the nodes to the Legendre roots is the GAUSS PROPERTY - exactness at
%   degrees s to 2s-1 - and nothing else in the algebra does. The tests below
%   say which is which instead of reporting a row of green ticks.
%
%   EVERY BAND HERE WAS MEASURED, not chosen - and the one that was not is
%   the one that failed the first dispatch, which is the whole argument for
%   the rule. Worst residual over s = 2..8 on the shipped doubles:
%     Gauss property                    1.11e-16   against AbsTol 1e-14
%     node symmetry                     EXACTLY 0  against AbsTol 0
%     row sums                          2.22e-16   against AbsTol 1e-14
%     interpolant against the tableau   2.37e-13   against AbsTol 1e-11
%     published tableaux                1.11e-16   against AbsTol 1e-15
%     antiderivative relation           2.17e-16   against RelTol 1e-14
%   The last one is RELATIVE and the rest absolute, because it is the only
%   quantity here that is not O(1): the Lagrange coefficients of eight
%   interior nodes reach 2275. Set absolutely at 1e-14 by analogy with its
%   neighbours, it was below the roundoff of its own operands and failed at
%   s = 8. Design rule R6 - a tolerance is a claim about which error
%   dominates, and here that error is relative.
%
%   NO [SPEED] ROW, DELIBERATELY. The accessor's memoisation is asserted
%   functionally below, bitwise, which is the contract. Its SPEED is the same
%   containers.Map pattern tCoeffTables already measures, and a second budget
%   on an already-measured mechanism would be a number to maintain rather
%   than evidence.
%
%   SYNTAX
%     results = runtests('tIrkTables')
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
%     Every property is swept over the whole supported range, read from
%     gjToolbox.irkStageRange rather than written out, so that widening the
%     range without regenerating the data file fails here.
%
%   EXAMPLE
%     runtests('tIrkTables', 'Tag', 'property')
%
%   See also GJTOOLBOX.IRKTABLES, GJTOOLBOX.IRKDATA,
%   GJTOOLBOX.IRKSTAGERANGE.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-13 09:00 UTC by Claude (Anthropic).

    methods (TestClassSetup)
        function addPaths(tc)
            import matlab.unittest.fixtures.PathFixture
            here = fileparts(mfilename('fullpath'));
            tc.applyFixture(PathFixture(fullfile(fileparts(here), ...
                'toolbox')));
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'unit'})

        function tEveryStageCountLoadsWithTheDocumentedShapes(tc)
            % [UNIT] The help promises s-by-s and s-by-(s+1); a shape that is
            % one out is wrong at every use and silent at load.
            [sMin, sMax] = gjToolbox.irkStageRange();
            for s = sMin:sMax
                T = gjToolbox.irkTables(s);
                tc.verifyEqual(T.stages, s);
                tc.verifyEqual(T.order, 2 * s, sprintf('order, s = %d', s));
                tc.verifySize(T.c, [1 s], sprintf('c, s = %d', s));
                tc.verifySize(T.b, [1 s], sprintf('b, s = %d', s));
                tc.verifySize(T.A, [s s], sprintf('A, s = %d', s));
                tc.verifySize(T.interpB, [s s + 1], ...
                    sprintf('interpB, s = %d', s));
                tc.verifySize(T.interpA, [s s + 2], ...
                    sprintf('interpA, s = %d', s));
                tc.verifySize(T.cT, [s 1], sprintf('cT, s = %d', s));
                tc.verifySize(T.bT, [s 1], sprintf('bT, s = %d', s));
                tc.verifyTrue(all(isfinite(T.A(:))), ...
                    sprintf('A finite, s = %d', s));
            end
        end

        function tTheTwoStageTableauIsThePublishedOne(tc)
            % [UNIT] AN ORACLE FROM OUTSIDE THIS REPOSITORY. Hairer, Norsett
            % and Wanner, Solving ODEs I, Table II.7.1, the Kuntzmann-Butcher
            % tableau at s = 2:
            %     c = (3 -+ sqrt(3))/6,  b = [1/2 1/2],
            %     A = [1/4, 1/4 - sqrt(3)/6; 1/4 + sqrt(3)/6, 1/4]
            % Written out in closed form here rather than as decimals, so the
            % assertion is against the mathematics and not against a copy of
            % the file it checks.
            T = gjToolbox.irkTables(2);
            r3 = sqrt(3);
            tc.verifyEqual(T.c, [(3 - r3) / 6, (3 + r3) / 6], ...
                'AbsTol', 1e-15);
            tc.verifyEqual(T.b, [0.5 0.5], 'AbsTol', 1e-15);
            tc.verifyEqual(T.A, [0.25, 0.25 - r3 / 6; ...
                                 0.25 + r3 / 6, 0.25], 'AbsTol', 1e-15);
        end

        function tTheThreeStageTableauIsThePublishedOne(tc)
            % [UNIT] The same source at s = 3: nodes (5 -+ sqrt(15))/10 and
            % 1/2, weights 5/18, 4/9, 5/18.
            T = gjToolbox.irkTables(3);
            r15 = sqrt(15);
            tc.verifyEqual(T.c, [(5 - r15) / 10, 0.5, (5 + r15) / 10], ...
                'AbsTol', 1e-15);
            tc.verifyEqual(T.b, [5 / 18, 4 / 9, 5 / 18], 'AbsTol', 1e-15);
        end

        function tTheNodesAreStrictlyInsideTheStepAndAscending(tc)
            % [UNIT] Gauss-Legendre nodes are INTERIOR - neither endpoint is a
            % node, which is exactly why the method is fully implicit and has
            % no explicit first stage to exploit.
            [sMin, sMax] = gjToolbox.irkStageRange();
            for s = sMin:sMax
                c = gjToolbox.irkTables(s).c;
                tc.verifyTrue(all(c > 0 & c < 1), ...
                    sprintf('interior, s = %d', s));
                tc.verifyTrue(all(diff(c) > 0), ...
                    sprintf('ascending, s = %d', s));
            end
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'property'})

        function tTheGaussPropertyIsWhatPinsTheNodes(tc)
            % [PROPERTY] THE LOAD-BEARING CHECK, and decision D-93 is why it
            % is singled out. sum_i b_i c_i^k = 1/(k+1) holds for k up to
            % s-1 for ANY node set - interpolatory quadrature is exact there
            % whatever the nodes - so those degrees say nothing. Exactness at
            % k = s .. 2s-1 is the GAUSS property and holds only because the
            % nodes are the Legendre roots.
            %
            % 1e-14 absolute. Measured worst residual over s = 2..8 on the
            % shipped doubles: 1.11e-16, so the band is ninety times the
            % roundoff it has to tolerate and still twelve decades below the
            % 1e-2-scale error a wrong leading digit would produce.
            [sMin, sMax] = gjToolbox.irkStageRange();
            for s = sMin:sMax
                T = gjToolbox.irkTables(s);
                for k = s:(2 * s - 1)
                    got = sum(T.b .* T.c .^ k);
                    tc.verifyEqual(got, 1 / (k + 1), 'AbsTol', 1e-14, ...
                        sprintf('Gauss property, s = %d, k = %d', s, k));
                end
            end
        end

        function tTheNodesAndWeightsAreExactlySymmetric(tc)
            % [PROPERTY] AND EXACTLY IS MEANT, with no tolerance at all. The
            % Gauss-Legendre points are symmetric about the midpoint, and the
            % emitted doubles round symmetrically too: measured residual is
            % EXACTLY ZERO at every stage count from 2 to 8. A band here
            % would hide the one thing this test can say.
            [sMin, sMax] = gjToolbox.irkStageRange();
            for s = sMin:sMax
                T = gjToolbox.irkTables(s);
                tc.verifyEqual(T.c + fliplr(T.c), ones(1, s), ...
                    'AbsTol', 0, sprintf('node symmetry, s = %d', s));
                tc.verifyEqual(T.b, fliplr(T.b), 'AbsTol', 0, ...
                    sprintf('weight symmetry, s = %d', s));
            end
        end

        function tTheRowSumsConfirmTheConstructionAndNothingMore(tc)
            % [PROPERTY] A e = c and sum(b) = 1 hold IDENTICALLY because A is
            % defined as int_0^c_i L_j and b as int_0^1 L_j - they are
            % tautologies of the construction, and decision D-93 measured
            % them blind to a node in the wrong place. They are kept because
            % they DO catch a corrupted stored table, which is this file's
            % failure mode and not the derivation's, and they are labelled
            % here so nobody reads them as evidence about the nodes.
            % 1e-14; measured worst 2.22e-16.
            [sMin, sMax] = gjToolbox.irkStageRange();
            for s = sMin:sMax
                T = gjToolbox.irkTables(s);
                tc.verifyEqual(sum(T.A, 2), T.cT, 'AbsTol', 1e-14, ...
                    sprintf('A*e = c, s = %d', s));
                tc.verifyEqual(sum(T.b), 1, 'AbsTol', 1e-14, ...
                    sprintf('sum(b) = 1, s = %d', s));
            end
        end

        function tTheInterpolantAgreesWithTheTableau(tc)
            % [PROPERTY] NOT A TAUTOLOGY, which is what makes it worth the
            % lines. interpB holds polynomial coefficients in sigma built by
            % term-by-term integration; b and A come from a direct
            % interpolatory quadrature. Two code paths, so agreement is
            % evidence: the interpolant at sigma = 1 must be b, and at
            % sigma = c_i must be row i of A. That identity is also the
            % promise the dense output rests on.
            % 1e-11; measured worst 1.47e-13 at s = 8, larger than the other
            % bands because s+1 coefficients of alternating sign are summed.
            [sMin, sMax] = gjToolbox.irkStageRange();
            for s = sMin:sMax
                T = gjToolbox.irkTables(s);
                atOne = arrayfun(@(k) polyval(fliplr(T.interpB(k, :)), 1), ...
                    1:s);
                tc.verifyEqual(atOne, T.b, 'AbsTol', 1e-11, ...
                    sprintf('interpB(1) = b, s = %d', s));
                for i = 1:s
                    atNode = arrayfun(@(k) ...
                        polyval(fliplr(T.interpB(k, :)), T.c(i)), 1:s);
                    tc.verifyEqual(atNode, T.A(i, :), 'AbsTol', 1e-11, ...
                        sprintf('interpB(c_%d) = A row, s = %d', i, s));
                end
            end
        end

        function tTheDensePositionIsTheAntiderivativeOfTheVelocity(tc)
            % [PROPERTY] What makes dense position and velocity CONSISTENT -
            % v is exactly dr/dt - rather than two interpolants that happen to
            % be close. interpA differentiated term by term must be interpB.
            %
            % A RELATIVE BAND, AND THE FIRST DISPATCH IS WHY. This test first
            % carried AbsTol 1e-14, by analogy with its neighbours, and was
            % the only band in this file NOT measured first. It failed on CI
            % at index 6 of s = 8: residual 2.842e-14 on a coefficient of
            % -169.4, which is a RELATIVE error of 1.68e-16 - one ulp, and
            % below the roundoff of a number that size.
            %
            % These coefficients are not O(1) like everything else here. The
            % Lagrange basis of eight interior nodes has coefficients reaching
            % 2275, spanning three decades across s = 2..8, so the dominant
            % error is the rounding of large numbers and the claim a tolerance
            % makes about it has to be relative (design rule R6). Measured
            % worst relative residual over s = 2..8: 2.166e-16, flat in s
            % exactly as one ulp should be, against the 1e-14 below - forty-six
            % times the headroom. The AbsTol rides alongside for the leading
            % coefficients, which are EXACTLY zero and which a relative
            % comparison cannot admit.
            [sMin, sMax] = gjToolbox.irkStageRange();
            for s = sMin:sMax
                T = gjToolbox.irkTables(s);
                for k = 1:s
                    a = T.interpA(k, :);
                    d = a(2:end) .* (1:(numel(a) - 1));
                    tc.verifyEqual(d, T.interpB(k, :), ...
                        'RelTol', 1e-14, 'AbsTol', 1e-15, ...
                        sprintf('d/dsigma interpA = interpB, s = %d, k = %d', ...
                            s, k));
                end
            end
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tTheStageRangeIsBoundToWhatTheDataFileServes(tc)
            % [CONTRACT] R1, MECHANICALLY. The bounds live in three places -
            % gjToolbox.irkStageRange, the Python generator's MIN/MAX_STAGES,
            % and the emitted switch in gjToolbox.irkData - and two literals
            % trusted to agree is exactly what R1 forbids. This binds them in
            % BOTH directions: every count inside the range must load, and
            % one step outside each end must refuse. Widen the range without
            % regenerating the data file and the first half fails; narrow it
            % and the second half does.
            [sMin, sMax] = gjToolbox.irkStageRange();
            for s = sMin:sMax
                tc.verifyWarningFree(@() gjToolbox.irkData(s), ...
                    sprintf('s = %d should load', s));
            end
            tc.verifyError(@() gjToolbox.irkData(sMin - 1), ...
                'gjToolbox:irk:stages');
            tc.verifyError(@() gjToolbox.irkData(sMax + 1), ...
                'gjToolbox:irk:stages');
        end

        function tTheAccessorRefusesEveryNonStageCount(tc)
            % [CONTRACT] The documented identifier, for each way of being
            % wrong: out of range, fractional, non-finite, non-scalar and
            % non-numeric.
            id = 'gjToolbox:irk:stages';
            tc.verifyError(@() gjToolbox.irkTables(1), id, 'below');
            tc.verifyError(@() gjToolbox.irkTables(9), id, 'above');
            tc.verifyError(@() gjToolbox.irkTables(2.5), id, 'fractional');
            tc.verifyError(@() gjToolbox.irkTables(NaN), id, 'NaN');
            tc.verifyError(@() gjToolbox.irkTables(Inf), id, 'Inf');
            tc.verifyError(@() gjToolbox.irkTables([2 3]), id, 'vector');
            tc.verifyError(@() gjToolbox.irkTables("6"), id, 'string');
        end

        function tTheRangeIsCheckedBeforeTheCache(tc)
            % [CONTRACT] A bad request must raise the same identifier whether
            % or not something is memoised, or the error behaviour depends on
            % the history of the session - which is the defect
            % gjToolbox.coeffTables carries a comment about, and this is the
            % test that says this accessor does not have it.
            gjToolbox.irkTables(4);                % warm the cache
            tc.verifyError(@() gjToolbox.irkTables(9), ...
                'gjToolbox:irk:stages');
        end

        function tTheCacheReturnsTheIdenticalStruct(tc)
            % [CONTRACT] BITWISE. Memoisation must be invisible: the second
            % call is the same numbers, not merely close ones, or every
            % downstream bit-for-bit claim depends on call order.
            first = gjToolbox.irkTables(5);
            second = gjToolbox.irkTables(5);
            tc.verifyEqual(second, first, 'AbsTol', 0);
        end

        function tTheGeneratedFileSaysItIsGenerated(tc)
            % [CONTRACT] The file is written by Python and a hand edit would
            % be silently discarded by the next regeneration, so the header
            % has to say so - and a header is only a claim until something
            % reads it.
            here = fileparts(mfilename('fullpath'));
            txt = fileread(fullfile(fileparts(here), 'toolbox', ...
                '+gjToolbox', 'irkData.m'));
            tc.verifySubstring(txt, 'GENERATED - DO NOT EDIT');
            tc.verifySubstring(txt, 'irk_reference.py');
        end
    end
end
