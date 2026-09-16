classdef tCoefficientProperties < matlab.unittest.TestCase
%TCOEFFICIENTPROPERTIES The coefficient tables against an OUTSIDE authority.
%   Class map (every test declares its class in its own H1 comment):
%     [REFERENCE]   agreement with an authority not built here
%     [PROPERTY]    an identity that must hold for all inputs in a set
%     [CONTRACT]    the documented interface: shapes, identifiers, gate rules
%
%   WHAT THIS FILE IS FOR, AND WHAT IT DELIBERATELY DOES NOT REPEAT.
%   L9.2 lists seven properties. FIVE OF THEM ARE ALREADY DISCHARGED and are
%   not re-asserted here: gjToolbox.coeffVerify implements exactness,
%   symmetry, shift invariance, predictor/corrector consistency and the error
%   constants, and tCoeffVerify.tAllCoversEveryOrder already runs every one
%   of them over EVERY supported order against the shipped data. The verifier
%   carries two more that L9.2 does not list - the Milne device and the
%   ordinate rows - so the shipped instrument is ahead of the component text
%   rather than behind it. A second class re-running those would be the
%   duplication this stage exists to remove (decision D-211).
%
%   WHAT WAS GENUINELY MISSING is here:
%     item 6  the published table, as an EXTERNAL oracle
%     item 7  every entry finite and of plausible magnitude
%     item 5's second half, that the error constants predict a MEASURED
%             order of convergence rather than only satisfying their own
%             definition
%
%   WHY THE EXTERNAL ORACLE IS THE IMPORTANT ONE. Everything else the
%   toolbox knows about its coefficients it derived itself - the
%   exact-rational generation, coeffVerify's properties, the Adams-Moulton
%   identity in the Python mirror. Those are good checks and they are all
%   internally consistent BY CONSTRUCTION: the same mathematics asked in
%   different ways. A table wrong in a way the derivation was also wrong
%   about would pass all of them. fixtures.publishedGj8 holds numbers other
%   people computed and published, which is the only check that can fail for
%   that reason.
%
%   WHAT THE ORACLE PROTECTS, AND WHAT CARRIES THE REST OF THE CHAIN.
%   Fault injection measured this rather than assuming it. coeffData stores
%   each coefficient TWICE - as an exact integer pair and as a separate
%   double literal - so the oracle below, which compares INTEGERS, does not
%   by itself protect the arc, which runs on the DOUBLES. The link is
%   tCoeffGenerate.tStoredDoublesAreCorrectlyRounded, which asserts every
%   stored double equals the correctly rounded conversion of its stored
%   rational, bit for bit, over every order and all eleven families. The
%   chain is therefore: published integers = our integers (here) -> our
%   doubles are those integers (tCoeffGenerate) -> the arc. Corrupting
%   aCorrectNum alone was measured to leave the propagated arc BIT-IDENTICAL,
%   which is exactly why that middle link has to exist and be named.
%
%   AND THE ORACLE REACHES WHERE NO ARC CAN. Injecting a one-unit error into
%   bSummed(5,3) - the mid-corrector row for the centre node, the point the
%   startup is GIVEN rather than computes - left the one-day arc errors
%   bit-identical at every step size tried. No convergence test, no precision
%   test and no regression arc can fail on that entry. The external table can,
%   and did, naming the cell.
%
%   SYNTAX
%     results = runtests('tCoefficientProperties')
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
%     The reference comparison is of the stored INTEGERS, never of the
%     doubles they divide to: two different rationals can round to the same
%     double, so an equality of doubles would be a weaker claim than the one
%     being made.
%
%   EXAMPLE
%     runtests('tCoefficientProperties', 'Tag', 'reference')
%
%   See also FIXTURES.PUBLISHEDGJ8, GJTOOLBOX.COEFFDATA,
%   GJTOOLBOX.COEFFVERIFY.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-16 10:30 UTC by Claude (Anthropic).

    properties (TestParameter)
        anyOrder = num2cell(2:14);
    end

    methods (TestClassSetup)
        function addPaths(tc)
            import matlab.unittest.fixtures.PathFixture
            here = fileparts(mfilename('fullpath'));
            tc.applyFixture(PathFixture(fullfile(fileparts(here), ...
                'toolbox')));
            tc.applyFixture(PathFixture(here));
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'reference'})

        function tTheOrderEightTableIsThePublishedOne(tc)
            % [REFERENCE] L9.2 ITEM 6, AND THE ONLY EXTERNAL CHECK THE
            % COEFFICIENTS HAVE. Berry & Healy (2004) Tables 5 and 6, via
            % Koblick's File Exchange #36542 - numbers computed by other
            % people, decades ago, and published.
            %
            % THE COMPARISON IS OF THE STORED INTEGERS. coeffData keeps each
            % coefficient as an exact numerator over an exact denominator,
            % and so does the fixture, so this asserts that the two are the
            % same RATIONAL - not that they round to the same double. Two
            % different rationals can do that.
            p = fixtures.publishedGj8();
            C = gjToolbox.coeffData(8);
            tc.verifyEqual(C.bSummedNum, p.bSummedNum, ...
                'velocity mid-correctors, numerators');
            tc.verifyEqual(C.bSummedDen, p.bSummedDen, ...
                'velocity mid-correctors, denominators');
            tc.verifyEqual(C.aSummedNum, p.aSummedNum, ...
                'position mid-correctors, numerators');
            tc.verifyEqual(C.aSummedDen, p.aSummedDen, ...
                'position mid-correctors, denominators');
            tc.verifyEqual(C.aPredictNum, p.aPredictNum, ...
                'position predictor, numerators');
            tc.verifyEqual(C.aPredictDen, p.aPredictDen, ...
                'position predictor, denominators');
        end

        function tTheVelocityPredictorDiffersByTheDocumentedIdentity(tc)
            % [REFERENCE] THE ONE DIFFERENCE, AND IT IS AN IDENTITY.
            % Berry & Healy give two formulations - their equations (68) and
            % (70) - differing in whether the leading sum term is carried
            % with the COEFFICIENTS or with the SUM, and they say plainly
            % that the coefficients then differ. gjToolbox.coeffData uses one
            % and the published table the other, and the two differ by
            % exactly (-1)^k C(9,k) / 2.
            %
            % ASSERTED AS AN IDENTITY, NOT A TOLERANCE, because that is what
            % it is: measured deviation exactly zero, not "agrees to 1e-16".
            % A band here would hide precisely the kind of error the oracle
            % exists to catch - a predictor row that was nearly right.
            p = fixtures.publishedGj8();
            C = gjToolbox.coeffData(8);
            published = double(p.bPredictNum) ./ double(p.bPredictDen);
            k = 0:8;
            shift = arrayfun(@(j) nchoosek(9, j), k) .* ((-1) .^ k) / 2;
            tc.verifyEqual(published - C.bPredict, shift, 'AbsTol', 0, ...
                'the convention shift is exact');
        end

        function tThePublishedStencilIsOurStencil(tc)
            % [REFERENCE] The comparison above needs no reordering, and this
            % is why: the published columns run -4 to +4 and so do ours. If
            % that stopped being true the comparison would silently become a
            % comparison of differently ordered things, and every assertion
            % above would still be checking SOMETHING.
            C = gjToolbox.coeffData(8);
            tc.verifyEqual(C.nodes, -4:4, 'the shipped stencil');
            p = fixtures.publishedGj8();
            tc.verifySize(p.bSummedNum, [9 9], 'the published shape');
            tc.verifySize(p.aPredictNum, [1 9], 'the published predictor');
            tc.verifyNotEmpty(p.Source, 'and it cites where it came from');
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'property'}, ParameterCombination = 'sequential')

        function tEveryEntryIsFiniteAndOfPlausibleMagnitude(tc, anyOrder)
            % [PROPERTY] L9.2 ITEM 7, which nothing asserted. The component
            % text's own reason: "a corrupted table often shows up here
            % first" - a NaN, an Inf, or an entry orders of magnitude from
            % its neighbours is what a bad merge or a truncated transfer
            % leaves behind, and it needs no clever property to catch.
            %
            % THE MAGNITUDE BAND IS MEASURED, NOT GUESSED. Across orders
            % 2..14 the largest |entry| of any summed row is under 4 and of
            % any predictor row under 130; the band is 1e4, which is wide
            % enough never to fire on a healthy table of any supported order
            % and narrow enough that a corrupted entry - which lands at 1e15
            % or Inf - cannot pass.
            C = gjToolbox.coeffData(anyOrder);
            rows = ["bSummed", "aSummed", "bPredict", "bPredictStep", ...
                "aPredict", "bCorrect", "aCorrect", "bOrdPredict", ...
                "aOrdPredict", "bOrdCorrect", "aOrdCorrect"];
            for name = rows
                v = C.(name);
                tc.verifyTrue(all(isfinite(v), 'all'), sprintf( ...
                    'order %d, %s: every entry finite', anyOrder, name));
                tc.verifyLessThan(max(abs(v), [], 'all'), 1e4, sprintf( ...
                    'order %d, %s: largest |entry| %.4g', anyOrder, name, ...
                    max(abs(v), [], 'all')));
                % AND NO DENOMINATOR IS ZERO, which is the one thing about
                % the exact pairs this test owns. Whether each pair DIVIDES
                % to the stored double is asserted by
                % tCoeffGenerate.tStoredDoublesAreCorrectlyRounded, and it
                % must stay there: past order 12 the numerators exceed 53
                % bits, so the double(Num) / double(Den) that would be
                % natural to write here rounds both operands first and gives
                % the wrong answer about six per cent of the time. Repeating
                % the check WRONGLY next to the right one is worse than not
                % repeating it.
                den = C.(name + "Den");
                tc.verifyTrue(all(den ~= 0, 'all'), sprintf( ...
                    'order %d, %s: no zero denominator', anyOrder, name));
            end
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'property'})

        function tTheErrorConstantsPredictTheMeasuredOrder(tc)
            % [PROPERTY] L9.2 ITEM 5's SECOND HALF, and nothing measured it.
            % gjToolbox.coeffVerify's property 5 checks the error constants
            % against their DEFINITION, which is a statement about the
            % algebra. This checks them against the arc: the order the
            % constants are derived for is the order the kernel actually
            % converges at.
            %
            % THE CLAIM IS Order + 2, from gjToolbox.Options's own help -
            % Order names the degree the coefficients are exact for, and the
            % double integration buys two. Measured on a one-day Kepler arc
            % at h = 240, 180, 144 and 120 s:
            %   Order 6   errors 1.15e3, 94.7, 13.1, 2.58   rates 8.67, 8.85, 8.93
            %   Order 8   errors 47.6, 2.63, 0.25, 0.0355   rates 10.07, 10.54, 10.71
            %   Order 10  errors 1.47, 0.0658, 4.4e-3, 4.5e-4  rates 10.8, 12.11, 12.49
            %
            % THE RATES APPROACH THE CLAIM FROM ABOVE, which is why the band
            % is not tight: the startup's contribution converges faster than
            % the stepping's, so the measured slope exceeds the asymptotic
            % one and falls towards it as h shrinks. The band [Order+1,
            % Order+3.5] on the finest pair therefore brackets Order+2 while
            % excluding Order and Order+4 - it distinguishes the claim from
            % its neighbours, which is what it is for, and a tighter band
            % would be asserting the startup rather than the coefficients.
            s = fixtures.circular();
            model = gjToolbox.referenceTwoBody(s.Mu);
            span = 86400;
            steps = [240 180 144 120];
            truth = gjToolbox.referenceKepler(s.R0, s.V0, span, s.Mu);
            for order = [6 8 10]
                err = zeros(size(steps));
                for k = 1:numel(steps)
                    sol = gjToolbox.propagate(model, [0 span], s.R0, ...
                        s.V0, gjToolbox.Options(Order = order, ...
                        Step = steps(k), OutputSelection = "final"));
                    err(k) = norm(sol.R(end, :).' - truth(:));
                end
                rate = log(err(end - 1) / err(end)) / ...
                    log(steps(end - 1) / steps(end));
                tc.verifyGreaterThan(rate, order + 1, sprintf( ...
                    'order %d: measured rate %.3f, claim %d', ...
                    order, rate, order + 2));
                tc.verifyLessThan(rate, order + 3.5, sprintf( ...
                    'order %d: measured rate %.3f, claim %d', ...
                    order, rate, order + 2));
                % AND THE SWEEP MUST ACTUALLY BE CONVERGING, or a flat curve
                % at the roundoff floor would satisfy any band containing
                % zero slope by accident.
                tc.verifyTrue(all(diff(err) < 0), sprintf( ...
                    'order %d: the error must fall throughout: %s', ...
                    order, mat2str(err, 3)));
            end
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tTheVerifierIsWhatOwnsTheOtherFiveItems(tc)
            % [CONTRACT] THIS TEST EXISTS SO THE OMISSION IS DELIBERATE AND
            % VISIBLE. L9.2's items 1 to 5 are not re-asserted in this class,
            % and a reader who does not know that would reasonably conclude
            % they are untested. They are owned by gjToolbox.coeffVerify and
            % exercised by tCoeffVerify over every order; this asserts that
            % the verifier really does cover every order and really does
            % carry at least the five properties, so the delegation is
            % checked rather than assumed (decision D-211).
            [kMin, kMax] = gjToolbox.orderRange();
            report = gjToolbox.coeffVerify("all");
            tc.verifyEqual(unique(report.Order).', kMin:kMax, ...
                'the verifier covers every supported order');
            tc.verifyTrue(all(report.Passed), 'and passes at all of them');
            perOrder = numel(unique(report.Property));
            tc.verifyGreaterThanOrEqual(perOrder, 5, sprintf( ...
                'at least L9.2 items 1-5 are graded; the verifier has %d', ...
                perOrder));
        end
    end
end
