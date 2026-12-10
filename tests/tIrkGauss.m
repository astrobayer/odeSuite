classdef tIrkGauss < matlab.unittest.TestCase
%TIRKGAUSS Tests for the s-stage Gauss-Legendre collocation integrator.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    an identity that must hold for all inputs in a set
%     [CONTRACT]    the documented interface: shapes, identifiers, gate rules
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [COST]        a deterministic cost law: force evaluations, memory (D-328)
%     [REGRESSION]  frozen fixture comparison
%
%   WHAT THIS FILE IS FOR. gjToolbox.altIrkGauss is the toolbox's SYMPLECTIC
%   witness: the long-arc claims about bounded energy error need a method
%   whose boundedness is a theorem and not a measurement. So the tests here
%   are not "does it integrate" - a wrong integrator would still integrate -
%   they are the four properties that make it a witness: order 2s at the
%   nodes, a symplectic one-step map, a secular energy slope below the
%   summed kernel's, and agreement with gjToolbox.propagate once both are
%   past the other's error.
%
%   EVERY BAND CAME FROM tools/python/gj_irk_mirror.py FIRST, which is what
%   tier B means: no number here was chosen, and the ones the component
%   prompt supplied were wrong in three places. Decision D-97 records the
%   measurements; the ones that matter here are
%     order at the nodes              2s, rates 3.98/4.00/4.00 at s = 2
%     symplectic defect              2.7e-18 to 1.1e-16 over s = 2..8
%     dense output between nodes     s, s+1, s+2 in (a, v, r), NOT 2s
%     secular energy slope ratio     9.9x the summed kernel's, asserted 3x
%     agreement with the GJ kernel   2.6e-12 from s = 4, GJ-8's own error
%     cost per step                  1 + (k+1)s = 11, 16, 31 at s = 2, 3, 6
%
%   THE TWO BANDS D-98 LEFT LOOSE ARE NOW TIGHTENED ON TIER-A NUMBERS,
%   which is the discharge D-98 named. Round B was Tier B and could not
%   measure this arithmetic, so it asserted the 1e-14 the component prompt
%   asked for and recorded the mirror's 1.1e-16 beside it. Measured here, on
%   the very grids these tests use:
%     oscillator symplectic defect   0 to 2.220e-16 over s = 2,4,6,8 and
%                                    h = 0.1, 0.5 -> asserted at 1e-15
%     |det(Phi) - 1|, same grid      0 to 2.220e-16 -> asserted at 1e-15
%     one step, s = 4, h = 0.05      relative 1.22e-16 -> asserted at 1e-15
%   The MATLAB arithmetic reaches exactly what the mirror reached. Widening
%   any of them would be a finding (rule R6).
%
%   AND THE VARIATIONAL COLUMNS ARRIVED WITH D-202, which corrects rather
%   than implements what D-96 sketched. The numbers those tests assert, all
%   measured on Tier A first:
%     two-body Phi against the summed kernel   8.7e-12 relative
%     normalised symplectic defect, s = 2..8   4.2e-23 to 1.7e-19
%     |det(Phi) - 1|, two-body, s = 2..8       up to 1.19e-14
%     force evaluations with and without Phi   IDENTICAL, every stage count
%
%   SYNTAX
%     results = runtests('tIrkGauss')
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
%     The stage sweeps read gjToolbox.irkStageRange rather than writing the
%     bounds out, so widening the supported range without running the
%     integrator over it fails here.
%
%     THE SYMPLECTICITY TEST ASSEMBLES Phi EXACTLY, and that is the whole
%     reason it is on the oscillator rather than on two-body. The one-step
%     map of a Runge-Kutta method on a LINEAR problem is itself linear, so
%     its Jacobian IS the map: stepping 2n unit initial conditions gives Phi
%     with no differencing at all. Central differences would reach about
%     1e-8 and the claim is made at 1e-14. The two-body version needs the
%     analytic state transition matrix, which is the variational support
%     decision D-96 defers, and it is recorded as owed rather than faked.
%
%   EXAMPLE
%     runtests('tIrkGauss', 'Tag', 'contract')
%
%   See also GJTOOLBOX.ALTIRKGAUSS, GJTOOLBOX.IRKTABLES,
%   GJTOOLBOX.PROPAGATE, GJTOOLBOX.ALTSTORMERCOWELL.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-13 12:40 UTC by Claude (Anthropic).

    properties (Constant)
        Mu = 3.986004418e14;
        A = 6.878e6;
        R0 = [6.878e6; 0; 0];
        Omega = [1.0; 1.7; 0.4];
    end

    methods (TestClassSetup)
        function addPaths(tc)
            import matlab.unittest.fixtures.PathFixture
            here = fileparts(mfilename('fullpath'));
            tc.applyFixture(PathFixture(fullfile(fileparts(here), ...
                'toolbox')));
            % AND THE TEST FOLDER, for mockDynamicsSource: the breakpoint
            % refusal needs a source that DECLARES one, and the shipped
            % reference models deliberately declare none.
            tc.applyFixture(PathFixture(here));
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'unit'})

        function tOneOscillatorStepMatchesTheClosedForm(tc)
            % [UNIT] THE SHARPEST CHECK AVAILABLE. The oscillator is exactly
            % solvable, and one step of the order-8 method at h = 0.05 has a
            % truncation error near 1e-20 - four decades below roundoff - so
            % what is left to measure IS roundoff. The mirror got exactly
            % zero; the band was 1e-14 while this arithmetic was
            % unmeasured. Measured on Tier A it is 1.22e-16 relative in
            % velocity and EXACTLY zero in position, so the band is 1e-15,
            % a margin of eight, and it would still catch any coefficient
            % error, since those show at 1e-9 and above (decision D-202).
            h = 0.05;
            r0 = [1; 0.3; -0.2];
            v0 = [0; 0.5; 0.1];
            sol = tIrkGauss.oscillate([0 h], r0, v0, 4, h);
            [r, v] = gjToolbox.referenceTruthOscillator(tIrkGauss.Omega, ...
                r0, v0, h);
            tc.verifyEqual(sol.R(end, :).', r, 'RelTol', 1e-15, ...
                'AbsTol', 1e-15, 'position after one step');
            tc.verifyEqual(sol.V(end, :).', v, 'RelTol', 1e-15, ...
                'AbsTol', 1e-15, 'velocity after one step');
        end

        function tEveryStageCountRunsAndReportsItsOwnOrder(tc)
            % [UNIT] R3: the order is MEASURED from the tableau that ran,
            % not read from opts.Order - which this integrator does not read
            % at all. The sweep is over gjToolbox.irkStageRange, so shipping
            % a ninth tableau without running it fails here.
            [sMin, sMax] = gjToolbox.irkStageRange();
            for s = sMin:sMax
                sol = tIrkGauss.kepler([0 600], s, 60);
                tc.verifyClass(sol, 'gjToolbox.Solution');
                tc.verifyEqual(sol.Coefficients.Order, 2 * s, ...
                    sprintf('reported order, s = %d', s));
                tc.verifyEqual(sol.Coefficients.Source, ...
                    "gjToolbox.irkData", sprintf('source, s = %d', s));
                tc.verifyEqual(sol.Sums.Stages, s, ...
                    sprintf('stage count in Sums, s = %d', s));
                tc.verifyEqual(numel(sol.T), 11, ...
                    sprintf('node count, s = %d', s));
                % AND T STARTS AT tspan(1), which is zero here, because the
                % run's times are on the caller's axis (D-159).
                tc.verifyEqual(sol.T(1), 0, sprintf('T(1), s = %d', s));
                tc.verifyTrue(all(isfinite(sol.R(:))), ...
                    sprintf('finite positions, s = %d', s));
            end
        end

        function tTheAccelerationAtEveryNodeIsTheModelsOwn(tc)
            % [UNIT] NOT THE POLYNOMIAL EXTRAPOLATED TO THE NODE. The Gauss
            % nodes are strictly interior, 0 < c_i < 1, so a(t_(n+1)) is not
            % one of the stages and the file evaluates it. Extrapolating
            % instead would be order s where the state is order 2s, and
            % nothing else in this class would notice: it is the third
            % output the toolbox promises in every solution.
            sol = tIrkGauss.kepler([0 600], 4, 60);
            for k = 1:numel(sol.T)
                want = -tIrkGauss.Mu * sol.R(k, :).' / ...
                    norm(sol.R(k, :)) ^ 3;
                tc.verifyEqual(sol.A(k, :).', want, 'RelTol', 1e-14, ...
                    sprintf('acceleration at node %d', k));
            end
        end

        function tTheReportNamesTheMethodThatRan(tc)
            % [UNIT] R3 again, on the one line of gjToolbox.Solution.report
            % that could be wrong without any number being wrong. Three
            % integrators return this type; before this round the else
            % branch called every non-summed run a Stormer-Cowell solution,
            % which for a collocation arc is simply false.
            sol = tIrkGauss.kepler([0 600], 3, 60);
            txt = sol.report();
            tc.verifyTrue(contains(txt, "collocation"), ...
                'the header names the formulation');
            tc.verifyTrue(contains(txt, "SYMPLECTIC"), ...
                'and says what it is for');
            tc.verifyFalse(contains(txt, "Stormer-Cowell"), ...
                'and does not borrow the other harness''s name');
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'property'})

        function tTheOrderOfConvergenceIsTwiceTheStages(tc)
            % [PROPERTY] 2s, and the roundoff floor is AVOIDED rather than
            % averaged in. D-97 measured rates 3.98/4.00/4.00 at s = 2 and
            % 5.99/6.00/6.00 at s = 3; at s = 4 the fourth halving reaches
            % 2.78e-16 and its rate reads 4.02, floor-limited and not a
            % defect, so this sweep stops at s = 3.
            r0 = [1; 0.3; -0.2];
            v0 = [0; 0.5; 0.1];
            tEnd = 2;
            for s = 2:3
                errs = zeros(1, 4);
                for j = 1:4
                    h = tEnd / (8 * 2 ^ j);
                    sol = tIrkGauss.oscillate([0 tEnd], r0, v0, s, h);
                    truth = gjToolbox.referenceTruthOscillator( ...
                        tIrkGauss.Omega, r0, v0, tEnd);
                    errs(j) = norm(sol.R(end, :).' - truth);
                end
                rates = log2(errs(1:3) ./ errs(2:4));
                tc.verifyEqual(rates(end), 2 * s, 'AbsTol', 0.25, ...
                    sprintf('s = %d, rates %s', s, mat2str(rates, 3)));
            end
        end

        function tTheOneStepMapIsSymplectic(tc)
            % [PROPERTY] THE REASON THIS INTEGRATOR EXISTS. Phi is exact
            % here, not differenced: the one-step map of a Runge-Kutta
            % method on a LINEAR problem is its own Jacobian, so stepping 2n
            % unit initial conditions assembles it with no cancellation to
            % lose. The mirror measured max|Phi'*J*Phi - J| between 2.7e-18
            % and 1.1e-16 over s = 2..8 and two step sizes; measured on Tier
            % A over the grid below it is 0 to 2.220e-16, so the band is
            % 1e-15 rather than the 1e-14 that stood while this arithmetic
            % was unmeasured (decision D-202).
            %
            % AND THIS TEST CANNOT SEE D-202's CORRECTION, which is why the
            % two-body one exists. The oscillator's Jacobian is the constant
            % -diag(omega.^2), so every stage Jacobian equals the node's and
            % a Phi built from either is the same Phi. A design carrying
            % nine per cent error on a real force model would pass here.
            n = 3;
            J = [zeros(n), eye(n); -eye(n), zeros(n)];
            for s = [2 4 6 8]
                for h = [0.1 0.5]
                    Phi = tIrkGauss.oneStepMap(s, h, n);
                    defect = max(abs(Phi.' * J * Phi - J), [], 'all');
                    tc.verifyLessThan(defect, 1e-15, sprintf( ...
                        'symplectic defect %.3e at s = %d, h = %g', ...
                        defect, s, h));
                    tc.verifyEqual(det(Phi), 1, 'AbsTol', 1e-15, ...
                        sprintf('det(Phi), s = %d, h = %g', s, h));
                end
            end
        end

        function tTheSecularEnergySlopeIsBelowTheSummedKernels(tc)
            % [PROPERTY] THE INDEPENDENT CONFIRMATION L8.3 IS FOR, and the
            % claim is a RATIO because that is what the measurement
            % supports. D-97: over one day at h = 60 the fitted slope of the
            % relative energy error is 4.40e-20 /s for s = 3 against the
            % order-8 summed kernel's 4.37e-19, a factor of 9.9, and the
            % excursions are 4.37e-15 against 2.20e-14.
            %
            % THE RATIO ITSELF MOVES WITH ARC LENGTH - 5.5 over half a day,
            % 9.9 over one - which is the same caveat seen from the other
            % side: a slope of 4e-20 fitted through an oscillation of
            % amplitude 4e-15 carries the fit's own bias. Hence 3x.
            %
            % IT IS NOT ASSERTED AS ZERO, and a first reading of the same
            % data said it was. Four samples of a bounded oscillation of
            % amplitude 4e-15 cannot distinguish a slope that small from the
            % fit's own bias; the fit over every node can only bound the
            % ratio. The idiom is tGjPropagate.tFiveDayEnergyDrift's.
            span = [0 86400];
            h = 60;
            irk = tIrkGauss.kepler(span, 3, h);
            gj = gjToolbox.propagate( ...
                gjToolbox.referenceTwoBody(tIrkGauss.Mu), span, ...
                tIrkGauss.R0, tIrkGauss.velocity(), ...
                gjToolbox.Options(Order = 8, Step = h));
            [sIrk, mIrk] = tIrkGauss.energyDrift(irk);
            [sGj, mGj] = tIrkGauss.energyDrift(gj);
            tc.verifyGreaterThan(sGj, 3 * sIrk, sprintf( ...
                'slopes: summed %.3e /s, collocation %.3e /s', sGj, sIrk));
            tc.verifyLessThan(mIrk, 1e-13, sprintf( ...
                'collocation excursion %.3e, summed %.3e', mIrk, mGj));
        end

        function tTheDenseOutputClosesOnBothEndsOfTheStep(tc)
            % [PROPERTY] Two ways of asking for the same two states.
            %
            % At sigma = 0 the agreement is EXACT and by construction, not
            % by cancellation: every interpB and interpA row has a zero
            % constant term, so the sums multiply zero and what is left is
            % r_n and v_n themselves.
            %
            % At sigma = 1 it is roundoff, and the identity behind it is the
            % SYMPLECTICITY condition of the tableau. The step advances r by
            % h*sum_i b_i V_i and the polynomial by
            % h*v_n + h^2*sum_j interpA_j(1) a_j, and those agree only
            % because sum_i b_i A(i,j) = b_j (1 - c_j), which follows from
            % b_i A(i,j) + b_j A(j,i) = b_i b_j. A transposed row of A would
            % break this and nothing else in this class would notice.
            h = 60;
            for s = [2 3 6]
                [sol, dense] = tIrkGauss.kepler([0 h], s, h);
                [r0, v0] = deal(sol.R(1, :).', sol.V(1, :).');
                [r, v] = dense(0);
                tc.verifyEqual(r.', r0, sprintf('r(0), s = %d', s));
                tc.verifyEqual(v.', v0, sprintf('v(0), s = %d', s));
                [r, v] = dense(h);
                % RELATIVE, because the position is 6.9e6 m: an absolute
                % band here would be a band on the orbit radius.
                tc.verifyEqual(r.', sol.R(end, :).', 'RelTol', 1e-14, ...
                    sprintf('r(1) against the step, s = %d', s));
                tc.verifyEqual(v.', sol.V(end, :).', 'RelTol', 1e-14, ...
                    sprintf('v(1) against the step, s = %d', s));
            end
        end

        function tTheDenseOutputIsTwoOrdersShortOfTheNodes(tc)
            % [PROPERTY] s, s+1, s+2 in (a, v, r) - NOT 2s. The
            % acceleration polynomial interpolates s stage values, so it is
            % O(h^s) between the nodes and its two integrals pick up one
            % order each; superconvergence is a property of the Gauss NODES,
            % not of the polynomial through them. The help says so, and this
            % is what says the help is right.
            %
            % THE PHASE IS NOT DECORATION. Started at a crest the same sweep
            % reads one order high at s = 3, because the leading
            % interpolation term carries a^(s) and every odd derivative of a
            % cosine vanishes there. The fixture, not the method.
            phase = 0.7;
            sigma = 0.37;
            w = tIrkGauss.Omega;
            [r0, v0] = gjToolbox.referenceTruthOscillator(w, ...
                [1; 0.3; -0.2], [0; 0.5; 0.1], phase);
            for s = 2:4
                errs = zeros(3, 4);
                for j = 1:4
                    h = 0.8 / 2 ^ j;
                    [~, dense] = tIrkGauss.oscillate([0 h], r0, v0, s, h);
                    [r, v, a] = dense(sigma * h);
                    [tr, tv, ta] = gjToolbox.referenceTruthOscillator(w, ...
                        r0, v0, sigma * h);
                    errs(:, j) = [norm(a.' - ta); norm(v.' - tv); ...
                        norm(r.' - tr)];
                end
                for c = 1:3
                    rates = log2(errs(c, 1:3) ./ errs(c, 2:4));
                    % 0.35 OF AN ORDER, because the sweep starts at h = 0.4
                    % where the asymptotic term is not yet alone and the
                    % rates approach the integer from below (1.90, 1.95,
                    % 1.98). It is the mirror's own band.
                    tc.verifyEqual(rates(end), s + c - 1, 'AbsTol', 0.35, ...
                        sprintf('s = %d, component %d, rates %s', s, c, ...
                            mat2str(rates, 3)));
                end
            end
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tThePhiBlocksAreWhereTheLayoutSaysTheyAre(tc)
            % [CONTRACT] THE LAYOUT, PINNED WITHOUT A SECOND INTEGRATOR.
            %   Over one step Phi is I + h J + O(h^2) by definition, with
            %   J = [0 I; Gr Gv], so each block is identifiable from the
            %   model's own gradient and nothing else. Measured at h = 60 s:
            %   |Phi_rr - I| = 4.4e-3, |Phi_rv - hI|/h = 1.5e-3,
            %   |Phi_vv - I| = 4.4e-3, |Phi_vr| = 1.5e-4. Bands 0.02 and
            %   1e-3, margins of about 4.5 and 7.
            %
            %   IT EXISTS BECAUSE SYMPLECTICITY CANNOT SEE THE LAYOUT.
            %   Swapping Phi's position and velocity ROW blocks returns
            %   P*Phi*P through stm(), since stm divides by Phi(t1) = P as
            %   well - and P J P = -J, so the conjugation maps J to -J
            %   twice and cancels. P*Phi*P is symplectic whenever Phi is,
            %   and the defect test stays silent. Without this test the
            %   claim would rest entirely on agreeing with
            %   gjToolbox.propagate (decision D-203).
            h = 60;
            sol = tIrkGauss.keplerStm(h, 4);
            Phi = sol.stm(0, h);
            dyn = gjToolbox.Dynamics( ...
                gjToolbox.referenceTwoBody(tIrkGauss.Mu));
            dyn = dyn.prepare(struct());
            [~, Gr] = dyn.accelAndGradient(0, tIrkGauss.R0, ...
                tIrkGauss.velocity());
            tc.verifyLessThan(max(abs(Phi(1:3, 1:3) - eye(3)), [], 'all'), ...
                0.02, 'd r(t) / d r0 is the identity to first order');
            tc.verifyLessThan(max(abs(Phi(1:3, 4:6) - h * eye(3)), ...
                [], 'all') / h, 0.02, 'd r(t) / d v0 is h * I');
            tc.verifyLessThan(max(abs(Phi(4:6, 4:6) - eye(3)), [], 'all'), ...
                0.02, 'd v(t) / d v0 is the identity to first order');
            tc.verifyLessThan(max(abs(Phi(4:6, 1:3) - h * Gr), [], 'all'), ...
                1e-3, 'd v(t) / d r0 is h * Gr');
        end

        function tOutputTimesComeFromTheCollocationPolynomial(tc)
            % [CONTRACT] The collocation form answers OutputTimes with the
            %   dense output its help promises (D-190), whatever the output
            %   selection keeps and whether or not a second output is asked
            %   for. Its help used to say OutputTimes was validated and then
            %   unused.
            tq = [1234.5, 300, 600];
            model = gjToolbox.referenceTwoBody(tIrkGauss.Mu);
            [~, dense] = gjToolbox.altIrkGauss(model, [0 3600], ...
                tIrkGauss.R0, tIrkGauss.velocity(), ...
                gjToolbox.Options(Step = 60), Stages = 4);
            [r, v, a] = dense(tq);
            sol = gjToolbox.altIrkGauss(model, [0 3600], tIrkGauss.R0, ...
                tIrkGauss.velocity(), gjToolbox.Options(Step = 60, ...
                OutputTimes = tq, OutputSelection = "final"), Stages = 4);
            tc.verifyEqual(sol.Output.T, tq(:), 'AbsTol', 0);
            tc.verifyEqual([sol.Output.R, sol.Output.V, sol.Output.A], ...
                [r, v, a], 'AbsTol', 0);
        end

        function tTheStageCountIsValidatedByTheOneAuthorityForIt(tc)
            % [CONTRACT] gjToolbox.irkStageRange owns the bound and
            % gjToolbox.irkTables raises for it, so this file asserts the
            % IDENTIFIER reaches the caller rather than restating [2, 8].
            [sMin, sMax] = gjToolbox.irkStageRange();
            id = 'gjToolbox:irk:stages';
            for bad = [sMin - 1, sMax + 1, 2.5, -3]
                tc.verifyError(@() tIrkGauss.kepler([0 600], bad, 60), ...
                    id, sprintf('stages = %g', bad));
            end
        end

        function tANumberInTheOptionsPositionIsRefused(tc)
            % [CONTRACT] The stage count is the name-value argument Stages
            %   (decision D-252), and the fifth argument is the options. A
            %   number there is refused, not read as a step size: a call
            %   written for a positional stage count would otherwise run
            %   with a 4 s step and the default six stages, silently.
            tc.verifyError(@() gjToolbox.altIrkGauss( ...
                gjToolbox.referenceTwoBody(tIrkGauss.Mu), [0 600], ...
                tIrkGauss.R0, tIrkGauss.velocity(), 4), ...
                'gjToolbox:altIrkGauss:arguments');
        end

        function tTheFifthArgumentMustBeAnOptions(tc)
            % [CONTRACT] Trailing name-value pairs for the option set are
            % gjToolbox.propagate's interface. Accepting them here would
            % mean two parsers to keep in step for a function whose callers
            % all build one option set for both integrators.
            src = gjToolbox.referenceTwoBody(tIrkGauss.Mu);
            r0 = tIrkGauss.R0;
            v0 = tIrkGauss.velocity();
            id = 'gjToolbox:altIrkGauss:options';
            tc.verifyError(@() gjToolbox.altIrkGauss(src, [0 600], r0, ...
                v0, "Step", Stages = 4), id);
            tc.verifyError(@() gjToolbox.altIrkGauss(src, [0 600], r0, ...
                v0, [60 60], Stages = 4), id);
        end

        function tItRefusesEveryFeatureItDoesNotImplement(tc)
            % [CONTRACT] R4, five times over. Each of these is accepted by
            % gjToolbox.Options or by a source and honoured by
            % gjToolbox.propagate, so silence here would mean integrating
            % something other than what was asked for - and a comparison
            % between two integrators that were not given the same problem
            % is worse than no comparison.
            src = gjToolbox.referenceTwoBody(tIrkGauss.Mu);
            r0 = tIrkGauss.R0;
            v0 = tIrkGauss.velocity();
            id = 'gjToolbox:altIrkGauss:unsupported';
            step = gjToolbox.Options(Step = 60);

            tc.verifyError(@() gjToolbox.altIrkGauss(src, [0 600], r0, ...
                v0, gjToolbox.Options(Step = 60, ...
                    Events = @(t, r, v) r(1)), Stages = 4), id, 'events');
            % "stm" IS SUPPORTED SINCE D-202; the parameter columns are
            % not, and for D-199 rule 6's reason - the time-windowed scheme
            % needs the window switching in gjToolbox.propagate's segment
            % walk. A test that still refused "stm" would be asserting the
            % absence of the feature this round added.
            for mode = ["params", "stm+params"]
                tc.verifyError(@() gjToolbox.altIrkGauss(src, [0 600], ...
                    r0, v0, gjToolbox.Options(Step = 60, ...
                        Variational = mode), Stages = 4), id, mode);
            end
            tc.verifyError(@() gjToolbox.altIrkGauss(src, [0 600], r0, ...
                v0, gjToolbox.Options(Step = 60, ...
                    Startup = "seeded"), Stages = 4), id, 'seeded startup');
            % AN "interpolate" BREAKPOINT, because a restart anywhere on
            % [0 600] at 60 s is now refused by the planner before this
            % integrator sees it - inside the startup's reach (D-299) or too
            % close to the end (D-281) - and what is asserted here is THIS
            % integrator's refusal of breakpoints of any kind.
            brk = gjToolbox.Dynamics(mockDynamicsSource( ...
                Breakpoints = 120, BreakpointKinds = "interpolate"), ...
                FiniteDifferenceFallback = false);
            tc.verifyError(@() gjToolbox.altIrkGauss(brk, [0 600], r0, ...
                v0, step, Stages = 4), id, 'breakpoint');
            encke = gjToolbox.modelEncke(src, tIrkGauss.Mu, R0 = r0, ...
                V0 = v0);
            tc.verifyError(@() gjToolbox.altIrkGauss(encke, [0 600], r0, ...
                v0, step, Stages = 4), id, 'encke');
            % THE NATIVE ENGINE, and in both worlds: where the kernel is
            % built the plan says "native" and collocation refuses it; where
            % it is not, the binding refuses at construction (D-137, D-139).
            if gjToolbox.nativeStepper("available")
                native = gjToolbox.Dynamics(nativeJ2Source(), ...
                    Binding = "native", FiniteDifferenceFallback = false);
                tc.verifyError(@() gjToolbox.altIrkGauss(native, [0 600], ...
                    r0, v0, step, Stages = 4), id, 'the native engine');
            else
                tc.verifyError(@() gjToolbox.Dynamics(nativeJ2Source(), ...
                    Binding = "native"), 'gjToolbox:native:notBuilt');
            end
        end

        function tAStateSizeMismatchIsRefused(tc)
            % [CONTRACT] The documented identifier, and its own, not
            % gjToolbox.propagate's: a message that named another function
            % would send the reader to the wrong file.
            tc.verifyError(@() gjToolbox.altIrkGauss( ...
                gjToolbox.referenceTwoBody(tIrkGauss.Mu), [0 600], ...
                [1; 2; 3], [1; 2], gjToolbox.Options(Step = 60), Stages = 4), ...
                'gjToolbox:altIrkGauss:state');
        end

        function tANewtonToleranceOutsideTheUnitIntervalIsRefused(tc)
            % [CONTRACT] R4 on opts.CorrectorTol, where this integrator
            % reads it (decision D-277). Inf or 1 accepted one Newton pass
            % as converged - 57.5 m off after one hour at s = 6, h = 60,
            % against 1.0e-08 m at the default - and 0, -1 and NaN ended in
            % gjToolbox:altIrkGauss:newton telling the caller to halve a
            % step that was not the problem. ORACLE: the documented domain,
            % a relative tolerance in (0, 1). A value gjToolbox.Options
            % itself refuses never reaches this integrator, and that case
            % is skipped: the check here is the integrator's own.
            for tol = [Inf, 1, 0, -1, NaN]
                try
                    opts = gjToolbox.Options(Step = 60, CorrectorTol = tol);
                catch
                    continue
                end
                tc.verifyError(@() tIrkGauss.kepler([0 600], 6, 60, opts), ...
                    'gjToolbox:altIrkGauss:correctorTol', ...
                    sprintf('CorrectorTol = %g', tol));
            end
        end

        function tNewtonNonConvergenceErrorsRatherThanReturning(tc)
            % [CONTRACT] R4: an unconverged stage returned quietly would be
            % a plausible-looking trajectory that solves nothing the caller
            % asked for.
            %
            % A LINEAR PROBLEM CANNOT TRIGGER THIS, and that is worth
            % knowing: for the oscillator the stage system is linear, so the
            % frozen Jacobian is exact and Newton converges in one pass at
            % any step. The trigger has to be nonlinear. D-97 measured the
            % boundary on two-body: s = 3 raises from h = 0.2 of an orbital
            % period and converges at 0.05.
            period = 2 * pi * sqrt(tIrkGauss.A ^ 3 / tIrkGauss.Mu);
            % ONE STEP PER ARC, SPAN EQUAL TO THE STEP. 0.05*period is not a
            % submultiple of the period in floating point, so an arc of a
            % whole period at that step is INCOMMENSURATE and would be
            % refused by gjToolbox.Grid before Newton was ever reached - a
            % green test for the wrong reason.
            big = 0.5 * period;
            tc.verifyError(@() tIrkGauss.kepler([0 big], 3, big), ...
                'gjToolbox:altIrkGauss:newton');
            % AND IT CONVERGES BELOW THE BOUNDARY, or the line above proves
            % only that something threw.
            small = 0.05 * period;
            sol = tIrkGauss.kepler([0 small], 3, small);
            tc.verifyTrue(all(isfinite(sol.R(:))));
        end

        function tASingularIterationMatrixIsRefusedNotSolved(tc)
            % [CONTRACT] R4 on the one line MATLAB would otherwise answer
            % with a warning and Inf in every stage. A rank-deficient
            % I - h (A kron J) is reachable in two ways: the step reaching
            % this method's stability boundary, which needs sixteen digits
            % of coincidence to hit exactly, and A GRADIENT THAT IS NOT
            % FINITE, which gjToolbox.Dynamics does NOT check for - it
            % validates the gradient's VALUES against central differences,
            % and a caller with an expensive model turns even that off.
            %
            % So this injects the second, which is a real hole and not a
            % contrivance: the acceleration stays finite, nothing before the
            % factorisation has anything to object to, and without the guard
            % the run would return a full arc of Inf.
            src = gjToolbox.FunctionHandleSource( ...
                @(t, R, V) -tIrkGauss.Mu .* R ./ vecnorm(R) .^ 3, ...
                StateSize = 3, Vectorized = "on", ...
                Gradient = @(t, r, v) tIrkGauss.brokenGradient(numel(r)));
            dyn = gjToolbox.Dynamics(src, ValidateGradient = false);
            tc.verifyError(@() gjToolbox.altIrkGauss(dyn, [0 600], ...
                tIrkGauss.R0, tIrkGauss.velocity(), ...
                gjToolbox.Options(Step = 60), Stages = 4), ...
                'gjToolbox:altIrkGauss:iterationMatrix');
        end

        function tTheOptionsWithNoCounterpartChangeNothing(tc)
            % [CONTRACT] THE MECHANICAL PROOF OF A HELP CLAIM. The help says
            % Order, CorrectorIters, MaxCorrectorIters, SmoothnessMonitor
            % and EstimateError are NOT READ - deliberately, so that one
            % gjToolbox.Options can be handed to both integrators in a
            % comparison. A warning would be noise on every default call; a
            % bitwise comparison is evidence.
            src = gjToolbox.referenceTwoBody(tIrkGauss.Mu);
            r0 = tIrkGauss.R0;
            v0 = tIrkGauss.velocity();
            a = gjToolbox.altIrkGauss(src, [0 600], r0, v0, ...
                gjToolbox.Options(Step = 60, Order = 8, ...
                    CorrectorIters = 1, MaxCorrectorIters = 4, ...
                    SmoothnessMonitor = true, EstimateError = true), Stages = 4);
            b = gjToolbox.altIrkGauss(src, [0 600], r0, v0, ...
                gjToolbox.Options(Step = 60, Order = 14, ...
                    CorrectorIters = 3, MaxCorrectorIters = 9, ...
                    SmoothnessMonitor = false, EstimateError = false), Stages = 4);
            tc.verifyEqual(a.R, b.R, 'position, bitwise');
            tc.verifyEqual(a.V, b.V, 'velocity, bitwise');
            tc.verifyEqual(a.A, b.A, 'acceleration, bitwise');
            tc.verifyEqual(a.Coefficients.Order, b.Coefficients.Order);
        end

        function tTheDiagnosticsSayUnmeasuredRatherThanZero(tc)
            % [CONTRACT] R3 and R4 together. There is no embedded error
            % estimate for Gauss-Legendre collocation - no lower-order
            % formula shares its stages, which is why RADAU5 is built on
            % Radau IIA - and gjToolbox.internal.coreSmoothness reads a multistep
            % acceleration WINDOW that does not exist here. NaN says not
            % measured; zero would be a claim, and a plausible number where
            % an error belonged is the worst outcome of all.
            sol = tIrkGauss.kepler([0 600], 4, 60, ...
                gjToolbox.Options(Step = 60, EstimateError = true, ...
                    SmoothnessMonitor = true));
            d = sol.Diagnostics;
            tc.verifyTrue(isnan(d.LteMax), 'LteMax');
            tc.verifyTrue(isnan(d.LteMean), 'LteMean');
            tc.verifyTrue(isnan(d.DiscontinuitiesFlagged), 'smoothness');
            tc.verifyEqual(d.Rectifications, 0);
            % ONE, AS EVERY SELF-STARTING INTEGRATOR REPORTS IT (decision
            % D-319): the count is the nodes the run holds before its
            % first step, and collocation holds the initial node.
            tc.verifyEqual(d.StartupNodes, 1, ...
                'collocation is self-starting: the initial node only');
        end

        function tTheCostIsOneNodeEvaluationAndWholeStageSweeps(tc)
            % [CONTRACT] The shape of 1 + (k+1)s, asserted where it is
            % exact and banded where it is a measurement this tier cannot
            % make. EXACT: one node evaluation per node, N+1 of them, each
            % serving as the reported acceleration, the next guess and the
            % next Jacobian; and the stage evaluations come in whole sweeps
            % of s. BANDED: k itself, which the mirror measured at 4 on this
            % arc - 11, 16 and 31 evaluations per step at s = 2, 3 and 6.
            s = 4;
            h = 60;
            span = [0 3600];
            N = 60;
            sol = tIrkGauss.kepler(span, s, h);
            by = sol.Diagnostics.ForceEvals.byPhase;
            tc.verifyEqual(by.predictor, N + 1, ...
                'one node evaluation per node, and no more');
            tc.verifyEqual(mod(by.corrector, N * s), 0, ...
                'the stage evaluations are whole sweeps of s');
            k = by.corrector / (N * s) - 1;
            tc.verifyGreaterThanOrEqual(k, 2, sprintf('k = %g', k));
            tc.verifyLessThanOrEqual(k, 6, sprintf('k = %g', k));
            tc.verifyEqual(sol.Diagnostics.ForceEvals.total, ...
                by.predictor + by.corrector, ...
                'nothing is charged to a third phase');
            tc.verifyEqual(by.startup, 0, ...
                'and nothing at all to startup');
        end

        function tRestartRefusesACollocationSolution(tc)
            % [CONTRACT] THE SILENT FAILURE THE MARKER EXISTS TO STOP. A
            % seeded startup would rebuild sHalf and S from whatever it
            % found and continue with the SUMMED recursion - a convergent,
            % plausible arc continuing a run nobody made. What a
            % continuation of a collocation arc needs is the final state and
            % the stage count, which is to say a fresh call.
            sol = tIrkGauss.kepler([0 600], 4, 60);
            tc.verifyError(@() sol.restart( ...
                gjToolbox.Dynamics(gjToolbox.referenceTwoBody( ...
                    tIrkGauss.Mu)), [600 1200]), ...
                'gjToolbox:solution:formulation');
        end

        function tEvalRefusesAnOrderTheStencilCannotBeBuiltFor(tc)
            % [CONTRACT] gjToolbox.Solution.eval interpolates with the
            % GAUSS-JACKSON stencil on the node history, which is a
            % legitimate interpolant of any arc and only CONSTRUCTIBLE up to
            % gjToolbox.orderRange's ceiling. A collocation run reports 2s,
            % which reaches 16 at s = 8, and before this round that call
            % failed with a message about a bad order for a run whose order
            % is perfectly good.
            [~, orderMax] = gjToolbox.orderRange();
            good = tIrkGauss.kepler([0 3600], 4, 60);
            tc.verifyLessThanOrEqual(good.Coefficients.Order, orderMax);
            % 1234.5 s AND NOT 300: the Gauss-Jackson interpolant is
            % built on the M nodes UP TO the base node, so a query in the
            % first stencil-width of the arc exercises the edge clamp
            % instead of the refusal this test is about.
            r = good.eval(1234.5);
            tc.verifySize(r, [1 3], 'the supported case still evaluates');
            bad = tIrkGauss.kepler([0 3600], 8, 60);
            tc.verifyGreaterThan(bad.Coefficients.Order, orderMax);
            tc.verifyError(@() bad.eval(1234.5), ...
                'gjToolbox:solution:formulation');
        end

        function tTheDenseOutputRefusesATimeOutsideTheArc(tc)
            % [CONTRACT] The collocation polynomial of a step says nothing
            % beyond it. Extrapolating off the end is the one use of a dense
            % output that looks like interpolation and is not, so it is
            % refused by name rather than served.
            % THE IDENTIFIER NAMES THIS CONDITION ALONE (decision D-317):
            % :outsideArc, as altMcpi raises it, and not the :denseSpan
            % that once also meant "no dense output stored".
            [~, dense] = tIrkGauss.kepler([0 600], 4, 60);
            id = 'gjToolbox:altIrkGauss:outsideArc';
            tc.verifyError(@() dense(-1), id, 'before the arc');
            tc.verifyError(@() dense(601), id, 'after the arc');
            % AND BOTH ENDS ARE INSIDE, to the roundoff of a node: a
            % boundary that excluded its own endpoints would refuse the two
            % queries a caller is most likely to make.
            tc.verifyTrue(all(isfinite(dense(0))), 't = 0');
            tc.verifyTrue(all(isfinite(dense(600))), 't = 600');
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'precision'})

        function tTheTwoBodyMapIsSymplectic(tc)
            % [PRECISION] THE TEST D-96 DEFERRED, and the only one of the two
            % symplecticity tests that can see D-202's correction: on
            % two-body the stage Jacobians differ from the node's by up to
            % 9.2 per cent over one 60 s step, so a Phi solved once against
            % the node Jacobian - which is what D-96 sketched - would carry
            % that error and fail here.
            %
            % THE DEFECT IS NORMALISED, AND THAT IS THE POINT OF RULE R6.
            % |Phi' J Phi - J| is a difference of products of Phi's entries,
            % so its scale is |Phi|^2 - and Phi's position-velocity block
            % grows like the arc length. Measured over 600, 1200, 2400 and
            % 5400 s the ABSOLUTE defect grows 5.7e-14, 5.7e-13, 3.6e-12,
            % 1.1e-11 while the NORMALISED one is flat at 1.2e-19, 2.4e-19,
            % 8.7e-20, 4.0e-20. An absolute band would therefore be a claim
            % about how long the arc is, not about symplecticity. Measured
            % over s = 2..8 at 2400 s: 4.2e-23 to 1.7e-19, asserted at 1e-18.
            span = 2400;
            J = [zeros(3), eye(3); -eye(3), zeros(3)];
            for s = [2 4 6 8]
                sol = tIrkGauss.keplerStm(span, s);
                Phi = sol.stm(0, span);
                tc.verifyEqual(size(Phi), [6 6], sprintf('shape, s = %d', s));
                defect = max(abs(Phi.' * J * Phi - J), [], 'all') / ...
                    max(abs(Phi), [], 'all') ^ 2;
                tc.verifyLessThan(defect, 1e-18, sprintf( ...
                    'normalised symplectic defect %.3e at s = %d', ...
                    defect, s));
                tc.verifyEqual(det(Phi), 1, 'AbsTol', 1e-13, ...
                    sprintf('det(Phi), s = %d', s));
            end
        end

        function tPhiMatchesTheSummedKernels(tc)
            % [PRECISION] TWO KERNELS, ONE Phi, AND NOTHING SHARED BUT THE
            % PHYSICS. gjToolbox.propagate reaches Phi through the summed
            % recursion on the coefficient tables; this reaches it through
            % the exact linearisation of the collocation stage equations.
            % Measured 8.7e-12 relative over 2400 s at s = 4; asserted at
            % 1e-9. cond(Phi) is the same number to six digits, which is a
            % statement about the arc rather than about either method.
            span = 2400;
            opts = gjToolbox.Options(Step = 60, Variational = "stm");
            mine = tIrkGauss.keplerStm(span, 4);
            ref = gjToolbox.propagate( ...
                gjToolbox.referenceTwoBody(tIrkGauss.Mu), [0 span], ...
                tIrkGauss.R0, tIrkGauss.velocity(), opts);
            P1 = mine.stm(0, span);
            P2 = ref.stm(0, span);
            tc.verifyLessThan(max(abs(P1 - P2) ./ max(abs(P2), 1e-6), ...
                [], 'all'), 1e-9, 'Phi against the summed kernel');
            tc.verifyEqual(mine.Diagnostics.CondPhi.Final, ...
                ref.Diagnostics.CondPhi.Final, 'RelTol', 1e-6, ...
                'cond(Phi) agrees too');
        end

        function tOneDayIsAtTheArithmeticFloor(tc)
            % [PRECISION] THE STATE UPDATE IS AN ERROR-FREE SUM (decision
            % D-273). ORACLE: the exact two-body solution from the exact
            % double initial conditions, at one day, from Kepler's equation
            % in 60-digit decimal arithmetic and confirmed to every digit by
            % an independent order-40 Taylor integration in the same
            % arithmetic (tIrkGauss.dayTruth). MEASURED over the five runs
            % below (s = 4, 6, 8 at h = 60; s = 6 at h = 30, 120): 2.0e-07,
            % 6.1e-07, 1.0e-07, 1.3e-07, 8.5e-08 m, median 1.3e-07; with
            % the update rounded once per step 2.3e-06, 2.0e-06, 1.0e-06,
            % 2.4e-06, 6.9e-07 m, median 2.0e-06. Every one of these is
            % ROUNDOFF - the order-12 truncation at h = 60 is 2^12 below
            % the h = 120 figure - and its realisation changes with the
            % step, so a single run is a draw and the assertion is on the
            % MEDIAN: 5e-07, 3.8x the measured median and 4x below the
            % uncompensated one.
            cases = [4 60; 6 60; 8 60; 6 30; 6 120];
            truth = tIrkGauss.dayTruth();
            err = zeros(1, size(cases, 1));
            for k = 1:size(cases, 1)
                sol = tIrkGauss.kepler([0 86400], cases(k, 1), cases(k, 2));
                r = sol.R(end, :);
                err(k) = norm([(r(1) - truth(1)) - truth(2), ...
                    (r(2) - truth(3)) - truth(4), r(3)]);
            end
            tc.verifyLessThan(median(err), 5e-7, sprintf( ...
                'one-day errors %s m', mat2str(err, 3)));
        end

        function tItAgreesWithTheSummedKernelFromFourStages(tc)
            % [PRECISION] AND THE RESIDUAL PAST s = 4 IS THE SUMMED
            % KERNEL'S OWN ERROR, not a disagreement. D-97, one day at
            % h = 60 against GJ-8: relative difference 3.58e-05 at s = 2,
            % 1.60e-09 at s = 3, then a PLATEAU at 2.6e-12 from s = 4 - GJ-8's
            % own truncation error of 1.88e-05 m. Beyond s = 4 the two stop
            % converging toward each other and converge toward truth at
            % different rates, so the band is set by GJ-8's accuracy and the
            % test says which side the floor belongs to.
            span = [0 86400];
            h = 60;
            gj = gjToolbox.propagate( ...
                gjToolbox.referenceTwoBody(tIrkGauss.Mu), span, ...
                tIrkGauss.R0, tIrkGauss.velocity(), ...
                gjToolbox.Options(Order = 8, Step = h));
            ref = norm(gj.R(end, :));
            for s = [4 6]
                sol = tIrkGauss.kepler(span, s, h);
                rel = norm(sol.R(end, :) - gj.R(end, :)) / ref;
                tc.verifyLessThan(rel, 1e-11, sprintf( ...
                    's = %d: relative difference %.3e', s, rel));
            end
            % AND THE LOW-ORDER DISAGREEMENT IS REAL, which is what says the
            % band above measures agreement rather than a coincidence of
            % scale.
            two = tIrkGauss.kepler(span, 2, h);
            relTwo = norm(two.R(end, :) - gj.R(end, :)) / ref;
            tc.verifyGreaterThan(relTwo, 1e-7, sprintf( ...
                's = 2: relative difference %.3e', relTwo));
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'cost'})
        % D-328: deterministic cost laws, out of the Full-only tier.
        function tItCostsTheDocumentedMultipleOfTheSummedKernel(tc)
            % [COST] IN FORCE EVALUATIONS, NOT SECONDS, because this ratio
            % is deterministic and a wall-clock one on a shared runner is
            % not - and force evaluations are the currency a precise-orbit
            % user pays in anyway. D-97 measured 31 per step at s = 6
            % against the summed kernel's 2, so 15.5x, where the component
            % prompt predicted 6-12x.
            %
            % AND IT IS A PER-STEP RATIO, WHICH THE FIRST VERSION OF THIS
            % TEST GOT WRONG. Dividing arc TOTALS read 9.40 and failed its
            % own band, and the failing number was the diagnosis:
            % 9.398989898989900 is exactly 1861 / 198, and 1861 is
            % 1 + 60 * 31 - the integrator's cost to the evaluation. What
            % diluted it was the DENOMINATOR. The summed kernel's arc total
            % carries its startup, 78 evaluations on top of 120 of stepping
            % over 60 steps, which is 39% of overhead on an hour-long arc
            % and nothing on a five-day one. So the comparison is made per
            % STEPPING evaluation on both sides, which is the quantity the
            % help quotes and the only one that does not depend on how long
            % the arc happens to be. Decision D-99.
            span = [0 3600];
            h = 60;
            irk = tIrkGauss.kepler(span, 6, h);
            gj = gjToolbox.propagate( ...
                gjToolbox.referenceTwoBody(tIrkGauss.Mu), span, ...
                tIrkGauss.R0, tIrkGauss.velocity(), ...
                gjToolbox.Options(Order = 8, Step = h));

            % AND THE TWO KERNELS DO NOT TAKE THE SAME NUMBER OF STEPS OVER
            % THE SAME GRID, which is what a second attempt at this test got
            % wrong. A centred order-8 startup delivers nodes 0 to 4 of the
            % arc, so the summed kernel STEPS 56 times across a 60-interval
            % grid - its 112 stepping evaluations read 1.867 per interval and
            % exactly 2 per step. Collocation is self-starting and steps all
            % 60. Dividing both by the grid's N compares a per-step cost
            % against a per-interval one. Decision D-101.
            %
            % SO EACH SIDE'S STEP COUNT COMES FROM THE PHASE COUNTER IT
            % ALREADY REPORTS, and no node bookkeeping is assumed: PECE
            % charges exactly one PREDICTOR evaluation per step, and this
            % integrator exactly one node evaluation per node, which is one
            % per step plus node zero.
            irkBy = irk.Diagnostics.ForceEvals.byPhase;
            by = gj.Diagnostics.ForceEvals.byPhase;
            irkPerStep = (irk.Diagnostics.ForceEvals.total - 1) / ...
                (irkBy.predictor - 1);
            gjPerStep = (by.predictor + by.corrector) / by.predictor;
            % EXACTLY 2, and structurally so: one corrector evaluation for
            % each predictor one IS what PECE means. If this ever moves, the
            % ratio below is measuring the wrong thing and not a regression.
            tc.verifyEqual(gjPerStep, 2, ...
                'PECE is one corrector for each predictor');
            ratio = irkPerStep / gjPerStep;
            % 15.5 IS k = 4. The band admits k = 3 and k = 5 - 12.5 and
            % 18.5 - because the Newton count is a measurement and not a
            % constant of the method; it excludes both the arc-total
            % confusion above and a Newton that has stopped contracting.
            % THE FORMAT IS BRACKETED, because MATLAB has no juxtaposition
            % concatenation: two character literals joined only by a line
            % continuation are a syntax error, and a syntax error in a test
            % file means the whole CLASS does not load. The runner says so
            % in as many words - "NOTHING IN THIS FILE RAN" - which is why
            % "every discovered class loaded" is one of the gate conditions
            % and not an afterthought.
            tc.verifyEqual(ratio, 15.5, 'AbsTol', 3.5, sprintf( ...
                ['%.2f per-step evaluations against the summed ' ...
                 'kernel''s 2 (collocation %.1f, summed %.1f)'], ...
                ratio, irkPerStep, gjPerStep));
        end
    end

    % =====================================================================
    methods (Static)

        function v = velocity()
            %VELOCITY The circular velocity at R0.
            v = [0; sqrt(tIrkGauss.Mu / tIrkGauss.A); 0];
        end

        function hilo = dayTruth()
            %DAYTRUTH The two-body position at t = 86400 s, as hi + lo.
            %   From r0 = [A; 0; 0] and v0 = tIrkGauss.velocity(), both
            %   EXACT doubles, mu = tIrkGauss.Mu: [x_hi, x_lo, y_hi, y_lo]
            %   in metres, z = 0. Solved by Kepler's equation in 60-digit
            %   decimal arithmetic and confirmed to the last printed digit
            %   by an order-40 Taylor-series integration in the same
            %   arithmetic, so the oracle carries no error at 1e-12 m
            %   (decision D-273).
            hilo = [1296465.9301312263, -7.316372928338357e-11, ...
                6754706.514128425, -1.0619329153884923e-11];
        end

        function sol = keplerStm(span, stages)
            %KEPLERSTM One collocation arc CARRYING THE TRANSITION MATRIX.
            %   h = 60 s, the step every other two-body test here uses, so
            %   the Phi measurements sit on the same grid as the trajectory
            %   ones and a difference between them is about the columns.
            sol = gjToolbox.altIrkGauss( ...
                gjToolbox.referenceTwoBody(tIrkGauss.Mu), [0 span], ...
                tIrkGauss.R0, tIrkGauss.velocity(), ...
                gjToolbox.Options(Step = 60, Variational = "stm"), Stages = stages);
        end

        function [sol, dense] = kepler(span, stages, h, opts)
            %KEPLER One collocation arc of the point-mass problem.
            arguments
                span (1, 2) double
                stages
                h (1, 1) double
                opts = gjToolbox.Options(Step = h)
            end
            [sol, dense] = gjToolbox.altIrkGauss( ...
                gjToolbox.referenceTwoBody(tIrkGauss.Mu), span, ...
                tIrkGauss.R0, tIrkGauss.velocity(), opts, Stages = stages);
        end

        function [sol, dense] = oscillate(span, r0, v0, stages, h)
            %OSCILLATE One arc of the exactly solvable oscillator.
            %   ITS GRADIENT IS ANALYTIC, which matters twice: the iteration
            %   matrix is then the true Jacobian, and no
            %   gjToolbox:dynamics:fdGradient warning leaks into a run whose
            %   gate counts warning identifiers.
            [sol, dense] = gjToolbox.altIrkGauss( ...
                gjToolbox.referenceOscillator(tIrkGauss.Omega), span, ...
                r0, v0, gjToolbox.Options(Step = h), Stages = stages);
        end

        function Phi = oneStepMap(stages, h, n)
            %ONESTEPMAP Phi for the oscillator, EXACTLY, by linearity.
            %   The one-step map of a Runge-Kutta method on a linear problem
            %   is itself linear, so its Jacobian IS the map: 2n unit
            %   initial conditions assemble Phi with no differencing.
            Phi = zeros(2 * n);
            for j = 1:2 * n
                e = zeros(2 * n, 1);
                e(j) = 1;
                sol = tIrkGauss.oscillate([0 h], e(1:n), ...
                    e(n + 1:end), stages, h);
                Phi(:, j) = [sol.R(end, :).'; sol.V(end, :).'];
            end
        end

        function [slope, excursion] = energyDrift(sol)
            %ENERGYDRIFT Fitted slope per second and worst excursion.
            %   THE SAME IDIOM tGjPropagate.tFiveDayEnergyDrift USES, and
            %   for the same reason: two samples of an oscillating quantity
            %   measure its phase, not its trend.
            e = zeros(numel(sol.T), 1);
            for k = 1:numel(sol.T)
                e(k) = tIrkGauss.energy(sol.R(k, :).', sol.V(k, :).');
            end
            % THE FIT IS ON THE SIGNED ERROR AND THE EXCURSION ON ITS
            % MAGNITUDE. Fitting a line through a rectified quantity would
            % measure the folding, not the trend: an error that oscillates
            % about zero has no slope once its sign is thrown away.
            rel = (e - e(1)) / abs(e(1));
            p = polyfit(sol.T(:), rel, 1);
            slope = abs(p(1));
            excursion = max(abs(rel));
        end

        function [Gr, Gv] = brokenGradient(n)
            %BROKENGRADIENT A gradient that is not finite, for the guard.
            %   INF AND NOT NAN, so that the guard's isfinite test is what
            %   catches it rather than a NaN propagating from somewhere
            %   else: a NaN would also make every comparison in the
            %   convergence test false and could reach the Newton refusal
            %   by a different road.
            Gr = Inf(n);
            Gv = zeros(n);
        end

        function e = energy(r, v)
            %ENERGY Specific orbital energy, m^2/s^2.
            e = 0.5 * (v.' * v) - tIrkGauss.Mu / norm(r);
        end
    end
end
