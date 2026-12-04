classdef tStormerCowell < matlab.unittest.TestCase
%TSTORMERCOWELL Tests for the non-summed ordinate form and the claim it settles.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    an identity that must hold for all inputs in a set
%     [CONTRACT]    the documented interface: shapes, identifiers, gate rules
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [SPEED]       cost, in force evaluations first and seconds second
%     [REGRESSION]  frozen fixture comparison
%
%   WHAT THIS FILE IS FOR. gjToolbox.altStormerCowell is not a propagator
%   anybody should run, so the usual question - is it accurate - is not the
%   question. The questions are: does it step the ordinate recursion
%   CORRECTLY, so that the comparison against the summed kernel is a
%   comparison of formulations and not of two bugs; and does it reproduce
%   the penalty this toolbox was redesigned to remove.
%
%   AND ONE PROMPT CLAIM IS CORRECTED HERE, MEASURED. The component
%   specification asks for a t^2 along-track growth in the ordinate form as
%   the discriminating property. It grows as t^2 - fitted exponent 2.00 -
%   AND SO DOES THE SUMMED FORM, at 2.00. The exponent is Kepler's
%   along-track amplification of any per-step error and says nothing about
%   the formulation. What separates them is the CONSTANT, a factor of about
%   980 in position and 1100 in energy. Decision D-88.
%
%   SYNTAX
%     results = runtests('tStormerCowell')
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
%     Every comparison between the two formulations is made ON THE SAME
%     GRID, AT THE SAME ORDER, FROM THE SAME STARTUP and at the same cost in
%     force evaluations, because that is the only arrangement in which a
%     difference can be attributed to the recursion. The numbers quoted in
%     the comments were measured on the Python mirror before MATLAB ran any
%     of it (tier B), and the bands are set from those measurements rather
%     than from the component prompt - twice now the prompt's stated
%     tolerance has been wrong (decisions D-72, D-86, D-88).
%
%   EXAMPLE
%     runtests('tStormerCowell', 'Tag', 'property')
%
%   See also GJTOOLBOX.ALTSTORMERCOWELL, GJTOOLBOX.PROPAGATE,
%   GJTOOLBOX.SOLUTION.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-12 09:40 UTC by Claude (Anthropic).

    properties (Constant)
        Mu = 3.986004418e14;
        A = 6.878e6;
        R0 = [6.878e6; 0; 0];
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

        function tABackwardArcWorksEndToEnd(tc)
            % [UNIT] A negative step, through the ordinate recursion.
            % The rows are the same rows; what this asks is whether the
            % ring buffer and the node arithmetic survive a sign change,
            % which is a thing only running it can say.
            opts = gjToolbox.Options(Order = 8, Step = -60);
            sol = gjToolbox.altStormerCowell(gjToolbox.referenceTwoBody(), ...
                [0 -3600], tStormerCowell.R0, tStormerCowell.velocity(), ...
                opts);
            truth = gjToolbox.referenceKepler(tStormerCowell.R0, ...
                tStormerCowell.velocity(), -3600, tStormerCowell.Mu);
            % 1e-9 relative on a 6.878e6 m radius is 7e-3 m. The ordinate
            % form's truncation error over one hour at order 8 and h = 60
            % is 8.0e-05 m measured over a whole orbit in the mirror, so
            % this band is two decades clear of it: the claim is about the
            % SIGN working end to end, not about the last digit.
            tc.verifyEqual(sol.R(end, :).', truth, 'RelTol', 1e-9);
        end

        function tTheStepSizeShorthandIsTheSameAsAnOptionsObject(tc)
            % [UNIT] The fifth argument in both its accepted forms.
            src = gjToolbox.referenceTwoBody();
            v0 = tStormerCowell.velocity();
            a = gjToolbox.altStormerCowell(src, [0 600], ...
                tStormerCowell.R0, v0, 60);
            b = gjToolbox.altStormerCowell(src, [0 600], ...
                tStormerCowell.R0, v0, gjToolbox.Options(Step = 60));
            tc.verifyEqual(a.R, b.R);
            tc.verifyEqual(a.V, b.V);
        end

        function tItReproducesV18sPublishedPenalty(tc)
            % [UNIT] THE SANITY CHECK ON THE PORT, against a number that
            % came from outside this repository. v1.8 published "~930x
            % worse position and ~1000x worse energy" on a 5-day, 74-orbit
            % Kepler arc at h = 60 s, order 8. The mirror, built on rows
            % derived from scratch that never saw v1.8, measures 984x and
            % 1112x. A factor of two either way is the band the component
            % prompt asks for and is what a port can be held to.
            [~, ~, ratioR, ratioE] = tStormerCowell.penalty(5 * 86400, ...
                8, 60);
            tc.verifyGreaterThan(ratioR, 465, ...
                sprintf('position ratio %.1f, expected about 980', ratioR));
            tc.verifyLessThan(ratioR, 1960, ...
                sprintf('position ratio %.1f, expected about 980', ratioR));
            tc.verifyGreaterThan(ratioE, 500, ...
                sprintf('energy ratio %.1f, expected about 1100', ratioE));
            tc.verifyLessThan(ratioE, 2200, ...
                sprintf('energy ratio %.1f, expected about 1100', ratioE));
        end

        function tTheLocalErrorEstimateIsNaNRatherThanPlausible(tc)
            % [UNIT] R4: refuse or report, never degrade. Milne's device
            % needs the error constants OF THE FORMULATION BEING STEPPED,
            % and gjToolbox.coeffTables ships the summed pair. Reusing them
            % against ordinate increments would report a local error for an
            % integrator that did not run - a number, plausible, and about
            % nothing. NaN is the honest answer and the help says so.
            sol = tStormerCowell.ordinate(600, 8, 60);
            tc.verifyTrue(isnan(sol.Diagnostics.LteMax));
            tc.verifyTrue(isnan(sol.Diagnostics.LteMean));
            % And it is NaN even when the caller asked for an estimate,
            % because the option cannot conjure the constants.
            asked = gjToolbox.altStormerCowell( ...
                gjToolbox.referenceTwoBody(), [0 600], tStormerCowell.R0, ...
                tStormerCowell.velocity(), ...
                gjToolbox.Options(Order = 8, Step = 60, ...
                    EstimateError = true));
            tc.verifyTrue(isnan(asked.Diagnostics.LteMax));
        end

        function tTheDiagnosticsCarryCondPhiAsNaN(tc)
            % [CONTRACT] Decision D-318. gjToolbox.Solution documents
            % Diagnostics.CondPhi as present for every integrator, NaN
            % without transition columns; this formulation refuses them.
            sol = tStormerCowell.ordinate(600, 8, 60);
            c = sol.Diagnostics.CondPhi;
            tc.verifyTrue(isnan(c.Final), 'Final');
            tc.verifyTrue(isnan(c.Max), 'Max');
            tc.verifySize(c.Closed, [1 0], 'no window ever closed');
        end

        function tTheReportNamesTheFormulationItActuallyRan(tc)
            % [UNIT] R3: diagnostic text is a claim, so it is read from the
            % run. Both integrators return gjToolbox.Solution, so a header
            % hard-coded to "Gauss-Jackson" would be the one line of that
            % file nothing measures.
            o = tStormerCowell.ordinate(600, 8, 60);
            u = tStormerCowell.summed(600, 8, 60);
            ord = o.report();
            summed = u.report();
            tc.verifySubstring(ord, "ORDINATE");
            tc.verifyFalse(contains(ord, "Gauss-Jackson"));
            tc.verifySubstring(summed, "doubly summed");
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'property'})

        function tTheTwoFormsConvergeToEachOtherAtTheMethodOrder(tc)
            % [PROPERTY] NOT "they agree to roundoff" - decision D-86.
            % The prompt asks for agreement to roundoff over a short arc.
            % The two share an ORDER and not an error constant, so over two
            % orbits at h = 60 they differ by 3.16e-04 m at order 8 -
            % truncation, a million times roundoff. What IS true is that
            % the difference falls at the method order, which validates the
            % shared stencil without asserting something false. Mirror
            % rates at h = 240, 120, 60, 30: 8.44, 8.93, 9.38, approaching
            % the 10 that order 8 predicts. The band is (7.5, 11).
            period = 2 * pi * sqrt(tStormerCowell.A ^ 3 / tStormerCowell.Mu);
            steps = [240 120 60 30];
            d = zeros(1, numel(steps));
            for k = 1:numel(steps)
                h = steps(k);
                n = round(2 * period / h);
                a = tStormerCowell.summed(n * h, 8, h);
                b = tStormerCowell.ordinate(n * h, 8, h);
                d(k) = norm(a.R(end, :) - b.R(end, :));
            end
            rates = log2(d(1:end - 1) ./ d(2:end));
            tc.verifyGreaterThan(rates, 7.5, sprintf('rates %s', ...
                mat2str(rates, 4)));
            tc.verifyLessThan(rates, 11, sprintf('rates %s', ...
                mat2str(rates, 4)));
        end

        function tTheOrdinateFormDriftsWhereTheSummedFormDoesNot(tc)
            % [PROPERTY] THE REASON THE FILE EXISTS. Half a day at h = 60,
            % order 8, against the exact Kepler solution. Mirror: 4.59e-03 m
            % for the ordinate form against 4.75e-06 m for the summed one,
            % a factor of 967, and relative energy 1.86e-11 against
            % 3.34e-15, a factor of 5569. The band is a factor of 100,
            % which is two decades below the smaller of the two and still
            % two decades above anything a difference in truncation
            % constants could produce.
            [~, ~, ratioR, ratioE] = tStormerCowell.penalty(43200, 8, 60);
            tc.verifyGreaterThan(ratioR, 100, ...
                sprintf('position ratio %.1f', ratioR));
            tc.verifyGreaterThan(ratioE, 100, ...
                sprintf('energy ratio %.1f', ratioE));
        end

        function tBothFormsGrowQuadraticallyAndTheConstantIsWhatDiffers(tc)
            % [PROPERTY] AND THIS IS WHERE THE PROMPT IS WRONG (D-88). It
            % asks for a t^2 along-track growth in the ordinate form as the
            % discriminating measurement. Measured on the mirror over
            % 0.5, 1, 2, 3, 4 and 5 days, the fitted exponent is 2.002 for
            % the ordinate form - and 1.995 for the summed one. The
            % exponent is Kepler's along-track amplification of ANY
            % per-step error; it is a property of the orbit, not of the
            % formulation. Asserting it of one form only would read as a
            % discriminator and discriminate nothing, so this test asserts
            % it of BOTH and puts the discrimination where it belongs, in
            % the ratio the previous test measures.
            T = 86400 * [0.5 1 2];
            eo = zeros(1, 3);
            es = zeros(1, 3);
            for k = 1:3
                [eo(k), es(k)] = tStormerCowell.errorsAt(T(k), 8, 60);
            end
            tc.verifyEqual(tStormerCowell.slope(T, eo), 2, 'AbsTol', 0.2, ...
                sprintf('ordinate exponent from %s', mat2str(eo, 4)));
            tc.verifyEqual(tStormerCowell.slope(T, es), 2, 'AbsTol', 0.2, ...
                sprintf('summed exponent from %s', mat2str(es, 4)));
        end

        function tIndependentStateColumnsDoNotInteract(tc)
            % [PROPERTY] VECTORISATION. Two non-interacting particles in
            % one 6-element state must reproduce two separate 3-element
            % runs. The recursion is a matrix product over the ACCELERATION
            % window, so a row that read the wrong slice would couple them;
            % two different orbits make such a coupling loud, at the orbit
            % scale rather than at roundoff.
            rA = tStormerCowell.R0;
            vA = tStormerCowell.velocity();
            rB = [0; 7.5e6; 0];
            vB = [-sqrt(tStormerCowell.Mu / 7.5e6); 0; 0];
            % STATESIZE IS PASSED, not probed. FunctionHandleSource
            % probes with a 3-by-1 and a six-element handle cannot answer
            % that probe - it would index past the end and the error would
            % read as a defect in the handle rather than as a missing
            % declaration.
            % FiniteDifferenceFallback = false ON EVERY GRADIENTLESS
            % FIXTURE in this file. A bare handle declares no analytic
            % gradient, so the default fallback substitutes central
            % differences and says so - a true warning, and one this test
            % has no use for, because nothing here asks for a partial.
            % Turning the fallback off is the answer rule R5 asks for:
            % omission made distinguishable from choice, at the source,
            % rather than a warning('off') muting a statement that is
            % correct wherever else it fires.
            two = gjToolbox.Dynamics(gjToolbox.FunctionHandleSource( ...
                @(t, R, V) [tStormerCowell.point(R(1:3, :)); ...
                            tStormerCowell.point(R(4:6, :))], ...
                StateSize = 6), FiniteDifferenceFallback = false);
            one = gjToolbox.Dynamics(@(t, R, V) tStormerCowell.point(R), ...
                FiniteDifferenceFallback = false);
            opts = gjToolbox.Options(Order = 8, Step = 60);
            both = gjToolbox.altStormerCowell(two, [0 3600], [rA; rB], ...
                [vA; vB], opts);
            solA = gjToolbox.altStormerCowell(one, [0 3600], rA, vA, opts);
            solB = gjToolbox.altStormerCowell(one, [0 3600], rB, vB, opts);
            % NOT BITWISE, AND THE REASON IS THE STARTUP AND NOT THE STEP.
            % gjToolbox.internal.coreStartup's convergence test is a single scalar
            % over the WHOLE state, so the six-element run and the two
            % three-element runs stop at residuals that differ in the last
            % bits. The stepping recursion itself is exactly separable.
            % 1e-13 relative on 7e6 m is 7e-7 m; a coupled row would be
            % wrong by kilometres.
            tc.verifyEqual(both.R(end, 1:3).', solA.R(end, :).', ...
                'RelTol', 1e-13);
            tc.verifyEqual(both.R(end, 4:6).', solB.R(end, :).', ...
                'RelTol', 1e-13);
        end

        function tTheRoundTripReturnsToWhereItStarted(tc)
            % [PROPERTY] METAMORPHIC. Integrate one orbit forward, then the
            % same orbit backward from the state that came out. The method
            % is not time-symmetric, so this is not an identity to roundoff
            % - it is an identity to twice the truncation error, which the
            % mirror measures at 8.0e-05 m one way over one orbit at order
            % 8 and h = 60. The band is 1e-03 m, six times that, and it
            % tests the pair of things no single-direction arc does: the
            % sign of the step and the seeding of the second startup.
            period = 2 * pi * sqrt(tStormerCowell.A ^ 3 / tStormerCowell.Mu);
            n = round(period / 60);
            T = n * 60;
            fwd = tStormerCowell.ordinate(T, 8, 60);
            back = gjToolbox.altStormerCowell( ...
                gjToolbox.referenceTwoBody(tStormerCowell.Mu), [0 -T], ...
                fwd.R(end, :).', fwd.V(end, :).', ...
                gjToolbox.Options(Order = 8, Step = -60));
            tc.verifyLessThan(norm(back.R(end, :).' - tStormerCowell.R0), ...
                1e-3);
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tAnUndeclaredDiscontinuityIsFlagged(tc)
            % [CONTRACT] The ordinate form watches every node too (D-193), and
            %   reports in its diagnostics: it refuses breakpoints, so every
            %   discontinuity it meets is undeclared.
            mu = tStormerCowell.Mu;
            accel = @(t, R, V) -mu .* R ./ vecnorm(R) .^ 3 + ...
                (t >= 1800) * [1e-6; 0; 0];
            dyn = gjToolbox.Dynamics(gjToolbox.FunctionHandleSource(accel, ...
                StateSize = 3), ValidateGradient = false, ...
                FiniteDifferenceFallback = false);
            sol = gjToolbox.altStormerCowell(dyn, [0 3600], ...
                tStormerCowell.R0, tStormerCowell.velocity(), ...
                gjToolbox.Options(Step = 60));
            tc.verifyEqual(sol.Diagnostics.DiscontinuitiesFlagged, 1);
            tc.verifyEqual(sol.Diagnostics.DiscontinuityTimes, 1800);
        end

        function tOutputTimesAreAnsweredFromItsOwnHistory(tc)
            % [CONTRACT] The ordinate form honours OutputTimes too, with the
            %   interpolant eval uses on its own history (D-190), whatever
            %   the output selection keeps.
            tq = [1234.5, 300, 600];
            model = gjToolbox.referenceTwoBody(tStormerCowell.Mu);
            full = gjToolbox.altStormerCowell(model, [0 3600], ...
                tStormerCowell.R0, tStormerCowell.velocity(), ...
                gjToolbox.Options(Step = 60));
            [r, v, a] = full.eval(tq);
            sol = gjToolbox.altStormerCowell(model, [0 3600], ...
                tStormerCowell.R0, tStormerCowell.velocity(), ...
                gjToolbox.Options(Step = 60, OutputTimes = tq, ...
                OutputSelection = "final"));
            tc.verifyEqual(sol.Output.T, tq(:), 'AbsTol', 0);
            tc.verifyEqual([sol.Output.R, sol.Output.V, sol.Output.A], ...
                [r, v, a], 'AbsTol', 0);
        end

        function tItRefusesEveryFeatureItDoesNotImplement(tc)
            % [CONTRACT] R4, five times over. Each of these is accepted by
            % gjToolbox.Options or by a source and honoured by
            % gjToolbox.propagate, so silence here would mean integrating
            % something other than what was asked for - and a comparison
            % between two integrators that were not given the same problem
            % is worse than no comparison.
            src = gjToolbox.referenceTwoBody();
            r0 = tStormerCowell.R0;
            v0 = tStormerCowell.velocity();
            id = 'gjToolbox:altStormerCowell:unsupported';

            tc.verifyError(@() gjToolbox.altStormerCowell(src, [0 600], ...
                r0, v0, gjToolbox.Options(Order = 8, Step = 60, ...
                    Events = @(t, r, v) r(1))), id, 'events');
            tc.verifyError(@() gjToolbox.altStormerCowell(src, [0 600], ...
                r0, v0, gjToolbox.Options(Order = 8, Step = 60, ...
                    Variational = "stm")), id, 'variational');
            tc.verifyError(@() gjToolbox.altStormerCowell(src, [0 600], ...
                r0, v0, gjToolbox.Options(Order = 8, Step = 60, ...
                    Startup = "seeded")), id, 'seeded startup');
            % AN "interpolate" BREAKPOINT, because a restart anywhere on
            % [0 600] at 60 s is now refused by the planner before this
            % integrator sees it - inside the startup's reach (D-299) or too
            % close to the end (D-281) - and what is asserted here is THIS
            % integrator's refusal of breakpoints of any kind.
            brk = gjToolbox.Dynamics(mockDynamicsSource( ...
                Breakpoints = 120, BreakpointKinds = "interpolate"), ...
                FiniteDifferenceFallback = false);
            tc.verifyError(@() gjToolbox.altStormerCowell(brk, [0 600], ...
                r0, v0, gjToolbox.Options(Order = 8, Step = 60)), id, ...
                'breakpoint');
            encke = gjToolbox.modelEncke(src, tStormerCowell.Mu, ...
                R0 = r0, V0 = v0);
            tc.verifyError(@() gjToolbox.altStormerCowell(encke, [0 600], ...
                r0, v0, gjToolbox.Options(Order = 8, Step = 60)), id, ...
                'encke');
            % THE NATIVE ENGINE, and in both worlds: where the kernel is
            % built the plan says "native" and this formulation refuses it;
            % where it is not, the binding refuses at construction and the
            % plan is never made (D-137, D-139).
            if gjToolbox.nativeStepper("available")
                native = gjToolbox.Dynamics(nativeJ2Source(), ...
                    Binding = "native", FiniteDifferenceFallback = false);
                tc.verifyError(@() gjToolbox.altStormerCowell(native, ...
                    [0 600], r0, v0, gjToolbox.Options(Order = 8, ...
                    Step = 60)), id, 'the native engine');
            else
                tc.verifyError(@() gjToolbox.Dynamics(nativeJ2Source(), ...
                    Binding = "native"), 'gjToolbox:native:notBuilt');
            end
        end

        function tAStateSizeMismatchIsRefused(tc)
            % [CONTRACT] The documented identifier, and its own, not
            % gjToolbox.propagate's: a message that named another function
            % would send the reader to the wrong file.
            tc.verifyError(@() gjToolbox.altStormerCowell( ...
                gjToolbox.referenceTwoBody(), [0 600], [1; 2; 3], ...
                [1; 2], 60), 'gjToolbox:altStormerCowell:state');
        end

        function tACorrectorPassCountThatIsNotOneIsRefused(tc)
            % [CONTRACT] R4 on the pass count (decision D-277). Under
            % CorrectorIters = "auto" this formulation runs
            % MaxCorrectorIters passes, and 0 or -1 used to run the
            % predictor alone - 8.6e-04 m after one hour against 2.5e-05 m,
            % 142 evaluations against 198, silently - while NaN or 1.5
            % silently meant one pass. ORACLE: the documented domain, a
            % positive integer. A value gjToolbox.Options itself refuses
            % never reaches this integrator, and that case is skipped:
            % the check here is the integrator's own, for what does.
            for m = [0, -1, NaN, 1.5, Inf]
                try
                    opts = gjToolbox.Options(Order = 8, Step = 60, ...
                        CorrectorIters = "auto", MaxCorrectorIters = m);
                catch
                    continue
                end
                tc.verifyError(@() gjToolbox.altStormerCowell( ...
                    gjToolbox.referenceTwoBody(), [0 600], ...
                    tStormerCowell.R0, tStormerCowell.velocity(), opts), ...
                    'gjToolbox:altStormerCowell:correctorIters', ...
                    sprintf('MaxCorrectorIters = %g', m));
            end
        end

        function tTheFifthArgumentMustBeAStepSizeOrAnOptions(tc)
            % [CONTRACT] Trailing name-value pairs are gjToolbox.propagate's
            % interface. Accepting them here would mean two parsers to keep
            % in step for a function whose callers all build one option set
            % and hand the same object to both integrators.
            src = gjToolbox.referenceTwoBody();
            r0 = tStormerCowell.R0;
            v0 = tStormerCowell.velocity();
            id = 'gjToolbox:altStormerCowell:options';
            tc.verifyError(@() gjToolbox.altStormerCowell(src, [0 600], ...
                r0, v0, "Step"), id);
            tc.verifyError(@() gjToolbox.altStormerCowell(src, [0 600], ...
                r0, v0, [60 60]), id);
        end

        function tTheSolutionIsMarkedWithItsFormulation(tc)
            % [CONTRACT] R2: metadata travels with the data. Both
            % integrators return the same type, so without the marker
            % nothing downstream could tell which kernel produced a
            % Solution - and the two store different things in .Sums.
            ord = tStormerCowell.ordinate(600, 8, 60);
            summed = tStormerCowell.summed(600, 8, 60);
            tc.verifyEqual(ord.Sums.Formulation, "ordinate");
            tc.verifyEqual(summed.Sums.Formulation, "summed");
            % There are no sums in an ordinate run, and it does not invent
            % any: the window and the state travel, nothing else.
            tc.verifyFalse(isfield(ord.Sums, 'S'));
            tc.verifyFalse(isfield(ord.Sums, 'sHalf'));
            tc.verifyTrue(isfield(summed.Sums, 'S'));
        end

        function tRestartRefusesAnOrdinateSolution(tc)
            % [CONTRACT] THE SILENT FAILURE THIS MARKER EXISTS TO STOP. A
            % seeded startup would happily rebuild sHalf and S from the
            % stored acceleration window and continue with the SUMMED
            % recursion. The result would be a convergent, plausible arc
            % that continues a run nobody made.
            ord = tStormerCowell.ordinate(3600, 8, 60);
            tc.verifyError(@() ord.restart( ...
                gjToolbox.Dynamics(gjToolbox.referenceTwoBody()), ...
                [3600 7200]), 'gjToolbox:solution:formulation');
            % And the summed path is untouched: a marked summed solution
            % still resumes, which is what says the marker guards rather
            % than blocks.
            summed = tStormerCowell.summed(3600, 8, 60);
            cont = summed.restart( ...
                gjToolbox.Dynamics(gjToolbox.referenceTwoBody()), ...
                [3600 7200]);
            tc.verifyClass(cont, 'gjToolbox.Solution');
            tc.verifyEqual(cont.Sums.Formulation, "summed");
            % AND ITS T IS THE HOUR IT WAS ASKED FOR, 3600 .. 7200, on the
            % axis the caller wrote tspan on (D-159). It used to start at
            % zero, and D-90 recorded this very assertion being corrected to
            % match. 61 rows: the join node the seed was handed (D-160) and
            % the 60 steps of the hour.
            tc.verifyEqual(cont.T([1 end]).', [3600 7200], 'AbsTol', 0);
            tc.verifyEqual(numel(cont.T), 61);
        end

        function tAppendRefusesToJoinTwoFormulations(tc)
            % [CONTRACT] Two arcs CAN meet smoothly in time and space and
            % still be two integrators' answers; the joined Solution would
            % carry one window and claim the other's provenance. The check
            % runs before the contiguity check for exactly that reason.
            a = tStormerCowell.summed(3600, 8, 60);
            b = gjToolbox.altStormerCowell( ...
                gjToolbox.referenceTwoBody(tStormerCowell.Mu), ...
                [3600 7200], a.R(end, :).', a.V(end, :).', ...
                gjToolbox.Options(Order = 8, Step = 60));
            tc.verifyError(@() a.append(b), ...
                'gjToolbox:solution:formulation');
            tc.verifyError(@() b.append(a), ...
                'gjToolbox:solution:formulation');
        end

        function tItCostsTheSameForceEvaluationsAsTheSummedForm(tc)
            % [CONTRACT] Both are PECE on the same stencil from the same
            % startup, so the comparison between them is at EQUAL COST and
            % any difference measured anywhere else in this file is the
            % recursion and never the budget. If this ever fails, every
            % other number here has to be re-read.
            ord = tStormerCowell.ordinate(3600, 8, 60);
            summed = tStormerCowell.summed(3600, 8, 60);
            tc.verifyEqual(ord.Diagnostics.ForceEvals.total, ...
                summed.Diagnostics.ForceEvals.total);
        end

        function tAnArcShorterThanTheStencilIsRefusedByTheStartup(tc)
            % [CONTRACT] ROBUSTNESS, and it is the SHARED startup that
            % refuses - which is the point: the failure modes of the two
            % formulations are the same everywhere except in the loop.
            tc.verifyError(@() gjToolbox.altStormerCowell( ...
                gjToolbox.referenceTwoBody(), [0 120], ...
                tStormerCowell.R0, tStormerCowell.velocity(), ...
                gjToolbox.Options(Order = 8, Step = 60)), ...
                'gjToolbox:startup:size');
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'precision'})

        function tAConstantFieldIsIntegratedExactly(tc)
            % [PRECISION] THE SHARPEST CHECK AVAILABLE, because there is no
            % tolerance to choose and nothing for a wrong coefficient to
            % hide behind. Under a constant acceleration the exact answer is
            % r0 + v0 t + g t^2 / 2, a quadratic the stencil represents with
            % nothing left over, so what remains is the rounding of M
            % products and their sum. Measured in a plain-accumulation
            % transcription of this loop: exactly zero at orders 4 and 8,
            % and 1.7e-15 relative at order 12. The band is 64 * eps
            % relative, which allows for MATLAB's blocked and fused
            % matrix product and is still eleven decades below the error a
            % single wrong coefficient would produce.
            g = [0.3; -1.7; 0.9];
            r0 = [1000; -2000; 300];
            v0 = [5; 7; -3];
            T = 400;
            for order = [4 8 12]
                sol = gjToolbox.altStormerCowell( ...
                    gjToolbox.Dynamics(@(t, R, V) ...
                        repmat(g, 1, size(R, 2)), ...
                        FiniteDifferenceFallback = false), ...
                    [0 T], r0, v0, ...
                    gjToolbox.Options(Order = order, Step = 10));
                tc.verifyEqual(sol.R(end, :).', ...
                    r0 + v0 * T + g * T ^ 2 / 2, 'RelTol', 64 * eps, ...
                    sprintf('position, order %d', order));
                tc.verifyEqual(sol.V(end, :).', v0 + g * T, ...
                    'RelTol', 64 * eps, sprintf('velocity, order %d', order));
            end
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'speed'})

        function tItIsNoSlowerThanTheSummedKernel(tc)
            % [SPEED] A RATIO, both sides timed inside one repeat on one
            % machine (the project's rule: an absolute budget on a
            % sub-millisecond row swung 6.8x on untouched code). The
            % ordinate form carries no compensated accumulator, so it
            % should be at worst comparable; the budget is 3x, which is the
            % project's standard 3 x expected with an expected of 1. If
            % this ever fails, the comparison tests are measuring the
            % implementation and not the formulation.
            ratios = zeros(1, 5);
            for k = 1:5
                t1 = tic;
                tStormerCowell.summed(86400, 8, 60);
                a = toc(t1);
                t2 = tic;
                tStormerCowell.ordinate(86400, 8, 60);
                b = toc(t2);
                ratios(k) = b / a;
            end
            r = median(ratios);
            tc.verifyLessThan(r, 3, sprintf( ...
                'ordinate/summed wall-clock ratio %.2f over 5 repeats', r));
        end
    end

    % =====================================================================
    methods (Static)

        function v = velocity()
            %VELOCITY The circular velocity at R0.
            v = [0; sqrt(tStormerCowell.Mu / tStormerCowell.A); 0];
        end

        function a = point(r)
            %POINT Point-mass acceleration, genuinely per column.
            %   VECNORM AND NOT NORM. norm() of an n-by-m matrix is its
            %   largest singular value, one number for the whole block, so
            %   a handle written with norm() passes
            %   FunctionHandleSource's vectorisation probe - which uses
            %   IDENTICAL columns - and is wrong on every later call with
            %   different ones.
            a = -tStormerCowell.Mu * r ./ vecnorm(r) .^ 3;
        end

        function sol = ordinate(T, order, h)
            %ORDINATE One ordinate-form arc over [0 T].
            sol = gjToolbox.altStormerCowell( ...
                gjToolbox.referenceTwoBody(tStormerCowell.Mu), [0 T], ...
                tStormerCowell.R0, tStormerCowell.velocity(), ...
                gjToolbox.Options(Order = order, Step = h));
        end

        function sol = summed(T, order, h)
            %SUMMED The same arc through gjToolbox.propagate.
            sol = gjToolbox.propagate( ...
                gjToolbox.referenceTwoBody(tStormerCowell.Mu), [0 T], ...
                tStormerCowell.R0, tStormerCowell.velocity(), ...
                gjToolbox.Options(Order = order, Step = h));
        end

        function [eo, es] = errorsAt(T, order, h)
            %ERRORSAT Position error of both forms at T, against Kepler.
            [eo, es] = tStormerCowell.penalty(T, order, h);
        end

        function [eo, es, ratioR, ratioE] = penalty(T, order, h)
            %PENALTY Both errors and both ratios, from ONE arc each.
            %   The five-day comparison is the most expensive thing in this
            %   file; running it twice to answer two questions would double
            %   the gate's cost for nothing.
            truth = gjToolbox.referenceKepler(tStormerCowell.R0, ...
                tStormerCowell.velocity(), T, tStormerCowell.Mu);
            o = tStormerCowell.ordinate(T, order, h);
            s = tStormerCowell.summed(T, order, h);
            eo = norm(o.R(end, :).' - truth);
            es = norm(s.R(end, :).' - truth);
            ratioR = eo / es;
            E0 = tStormerCowell.energy(tStormerCowell.R0, ...
                tStormerCowell.velocity());
            dO = abs(tStormerCowell.energy(o.R(end, :).', ...
                o.V(end, :).') - E0) / abs(E0);
            dS = abs(tStormerCowell.energy(s.R(end, :).', ...
                s.V(end, :).') - E0) / abs(E0);
            ratioE = dO / dS;
        end

        function e = energy(r, v)
            %ENERGY Specific orbital energy, m^2/s^2.
            e = 0.5 * (v.' * v) - tStormerCowell.Mu / norm(r);
        end

        function p = slope(T, e)
            %SLOPE Least-squares exponent of e ~ T^p, in log-log.
            x = log(T(:));
            y = log(e(:));
            x = x - mean(x);
            p = (x.' * (y - mean(y))) / (x.' * x);
        end
    end
end
