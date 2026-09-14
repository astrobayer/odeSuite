classdef tNative < matlab.unittest.TestCase
%TNATIVE The native stepping kernel's MATLAB face, and both kernels compared.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [CONTRACT]    the documented interface: shapes, identifiers, gate rules
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%
%   EVERY TEST HERE ASSERTS SOMETHING IN BOTH WORLDS, and that is deliberate.
%   The kernel is a MEX: it exists on a machine that has built it and does not
%   on one that has not. The obvious shape - assume the build and skip
%   otherwise - is the one shape this project cannot use, because the green
%   gate counts an incomplete test as not green (rule 3 of CLAUDE.md), so a
%   skip would turn every unbuilt tree red for a reason that is not a defect.
%   Each test therefore checks the built path where the kernel is built and
%   the REFUSAL where it is not, and both branches assert.
%
%   WHAT AN UNBUILT TREE DOES NOT COVER, said in the gate's own log rather
%   than discovered here: the native ARITHMETIC. Decision D-122 settled that
%   the gate reports the kernel's absence in its static-check block and does
%   not fail on it, so "green here" and "green there" differ in coverage and
%   the log says by how much. Four of the tests below need no kernel at all -
%   the conversion in gjToolbox.nativeState is pure MATLAB - and those hold
%   everywhere.
%
%   THE COMPARISON DRIVES BOTH KERNELS THROUGH ONE FORCE MODEL, the C one, by
%   calling gjToolbox.nativeStepper("accel", ...) from the MATLAB side. That
%   is what makes the tolerance a claim about ONE thing. Driving the MATLAB
%   arc with gjToolbox.referenceJ2 instead would have been the same physics
%   and not the same rounding - MATLAB writes rn.^3 where C writes rn*r2 - so
%   the band would have bounded a model difference and a summation-order
%   difference at once with no way to say which dominated, which is the
%   failure rule R6 names (decision D-125).
%
%   SYNTAX
%     results = runtests('tNative')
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
%     One arc of 200 steps at order 8 and h = 60 s from a common
%     gjToolbox.coreStartup state, taken twice: once by gjToolbox.coreStep and
%     once by csrc/gj_arc.c through the gateway. The force-evaluation count is
%     compared as an integer and the trajectory in ulp (decision D-127).
%
%   EXAMPLE
%     runtests('tNative')
%
%   See also GJTOOLBOX.NATIVESTEPPER, GJTOOLBOX.NATIVESTATE,
%   GJTOOLBOX.DYNAMICSSOURCE, GJTOOLBOX.CORESTEP.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-14 18:45 UTC by Claude (Anthropic).

    properties (Constant)
        % THE ARC, IN ONE PLACE. 200 steps is not a round number chosen for
        % looks: it is the arc length D-73 measured the C kernel against the
        % Python mirror over, so the ulp figure this class reports is
        % comparable with the one already in the record.
        Order = 8
        Steps = 200
        StepSeconds = 60
        R0 = [6878e3; 0; 0]
        % INCLINED, AND NOT IN THE EQUATORIAL PLANE, because a planar arc
        % would leave a_z identically zero on both sides: a whole component
        % of the comparison would then agree for a reason that has nothing
        % to do with either kernel, and J2's shared factor 5z^2/|r|^2 would
        % never leave zero. 0.9 rad is the mirror's own fixture inclination.
        V0 = 7613 * [0; cos(0.9); sin(0.9)]

        % THE BAND, AND WHAT IT BOUNDS. gjToolbox.coreStep contracts the
        % stencil with a matrix product; csrc/gj_step.c contracts it with a
        % Neumaier-compensated loop. With the force model identical bitwise,
        % THE SUMMATION ORDER IS THE ONLY DIFFERENCE LEFT, and that is what
        % this number bounds.
        %
        % EIGHT, BECAUSE THE ARITHMETIC SAYS ONE AND THE MEASUREMENT AGREES.
        % The window contribution is O(1) where h^2*S is O(1900), so a few
        % eps of disagreement in a nine-term contraction is about 5e-4 ulp of
        % position per step and a little over 1 ulp across 200 of them. CI
        % measured 1.00 (D-130). The factor of eight is for the one thing
        % that is not fixed here: MATLAB's matrix product goes through BLAS,
        % whose association differs between machines and thread counts, and
        % the local MATLAB verdict has not yet given a second observation.
        %
        % It was 64 for the first run - a figure carried over from D-73's
        % C-versus-mirror pairing, which is a DIFFERENT comparison and was
        % the wrong anchor. A band 64 times the quantity it bounds would not
        % notice a sixty-fold regression, which is not a tolerance but a
        % placeholder. The MEASURED figure is in the diagnostic on a pass as
        % well as a fail, so a drift is readable in the log. Widening this to
        % make a run pass would be a finding (rule R6).
        UlpBand = 8
    end

    methods (TestClassSetup)
        function addPaths(tc)
            import matlab.unittest.fixtures.PathFixture
            here = fileparts(mfilename('fullpath'));
            root = fileparts(here);
            tc.applyFixture(PathFixture(fullfile(root, 'toolbox')));
            tc.applyFixture(PathFixture(here));
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'unit'})

        function tAvailableAnswersWithoutBuildingAnything(tc)
            % [UNIT] The one question that is safe to ask either way.
            %   It must not throw when the kernel is absent - that is the
            %   whole point of having it - and it must answer with a
            %   logical rather than with an empty or a double, because
            %   callers will branch on it.
            tf = gjToolbox.nativeStepper("available");
            tc.verifyClass(tf, 'logical');
            tc.verifyTrue(isscalar(tf));
        end

        function tThePackedStateSurvivesTheRoundTrip(tc)
            % [UNIT] Pack then unpack is the identity, bitwise.
            %   NO KERNEL NEEDED: the conversion is pure MATLAB, so this
            %   holds on every machine. It is also where the compensation
            %   terms are guarded: the state is stepped first so that
            %   sHalf.comp is NOT zero, because a conversion that dropped
            %   the compensation would be the identity on a fresh startup
            %   state and would pass a round trip that never carried one.
            state = tNative.steppedState(5);
            tc.verifyGreaterThan(max(abs(state.sHalf.comp), [], 'all'), 0, ...
                ['the fixture carries no compensation, so this test ' ...
                 'cannot see a conversion that drops it']);
            flat = gjToolbox.nativeState("pack", state);
            back = gjToolbox.nativeState("unpack", state, ...
                tNative.asGatewayState(flat));
            tc.verifyEqual(back, state, ...
                'the round trip through the native layout was not exact');
        end

        function tTheRingConventionsMeetOnTheNewestNode(tc)
            % [UNIT] slotC = mod(slotM, M), checked by what it must mean.
            %   ASSERTING THE FORMULA WOULD ASSERT THE CODE AGAINST ITSELF.
            %   What has to be true is that the column C calls newest -
            %   (slot + M - 1) mod M, because its corrector writes into the
            %   OLDEST slot and that write is the window's shift - is the
            %   column gjToolbox.coreStep reads as Aw(:, Slot). A rotation
            %   error of one slot integrates an entirely plausible
            %   trajectory of the wrong order, so it is worth pinning from
            %   the meaning rather than from the arithmetic (D-126).
            for taken = [0 1 5]
                state = tNative.steppedState(taken);
                M = state.M;
                flat = gjToolbox.nativeState("pack", state);
                tc.verifyGreaterThanOrEqual(flat.slot, 0);
                tc.verifyLessThan(flat.slot, M);
                % csrc/gj_step.c's own expression for "the newest node",
                % written out here rather than imported, and turned back
                % into a 1-based column. It has to land on Slot.
                newest = mod(flat.slot + M - 1, M) + 1;
                tc.verifyEqual(newest, state.Slot, sprintf( ...
                    ['after %d step(s) the native ring would read column ' ...
                     '%d as the newest and coreStep reads column %d'], ...
                    taken, newest, state.Slot));
                % THE ROUND TRIP CANNOT ESTABLISH THIS AND IS NOT ASKED
                % TO. A pack and an unpack wrong by the same rotation are
                % each other's inverse and satisfy it; only the line above,
                % which writes out the C kernel's rule and nothing of
                % gjToolbox.nativeState's, can tell the two apart.
            end
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tTheNativeClockIsTheGridsClock(tc)
            % [CONTRACT] t0 + node*h IS gjToolbox.Grid.offset(node), bitwise.
            %   NO KERNEL NEEDED, and this is the claim that would otherwise
            %   have been invisible. The kernel evaluates at t0 + node*h;
            %   Grid.offset(k) is the high part of twoProduct(k, h), which is
            %   fl(k*h). They agree for every node exactly when t0 is zero -
            %   and a t0 taken from the epoch would have agreed with every
            %   test model in this repository, all of which ignore t, and
            %   failed on the first time-dependent force (D-126).
            [~, grid, ~, state] = tNative.fixture(gjToolbox.referenceJ2());
            flat = gjToolbox.nativeState("pack", state);
            k = 0:grid.N;
            tc.verifyEqual(flat.t0 + k * state.h, grid.offset(k), ...
                ['the native kernel would evaluate the force at a ' ...
                 'different instant from the one the grid names']);
        end

        function tTheTestModelIsAUsableEntryOrTheRefusalIsNamed(tc)
            % [CONTRACT] The fixture IS the frozen interface, not a lookalike.
            %   The one instrument that can say so is the rule the force-model
            %   toolbox runs on its own entry, so that is what is run here.
            %   UINT64 AND NOT DOUBLE is the part checkNativeEntry insists on
            %   and the part worth naming: an address above 2^53 loses its
            %   low bits in a double without saying so, and the address it
            %   then names is somebody else's memory.
            if ~gjToolbox.nativeStepper("available")
                tc.verifyError(@() gjToolbox.nativeStepper("model"), ...
                    'gjToolbox:native:notBuilt', ...
                    'an unbuilt kernel did not say so by name');
                return
            end
            entry = gjToolbox.nativeStepper("model");
            gjToolbox.DynamicsSource.checkNativeEntry(entry, 3);
            tc.verifyClass(entry.EntryPtr, 'uint64');
            tc.verifyNotEqual(entry.EntryPtr, uint64(0), ...
                'the gateway handed back a null entry');
            tc.verifyEqual(entry.AbiVersion, ...
                double(gjToolbox.DynamicsSource.NativeAbiVersion));
        end

        function tAnUnknownCommandIsRefusedByName(tc)
            % [CONTRACT] The gateway's dispatch, exercised where it exists.
            %   A gateway that accepted anything and did nothing would pass
            %   every other test in this file.
            if ~gjToolbox.nativeStepper("available")
                tc.verifyError(@() gjToolbox.nativeStepper("bogus"), ...
                    'gjToolbox:native:notBuilt');
                return
            end
            tc.verifyError(@() gjToolbox.nativeStepper("bogus"), ...
                'gjToolbox:native:usage');
        end

        function tTheEvaluationCallRefusesWhatItCannotServe(tc)
            % [CONTRACT] A block the model does not serve is a refusal.
            %   THE SHAPE IS CHECKED BEFORE THE CALL AND NOT AFTER, because
            %   the model writes n-by-m into memory the gateway allocated: a
            %   state size the entry never declared is a heap overrun, not a
            %   wrong answer. R and V describing different blocks is the same
            %   defect wearing a different hat.
            if ~gjToolbox.nativeStepper("available")
                tc.verifyError(@() gjToolbox.nativeStepper("accel", ...
                    struct(), 0, [1; 2; 3], [0; 0; 0]), ...
                    'gjToolbox:native:notBuilt');
                return
            end
            entry = gjToolbox.nativeStepper("model");
            tc.verifyError(@() gjToolbox.nativeStepper("accel", entry, 0, ...
                ones(4, 1), ones(4, 1)), 'gjToolbox:native:entry', ...
                'a state size the model does not serve was accepted');
            tc.verifyError(@() gjToolbox.nativeStepper("accel", entry, 0, ...
                ones(3, 2), ones(3, 1)), 'gjToolbox:native:shape', ...
                'an R and a V describing different blocks were accepted');
            A = gjToolbox.nativeStepper("accel", entry, 0, ...
                tNative.R0, tNative.V0);
            tc.verifySize(A, [3 1]);
            tc.verifyTrue(all(isfinite(A)));
        end

        function tTheForceEvaluationCountIsTheSameInteger(tc)
            % [CONTRACT] PECE is 2 per step in BOTH kernels, exactly.
            %   NO TOLERANCE ON AN INTEGER, and that is the point of
            %   separating this from the trajectory comparison: a count that
            %   drifts is round 1's published promise breaking, not a
            %   rounding (D-127). It is also the number the consumer's
            %   speed-up rests on, so a native stepper quietly spending a
            %   third evaluation would show up here and nowhere else.
            if ~gjToolbox.nativeStepper("available")
                [~, ~, C, state] = tNative.fixture(gjToolbox.referenceJ2());
                flat = gjToolbox.nativeState("pack", state);
                fake = struct('AbiVersion', 1, 'EntryPtr', uint64(1), ...
                    'StateSize', 3, 'MaxColumns', 1);
                tc.verifyError(@() gjToolbox.nativeStepper("run", flat, ...
                    C, fake, 1, 4), 'gjToolbox:native:notBuilt');
                return
            end
            [outM, outN] = tNative.bothArcs();
            tc.verifyEqual(outN.Report.Evals, outM.ForceEvals, ...
                'the two kernels did not charge the same evaluations');
            tc.verifyEqual(outM.ForceEvals, 2 * tNative.Steps, ...
                'PECE over the arc was not two evaluations a step');
            tc.verifyEqual(outN.Report.StepsDone, tNative.Steps);
            tc.verifyEqual(outN.Report.Status, 'ok');
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'precision'})

        function tTheTwoKernelsAgreeToAStatedBand(tc)
            % [PRECISION] Eps-stated, never bitwise, and the reason is known.
            %   Two summation orders cannot give one answer, so asking for
            %   bitwise agreement would be asking the wrong question and
            %   would end in one of them being tuned to match the other. The
            %   band is UlpBand and the MEASURED figure goes into the
            %   diagnostic so the log carries the number and not only the
            %   verdict (D-127).
            if ~gjToolbox.nativeStepper("available")
                % WHAT THE UNBUILT WORLD CAN STILL SAY: that the instrument
                % itself is sound. The MATLAB arc runs, the state packs, and
                % the history has the shape the comparison would index. An
                % instrument that had rotted would otherwise sit unexercised
                % until the next machine with a MEX ran it.
                [dyn, grid, C, state] = tNative.fixture( ...
                    gjToolbox.referenceJ2());
                [~, outM] = gjToolbox.coreStep(dyn, grid, state, C, ...
                    LastNode = state.Node + tNative.Steps, ...
                    CorrectorIters = 1);
                tc.verifySize(outM.R, [3 1 tNative.Steps]);
                tc.verifyTrue(all(isfinite(outM.R), 'all'));
                return
            end
            [outM, outN] = tNative.bothArcs();
            nm = 3;
            K = tNative.Steps;
            worst = 0;
            names = ["R", "V", "A"];
            for k = 1:numel(names)
                mine = reshape(outM.(names(k)), nm, K);
                theirs = outN.(names(k));
                worst = max(worst, tNative.ulps(mine, theirs));
            end
            tc.verifyLessThanOrEqual(worst, tNative.UlpBand, sprintf( ...
                ['the two kernels differ by %.2f ulp over %d steps ' ...
                 'against a band of %d; the summation order is the only ' ...
                 'difference left, so a figure outside the band is a ' ...
                 'defect and not a tolerance to widen'], worst, K, ...
                tNative.UlpBand));
            % SAID EVEN ON A PASS. R3: the number is the evidence; the
            % verdict alone would let a drift from 10 ulp to 63 go unread.
            fprintf('    tNative: the two kernels agree to %.2f ulp\n', ...
                worst);
        end
    end

    % =====================================================================
    methods (Static)

        function [dyn, grid, C, state] = fixture(src)
            %FIXTURE One started arc, from whichever source is handed in.
            %   INPUTS   src    gjToolbox.DynamicsSource [1x1]
            %   OUTPUTS  dyn, grid, C, state, the last one from coreStartup
            C = gjToolbox.coeffTables(tNative.Order);
            grid = gjToolbox.Grid.fromSeconds(tNative.StepSeconds, ...
                tNative.Steps + 4 * tNative.Order + 8);
            % THE FALLBACK IS DECLINED, NOT MUTED. A native entry publishes
            % no gradient - csrc/gj_native.h has no place for one - so a
            % Dynamics wrapped round it would take the finite-difference
            % path and warn about it, once per construction, which the gate
            % counts as an unexpected identifier and NOT GREEN. The honest
            % answer is that this arc asks for no gradient at all: m is 1,
            % there is no state transition matrix and no event bisection.
            % Rule R5 makes that sayable - FiniteDifferenceFallback = false
            % is omission made into choice - and a gradient requested anyway
            % raises gjToolbox:dynamics:noGradient rather than silently
            % costing four orders of accuracy. Switching the WARNING off
            % would have passed the gate while leaving the assumption in
            % place.
            dyn = gjToolbox.Dynamics(src, ...
                FiniteDifferenceFallback = false);
            dyn = dyn.prepare(struct());
            state = gjToolbox.coreStartup(dyn, grid, tNative.R0, ...
                tNative.V0, C);
        end

        function state = steppedState(taken)
            %STEPPEDSTATE A started state advanced TAKEN nodes in MATLAB.
            %   gjToolbox.referenceJ2 and not the native model on purpose:
            %   the conversion tests must run where there is no kernel.
            %   INPUTS   taken  double [1x1]  steps to advance
            %   OUTPUTS  state  struct [1x1]
            [dyn, grid, C, state] = tNative.fixture(gjToolbox.referenceJ2());
            if taken > 0
                state = gjToolbox.coreStep(dyn, grid, state, C, ...
                    LastNode = state.Node + taken, Collect = false);
            end
        end

        function flat = asGatewayState(packed)
            %ASGATEWAYSTATE The nine fields the gateway hands BACK.
            %   The packed layout is the wider one the gateway is GIVEN; its
            %   State output carries only what the run advanced. Narrowing
            %   here rather than passing the packed struct straight through
            %   is what makes the round-trip test exercise the real return
            %   shape instead of a shape only this file produces.
            %   INPUTS   packed  struct [1x1]  from nativeState("pack", ...)
            %   OUTPUTS  flat    struct [1x1]
            flat = struct('node', packed.node, 'slot', packed.slot, ...
                'R', packed.R, 'V', packed.V, 'sHalf', packed.sHalf, ...
                'sHalfComp', packed.sHalfComp, 'S', packed.S, ...
                'SComp', packed.SComp, 'Aw', packed.Aw);
        end

        function [outM, outN] = bothArcs()
            %BOTHARCS The same arc through both kernels, one force model.
            %   ONE MODEL, CALLED FROM BOTH SIDES. The MATLAB arc reaches the
            %   C model through gj_stepper('accel', ...), so the evaluations
            %   are bitwise identical and the only difference left is how the
            %   window is summed (D-125). The startup is shared: both arcs
            %   begin from the same bits.
            %   INPUTS   (none)
            %   OUTPUTS  outM  struct [1x1]  from gjToolbox.coreStep
            %            outN  struct [1x1]  from nativeStepper("run", ...)
            entry = gjToolbox.nativeStepper("model");
            call = @(t, R, V) gjToolbox.nativeStepper("accel", entry, ...
                t, R, V);
            src = gjToolbox.FunctionHandleSource(call, StateSize = 3, ...
                Vectorized = "on");
            [dyn, grid, C, state] = tNative.fixture(src);
            [~, outM] = gjToolbox.coreStep(dyn, grid, state, C, ...
                LastNode = state.Node + tNative.Steps, CorrectorIters = 1);
            outN = gjToolbox.nativeStepper("run", ...
                gjToolbox.nativeState("pack", state), C, entry, 1, ...
                tNative.Steps);
        end

        function u = ulps(a, b)
            %ULPS The gap between two blocks, in ulps of the block's scale.
            %   ONE SCALE FOR THE BLOCK, NEVER ONE PER ELEMENT, and this is
            %   the difference between an instrument and a random number. A
            %   Cartesian component crosses zero twice an orbit. At a
            %   crossing the difference between the two kernels is still set
            %   by the terms that CANCELLED - whose scale is the vector's -
            %   while eps() of the near-zero component is smaller by ten
            %   orders of magnitude, so an elementwise ulp there reads in the
            %   billions and says nothing. Measuring the whole block against
            %   its own largest value is also exactly the statement D-73's
            %   "10.2 ulp over 200 steps" already makes.
            %
            %   A block of zeros returns 0 rather than dividing by eps(0):
            %   two kernels that both wrote nothing have not disagreed.
            %   INPUTS   a, b  double [p x q]
            %   OUTPUTS  u     double [1 x 1]
            scale = max(max(abs(a), [], 'all'), max(abs(b), [], 'all'));
            if scale == 0
                u = 0;
                return
            end
            u = max(abs(a - b), [], 'all') / eps(scale);
        end
    end
end
