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
%   AND SINCE ROUND 4, THE SAME COMPARISON ONE LEVEL UP, where a user reads
%   it. tests/nativeJ2Source.m publishes the gateway's J2 fixture as a real
%   NativeEntry and evaluates that same entry from accel(), so one source
%   bound "vectorized" steps in MATLAB and bound "native" steps in C while
%   evaluating one model bitwise. gjToolbox.propagate is then run on both,
%   and what a Solution carries - the trajectory, the budget phase by phase,
%   the local error, the contraction, the events, restart() - is compared
%   (decisions D-134 to D-137). The refusals are asserted in both worlds.
%
%   ALGORITHM
%     One arc of 200 steps at order 8 and h = 60 s from a common
%     gjToolbox.internal.coreStartup state, taken twice: once by
%     gjToolbox.internal.coreStep and once by csrc/gj_arc.c through the
%     gateway. The force-evaluation count is compared as an integer and the
%     trajectory in ulp (decision D-127). The
%     propagate-level tests run the same initial state over the same 200
%     steps, plus the stencil the startup keeps.
%
%   EXAMPLE
%     runtests('tNative')
%
%   See also GJTOOLBOX.NATIVESTEPPER, GJTOOLBOX.NATIVESTATE,
%   GJTOOLBOX.DYNAMICSSOURCE, GJTOOLBOX.INTERNAL.CORESTEP.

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

        % THE BAND, AND WHAT IT BOUNDS. gjToolbox.internal.coreStep contracts the
        % stencil with a matrix product; csrc/gj_step.c contracts it with a
        % Neumaier-compensated loop. With the force model identical bitwise,
        % THE SUMMATION ORDER IS THE ONLY DIFFERENCE LEFT, and that is what
        % this number bounds.
        %
        % TWO, BECAUSE THE ASSOCIATION WAS VARIED AND THE FIGURE DID NOT MOVE.
        % The window contribution is O(1) where h^2*S is O(1900), so a few
        % eps of disagreement in a nine-term contraction is about 5e-4 ulp of
        % position per step and a little over 1 ulp across 200 of them. CI
        % measured 1.00 on its runner (D-130) and the local tier 1.00 on a
        % second machine (D-132). The eight that stood here was held back for
        % BLAS association, so the association was varied on purpose: with
        % coreStep's matrix product replaced by forward, backward,
        % smallest-first, largest-first and pairwise sums, the figure read 1,
        % 1, 1, 0 and 1 ulp (D-141). It is set by the instrument's quantum -
        % a difference at the block's largest element is a whole number of
        % that element's ulps - and not by the association at all.
        %
        % So the band admits the next quantum, which a rounding that
        % experiment did not vary could plausibly add (a fused multiply-add
        % in some BLAS), and fails at the third. It was 64 for the first run,
        % a figure carried over from D-73's C-versus-mirror pairing, and 8
        % after that; both would have passed a regression several times the
        % quantity they bound. The MEASURED figure is in the diagnostic on a
        % pass as well as a fail, so a drift is readable in the log. Widening
        % this to make a run pass would be a finding (rule R6).
        UlpBand = 2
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
            %   column gjToolbox.internal.coreStep reads as Aw(:, Slot). A rotation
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

        function tRequireIsSilentWhereTheKernelIsAndNamedWhereNot(tc)
            % [UNIT] "require" is the one sentence every caller repeats.
            %   gjToolbox.Dynamics asks it at construction under "native"
            %   (D-139), so it has to return NOTHING - no output, no warning
            %   - where the kernel is built, and refuse by name where it is
            %   not, rather than letting MATLAB report an undefined function.
            if ~gjToolbox.nativeStepper("available")
                tc.verifyError(@() gjToolbox.nativeStepper("require"), ...
                    'gjToolbox:native:notBuilt');
                return
            end
            tc.verifyWarningFree(@() gjToolbox.nativeStepper("require"));
        end

        function tTheBuildIsOneFunctionAnInstallerCanCall(tc)
            % [UNIT] gjToolboxSetup builds the kernel when it is missing or
            %   stale by calling a function it finds INSIDE the repository
            %   with no arguments (D-236, D-241; toolboxInstaller did until
            %   2026-11-28), and "buildtool mex" must run the same one, or
            %   the two builds drift. Nothing is compiled here:
            %   CI's "buildtool mex" step does that before the gate.
            root = string(gjToolboxBuild.repoRoot());
            where = string(which('gjToolboxBuild.buildMex'));
            tc.verifyTrue(startsWith(where, root), sprintf( ...
                'gjToolboxBuild.buildMex resolves to "%s", not inside %s', ...
                where, root));
            tc.verifyEqual(nargin('gjToolboxBuild.buildMex'), 0, ...
                'the installer calls the build with no arguments');
            text = fileread(fullfile(root, 'buildfile.m'));
            task = extractBetween(string(text), "function mexTask(~)", ...
                "function benchTask(~)");
            tc.verifyTrue(contains(task, "gjToolboxBuild.buildMex()"), ...
                'buildfile.m mexTask no longer delegates to gjToolboxBuild.buildMex');
            tc.verifyFalse(contains(task, "mex(sources"), ...
                'buildfile.m mexTask compiles on its own again');
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tTheNativeClockIsTheGridsClock(tc)
            % [CONTRACT] t0 + node*h IS gjToolbox.Grid.offset(node), bitwise.
            %   NO KERNEL NEEDED, and this is the claim that would otherwise
            %   have been invisible. The kernel evaluates at t0 + node*h;
            %   Grid.offset(k) is the high part of twoProduct(k, h) followed
            %   by a two-sum with the grid's Origin, which is
            %   fl(Origin + fl(k*h)). They agree for every node exactly when
            %   t0 IS the origin - and a t0 taken from the epoch would have
            %   agreed with every test model in this repository, all of
            %   which ignore t, and failed on the first time-dependent force
            %   (D-126). The origin case is checked with an awkward origin,
            %   because 0 and 3600 would pass for a t0 that ignored it
            %   (D-159).
            [~, grid, ~, state] = tNative.fixture(gjToolbox.referenceJ2());
            flat = gjToolbox.nativeState("pack", state);
            k = 0:grid.N;
            tc.verifyEqual(flat.t0 + k * state.h, grid.offset(k), ...
                ['the native kernel would evaluate the force at a ' ...
                 'different instant from the one the grid names']);
            shifted = gjToolbox.Grid.fromSeconds(state.h, grid.N, ...
                Origin = 1e6 + 1 / 3);
            state.Origin = shifted.Origin;
            flat = gjToolbox.nativeState("pack", state);
            tc.verifyEqual(flat.t0 + k * state.h, shifted.offset(k), ...
                'with an origin, the native clock is not the grid''s');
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

        % ---- round 4: Binding = "native" through gjToolbox.propagate ----

        function tANativeRunIsPlannedAndReportedAsOne(tc)
            % [CONTRACT] The engine is readable BEFORE it is paid for.
            %   Plan.Engine is decided by the planner and printed by
            %   summary(), and Solution.report() reads it back from the
            %   stored plan (D-137). The same source bound "auto" must say
            %   "matlab", or the field would be describing the source rather
            %   than the run.
            if ~gjToolbox.nativeStepper("available")
                tc.verifyError(@() tNative.nativeDynamics(), ...
                    'gjToolbox:native:notBuilt', ['a native binding on an ' ...
                    'unbuilt tree did not refuse at construction']);
                return
            end
            opts = gjToolbox.Options(Order = tNative.Order, ...
                Step = tNative.StepSeconds);
            plan = gjToolbox.internal.corePlan(tNative.nativeDynamics(), [0 3600], ...
                opts);
            tc.verifyEqual(plan.Engine, "native");
            tc.verifyTrue(contains(plan.summary(), "engine           native"), ...
                'the plan summary does not name the native engine');
            planM = gjToolbox.internal.corePlan(tNative.matlabDynamics(), [0 3600], ...
                opts);
            tc.verifyEqual(planM.Engine, "matlab");
            sol = gjToolbox.propagate(tNative.nativeDynamics(), [0 600], ...
                tNative.R0, tNative.V0, opts);
            tc.verifyEqual(sol.Plan.Engine, "native");
            tc.verifyTrue(contains(sol.report(), "engine native"), ...
                'the report does not name the engine that ran');
        end

        function tThePlansEngineIsTheKernelThatRanBitForBit(tc)
            % [CONTRACT] Plan.Engine is not a label, it is what stepped.
            %   A propagate that read the plan and stepped in MATLAB anyway
            %   would pass every agreement test in this class, because the
            %   MATLAB kernel agrees with itself. What cannot be faked is
            %   identity: from the same startup state, propagate's native
            %   history must be csrc/gj_arc.c's own output to the last bit,
            %   and its MATLAB history gjToolbox.internal.coreStep's. The two kernels
            %   themselves differ on this arc - the velocity by one ulp, as
            %   the precision tests report - which is what gives this test
            %   something to tell apart (D-137).
            if ~gjToolbox.nativeStepper("available")
                tc.verifyError(@() tNative.nativeDynamics(), ...
                    'gjToolbox:native:notBuilt');
                return
            end
            [outM, outN] = tNative.bothArcs();
            opts = gjToolbox.Options(Order = tNative.Order, ...
                Step = tNative.StepSeconds);
            [solN, solM] = tNative.bothRuns(opts);
            first = solN.Diagnostics.StartupNodes + 1;
            stepped = @(Y) reshape(Y(:, 1, first:end), 3, []);
            tc.verifyEqual(stepped(solN.RColumns), outN.R, ['the native run''s ' ...
                'positions are not the C kernel''s']);
            tc.verifyEqual(stepped(solN.VColumns), outN.V, ['the native run''s ' ...
                'velocities are not the C kernel''s']);
            tc.verifyEqual(stepped(solM.RColumns), reshape(outM.R, 3, []), ...
                'the MATLAB run''s positions are not coreStep''s');
            tc.verifyEqual(stepped(solM.VColumns), reshape(outM.V, 3, []), ...
                'the MATLAB run''s velocities are not coreStep''s');
        end

        function tBothEnginesChargeTheSameIntegerPhaseByPhase(tc)
            % [CONTRACT] D-127's integer claim, where a user reads it.
            %   The native arc never calls accel(), so its evaluations reach
            %   the Budget only through Dynamics.charge (D-136). The claim is
            %   not "about the same": every phase is the same integer, and a
            %   step is two evaluations under PECE and three under PECEC.
            if ~gjToolbox.nativeStepper("available")
                tc.verifyError(@() tNative.nativeDynamics(), ...
                    'gjToolbox:native:notBuilt');
                return
            end
            for iters = [1 2]
                opts = gjToolbox.Options(Order = tNative.Order, ...
                    Step = tNative.StepSeconds, CorrectorIters = iters);
                [solN, solM] = tNative.bothRuns(opts);
                phN = solN.Diagnostics.ForceEvals.byPhase;
                phM = solM.Diagnostics.ForceEvals.byPhase;
                tc.verifyEqual(phN, phM, sprintf(['the engines charged ' ...
                    'different evaluations under %d corrector pass(es)'], ...
                    iters));
                tc.verifyEqual(solN.Diagnostics.ForceEvals.total, ...
                    solM.Diagnostics.ForceEvals.total);
                stepped = numel(solN.T) - solN.Diagnostics.StartupNodes;
                tc.verifyEqual(phN.predictor, stepped);
                tc.verifyEqual(phN.corrector, iters * stepped, sprintf( ...
                    'not %d corrector evaluation(s) a step', iters));
            end
        end

        function tARefusalInsideANativeSpanNamesTheNodeAndIsCharged(tc)
            % [CONTRACT] Refuse, name where, and charge what was spent.
            %   The model is served up to 1801 s, so the first node past it
            %   at h = 60 s is node 31, and its PREDICTOR evaluation is the
            %   refusal. Every step before it committed two evaluations, so
            %   the caller's own counter must read predictor = corrector + 1,
            %   with the steps committed derived from a clean run rather than
            %   written down - and it must read that AFTER the error, which is
            %   the point of charging before raising (D-136).
            if ~gjToolbox.nativeStepper("available")
                tc.verifyError(@() tNative.nativeDynamics( ...
                    ServedUntil = 1801), 'gjToolbox:native:notBuilt');
                return
            end
            opts = gjToolbox.Options(Order = tNative.Order, ...
                Step = tNative.StepSeconds);
            clean = gjToolbox.propagate(tNative.nativeDynamics(), ...
                [0 3600], tNative.R0, tNative.V0, opts);
            N = round(3600 / tNative.StepSeconds);
            firstStepped = N - clean.Diagnostics.ForceEvals.byPhase.predictor ...
                + 1;
            failNode = floor(1801 / tNative.StepSeconds) + 1;

            budget = gjToolbox.Budget();
            dyn = tNative.nativeDynamics(ServedUntil = 1801, Budget = budget);
            try
                gjToolbox.propagate(dyn, [0 3600], tNative.R0, tNative.V0, ...
                    opts);
                tc.verifyFail('a model refusing inside the span was not heard');
            catch err
                tc.verifyEqual(err.identifier, 'gjToolbox:native:accel');
                tc.verifyTrue(contains(err.message, ...
                    sprintf('node %d', failNode)), ['the refusal does not ' ...
                    'name the node it was attempting: ' err.message]);
            end
            phase = budget.byPhase;
            committed = failNode - firstStepped;
            tc.verifyEqual(phase.corrector, committed, ...
                'the committed steps were not charged');
            tc.verifyEqual(phase.predictor, committed + 1, ...
                'the refusing evaluation was not charged');
            tc.verifyEqual(phase.startup, ...
                clean.Diagnostics.ForceEvals.byPhase.startup);
        end

        function tWhatTheNativeEngineCannotHonourIsRefusedBeforeItStarts(tc)
            % [CONTRACT] Refused by name, by the planner, all at once.
            %   Each of these is honoured by the MATLAB engine, so a native
            %   run that accepted one would be stepping in MATLAB under the
            %   native name or silently dropping the option (D-134). "Before
            %   it starts" is measured: the caller's Budget reads zero, so the
            %   startup was never paid for. And two refusals come in ONE
            %   message, because a caller should not pay a plan per reason.
            if ~gjToolbox.nativeStepper("available")
                tc.verifyError(@() tNative.nativeDynamics(), ...
                    'gjToolbox:native:notBuilt');
                return
            end
            base = gjToolbox.Options(Order = tNative.Order, ...
                Step = tNative.StepSeconds);
            asks = {{'Variational', "stm"}, ...
                {'OutputFcn', @(t, R, V, A) false}, ...
                {'CorrectorIters', "auto"}};
            for k = 1:numel(asks)
                budget = gjToolbox.Budget();
                opts = gjToolbox.Options(base, asks{k}{:});
                tc.verifyError(@() gjToolbox.propagate( ...
                    tNative.nativeDynamics(Budget = budget), [0 600], ...
                    tNative.R0, tNative.V0, opts), 'gjToolbox:plan:native', ...
                    sprintf('%s was not refused', asks{k}{1}));
                tc.verifyEqual(budget.total, 0, sprintf(['the run paid ' ...
                    'for %d evaluation(s) before refusing %s'], ...
                    budget.total, asks{k}{1}));
            end
            ceiling = gjToolbox.Budget(1e6);
            tc.verifyError(@() gjToolbox.propagate( ...
                tNative.nativeDynamics(Budget = ceiling), [0 600], ...
                tNative.R0, tNative.V0, base), 'gjToolbox:plan:native', ...
                'a finite Budget ceiling was not refused');
            try
                gjToolbox.propagate(tNative.nativeDynamics(), [0 600], ...
                    tNative.R0, tNative.V0, gjToolbox.Options(base, ...
                    CorrectorIters = "auto", OutputFcn = @(t, R, V, A) false));
                tc.verifyFail('two unservable options were accepted');
            catch err
                tc.verifyTrue(contains(err.message, "OutputFcn") && ...
                    contains(err.message, '"auto"'), ['the refusal did not ' ...
                    'name both reasons: ' err.message]);
            end
        end

        function tNativeVariationalEqualsTheMatlabColumns(tc)
            % [PRECISION] D-238: with a NativeGradient the transition matrix
            %   is advanced in C (csrc/gj_variational.h) and equals the
            %   MATLAB variational run of the SAME C model and gradient to a
            %   stated band: the two differ only in the kernels' summation
            %   order and the Gr * R products' association.
            if ~gjToolbox.nativeStepper("available")
                tc.verifyError(@() tNative.nativeDynamics(), ...
                    'gjToolbox:native:notBuilt');
                return
            end
            opts = gjToolbox.Options(Order = tNative.Order, ...
                Step = tNative.StepSeconds, Variational = "stm");
            dynN = gjToolbox.Dynamics(nativeJ2Source(Gradient = true), ...
                Binding = "native", FiniteDifferenceFallback = false);
            dynM = gjToolbox.Dynamics(nativeJ2Source(Gradient = true), ...
                FiniteDifferenceFallback = false);
            solN = gjToolbox.propagate(dynN, [0 3600], tNative.R0, tNative.V0, opts);
            solM = gjToolbox.propagate(dynM, [0 3600], tNative.R0, tNative.V0, opts);
            tc.verifyEqual(solN.Plan.Engine, "native");
            PhiN = solN.stm(0, 3600);
            PhiM = solM.stm(0, 3600);
            rel = norm(PhiN - PhiM) / norm(PhiM);
            dr = norm(solN.R(end, :) - solM.R(end, :));
            fprintf(['  D-238 native Phi vs MATLAB over 3600 s: %.3e ' ...
                'relative, orbit %.3e m\n'], rel, dr);
            tc.verifyLessThanOrEqual(rel, 1e-12);
            tc.verifyLessThanOrEqual(dr, 1e-6);
            tc.verifyEqual(gjToolbox.nativeStepper("varCount"), 0, ...
                'the run left a variational adapter behind');
        end

        function tTheNativeLteIsTheTrajectorysUnderStm(tc)
            % [PRECISION] Both engines report the trajectory column's local
            %   error on a variational run (D-305). ORACLE: the same native
            %   arc without the transition columns, to the bit - its
            %   trajectory is the same to the bit - and the MATLAB engine's
            %   stm run, which reads its own column 1, within the band
            %   tTheTwoEnginesAgreeThroughPropagate derives (D-135); measured
            %   equal, 1.2210673756069608e-08 m on all four runs. The C
            %   gap was a max over all n*m elements, so under "stm" it was
            %   the transition columns' whenever they were the larger:
            %   LteMean 7.3702e-09 m native, 7.3703e-09 MATLAB, against the
            %   trajectory's 7.3505e-09 m.
            if ~gjToolbox.nativeStepper("available")
                tc.verifyError(@() tNative.nativeDynamics(), ...
                    'gjToolbox:native:notBuilt');
                return
            end
            d = struct();
            for mode = ["none", "stm"]
                for native = [true, false]
                    if native
                        bind = "native";
                    else
                        bind = "auto";
                    end
                    dyn = gjToolbox.Dynamics(nativeJ2Source(Gradient = true), ...
                        Binding = bind, FiniteDifferenceFallback = false);
                    % Inclined, so J2 couples all three axes.
                    sol = gjToolbox.propagate(dyn, [0 3600], [6878e3; 0; 100e3], ...
                        [0; 7613; 0], gjToolbox.Options(Order = tNative.Order, ...
                        Step = tNative.StepSeconds, Variational = mode));
                    d.(mode + "_" + bind) = sol.Diagnostics;
                end
            end
            tc.verifyEqual(d.stm_native.LteMax, d.none_native.LteMax, 'AbsTol', 0);
            tc.verifyEqual(d.stm_native.LteMean, d.none_native.LteMean, ...
                'AbsTol', 0);
            C = gjToolbox.coeffTables(tNative.Order);
            cP = gjToolbox.internal.coreLte(0, 1, 0, 0, C, tNative.StepSeconds) ...
                .maxPosition;
            allowed = cP * 2 * tNative.UlpBand * eps(6878e3);
            tc.verifyEqual(d.stm_native.LteMax, d.stm_auto.LteMax, ...
                'AbsTol', allowed);
            tc.verifyEqual(d.stm_auto.LteMax, d.none_auto.LteMax, 'AbsTol', 0);
        end

        function tNativeVariationalWithoutAGradientIsRefused(tc)
            % [CONTRACT] D-238: a native source that declares no
            %   NativeGradient is refused for Variational "stm" by the
            %   planner, before anything is spent, naming the reason.
            if ~gjToolbox.nativeStepper("available")
                return
            end
            opts = gjToolbox.Options(Order = tNative.Order, ...
                Step = tNative.StepSeconds, Variational = "stm");
            budget = gjToolbox.Budget();
            try
                gjToolbox.propagate(tNative.nativeDynamics(Budget = budget), ...
                    [0 600], tNative.R0, tNative.V0, opts);
                tc.verifyFail(['a variational run without a ' ...
                    'NativeGradient was accepted']);
            catch err
                tc.verifyEqual(string(err.identifier), "gjToolbox:plan:native");
                tc.verifyTrue(contains(err.message, "NativeGradient"), err.message);
            end
            tc.verifyEqual(budget.total, 0);
        end

        function tANativeGradientShapeIsReportedAsOne(tc)
            % [CONTRACT] D-317: a malformed NativeGradient.StateSize is a
            %   NativeGradient defect, so it raises dynamics:nativeGradient
            %   and names that struct - not dynamics:nativeEntry naming
            %   NativeEntry, as the shared helper did. Oracle: the
            %   identifier and the field name in the message. Pure MATLAB,
            %   no kernel needed.
            g = struct('AbiVersion', ...
                gjToolbox.DynamicsSource.NativeGradientAbiVersion, ...
                'GradientPtr', uint64(1), 'StateSize', 0, 'Parameters', 0);
            tc.verifyError(@() gjToolbox.DynamicsSource.checkNativeGradient( ...
                g, 3), 'gjToolbox:dynamics:nativeGradient');
            try
                gjToolbox.DynamicsSource.checkNativeGradient(g, 3);
            catch err
                tc.verifySubstring(err.message, "NativeGradient.StateSize");
            end
        end

        function tTheAdapterRefusesWhatItCannotServe(tc)
            % [CONTRACT] D-238: varCreate checks the gradient struct and
            %   the column layout; a freed or foreign handle is refused by
            %   name; NativeGradient is checked like NativeEntry.
            if ~gjToolbox.nativeStepper("available")
                return
            end
            e = gjToolbox.nativeStepper("model");
            g = gjToolbox.nativeStepper("modelGradient");
            gjToolbox.DynamicsSource.checkNativeGradient(g, 3);
            bad = g; bad.AbiVersion = 99;
            tc.verifyError(@() gjToolbox.DynamicsSource.checkNativeGradient(bad), ...
                'gjToolbox:dynamics:nativeGradient');
            tc.verifyError(@() gjToolbox.nativeStepper("varCreate", e, bad, 7, ...
                2:4, 5:7, zeros(1, 0), zeros(1, 0), zeros(0, 2)), ...
                'gjToolbox:native:gradient');
            tc.verifyError(@() gjToolbox.nativeStepper("varCreate", e, g, 9, ...
                2:4, 5:7, zeros(1, 0), zeros(1, 0), zeros(0, 2)), ...
                'gjToolbox:native:adapter');                % 1 + 6 is not 9
            ad = gjToolbox.nativeStepper("varCreate", e, g, 7, 2:4, 5:7, ...
                zeros(1, 0), zeros(1, 0), zeros(0, 2));
            tc.verifyEqual(ad.Entry.MaxColumns, 7);
            gjToolbox.DynamicsSource.checkNativeEntry(ad.Entry, 3);
            R = [tNative.R0, eye(3), zeros(3)];
            V = [tNative.V0, zeros(3), eye(3)];
            A = gjToolbox.nativeStepper("accel", ad.Entry, 0, R, V);
            [Gr, Gv] = gjToolbox.nativeStepper("gradient", g, 0, ...
                tNative.R0, tNative.V0);
            tc.verifyEqual(A(:, 2:4), Gr * eye(3) + Gv * zeros(3), 'AbsTol', 1e-22);
            gjToolbox.nativeStepper("varFree", ad.Handle);
            tc.verifyError(@() gjToolbox.nativeStepper("varFree", ad.Handle), ...
                'gjToolbox:native:adapter');
        end

        function tAWrappingSourceIsRefusedWithTheNativeBinding(tc)
            % [CONTRACT] Encke and the variational wrapper, by name (D-138).
            %   Both form their acceleration in MATLAB around an inner model,
            %   so there is nothing the C arc could step. The refusal comes
            %   BEFORE the kernel is looked for - it is the caller's defect
            %   and does not depend on the build - so it is the same
            %   identifier in both worlds and this test has one branch.
            mu = 3.986004418e14;
            encke = gjToolbox.modelEncke(gjToolbox.referenceTwoBody(mu), ...
                mu, R0 = tNative.R0, V0 = tNative.V0);
            tc.verifyError(@() gjToolbox.Dynamics(encke.Source, ...
                Binding = "native"), 'gjToolbox:dynamics:binding', ...
                'an Encke source was accepted with the native binding');
            variational = gjToolbox.modelVariational( ...
                gjToolbox.Dynamics(gjToolbox.referenceTwoBody(mu)), "stm");
            tc.verifyError(@() gjToolbox.Dynamics(variational.Source, ...
                Binding = "native"), 'gjToolbox:dynamics:binding', ...
                'a variational source was accepted with the native binding');
        end

        function tCoreStepNativeRefusesWhatItCannotServe(tc)
            % [CONTRACT] The kernel function refuses on its own account.
            %   It is public and a direct caller never passes through a plan,
            %   so the arguments the C arc cannot honour are refused here too
            %   (D-134). The binding check needs no kernel and holds in both
            %   worlds; the rest need a native dynamics to get past it.
            [dynM, grid, C, state] = tNative.fixture(gjToolbox.referenceJ2());
            tc.verifyError(@() gjToolbox.internal.coreStepNative(dynM, grid, state, ...
                C), 'gjToolbox:step:native', ['a MATLAB-bound dynamics was ' ...
                'handed to the native kernel']);
            if ~gjToolbox.nativeStepper("available")
                return
            end
            [dyn, grid, C, state] = tNative.fixture(nativeJ2Source(), ...
                "native");
            f = @(varargin) gjToolbox.internal.coreStepNative(dyn, grid, state, C, ...
                varargin{:});
            tc.verifyError(@() f(OutputFcn = @(t, R, V, A) false), ...
                'gjToolbox:step:native', 'an OutputFcn was accepted');
            tc.verifyError(@() f(CorrectorIters = "auto"), ...
                'gjToolbox:step:native', '"auto" was accepted');
            tc.verifyError(@() f(CorrectorIters = 0), ...
                'gjToolbox:step:corrector', 'zero corrector passes');
            tc.verifyError(@() f(LastNode = state.Node - 1), ...
                'gjToolbox:step:node', 'a node behind the state');
        end

        function tCoreStepNativeStaysOnTheGridItWasGiven(tc)
            % [CONTRACT] The native twin of coreStep's D-285 refusal (D-301).
            %   ORACLE: coreStep, which refuses a LastNode past grid.N or
            %   between nodes with gjToolbox:step:node. Measured before: the
            %   native kernel took LastNode = grid.N + 50 as a step count and
            %   stepped 50 nodes past the span the grid describes. The last
            %   node itself is still served, so the bound is the grid's own.
            [dyn, grid, C, state] = tNative.fixture(gjToolbox.referenceJ2());
            tc.verifyError(@() gjToolbox.internal.coreStep(dyn, grid, state, ...
                C, LastNode = grid.N + 50), 'gjToolbox:step:node', ...
                'the oracle no longer refuses');
            if ~gjToolbox.nativeStepper("available")
                tc.verifyError(@() tNative.fixture(nativeJ2Source(), ...
                    "native"), 'gjToolbox:native:notBuilt');
                return
            end
            [dyn, grid, C, state] = tNative.fixture(nativeJ2Source(), ...
                "native");
            f = @(last) gjToolbox.internal.coreStepNative(dyn, grid, state, C, ...
                LastNode = last);
            tc.verifyError(@() f(grid.N + 50), 'gjToolbox:step:node', ...
                'a node past the grid was stepped to');
            tc.verifyError(@() f(state.Node + 2.5), 'gjToolbox:step:node', ...
                'a fractional node was accepted');
            [~, out] = f(grid.N);
            tc.verifyEqual(out.Nodes(end), grid.N, ...
                'the grid''s last node is no longer served');
        end

        function tTheNativeOutputIsCoreStepsFieldForField(tc)
            % [CONTRACT] One call site serves both kernels, so the shapes
            %   must be the same shapes: gjToolbox.propagate reads out.T,
            %   out.R and the diagnostics without knowing which ran. Checked
            %   on a real span AND on a span of zero steps, where empty
            %   arrays are the classic place for two implementations to
            %   disagree about [] versus n-by-m-by-0.
            if ~gjToolbox.nativeStepper("available")
                tc.verifyError(@() tNative.fixture(nativeJ2Source(), ...
                    "native"), 'gjToolbox:native:notBuilt');
                return
            end
            [dynN, grid, C, state] = tNative.fixture(nativeJ2Source(), ...
                "native");
            dynM = tNative.fixture(nativeJ2Source());
            for steps = [0 7]
                last = state.Node + steps;
                [sN, outN] = gjToolbox.internal.coreStepNative(dynN, grid, state, C, ...
                    LastNode = last);
                [sM, outM] = gjToolbox.internal.coreStep(dynM, grid, state, C, ...
                    LastNode = last);
                tc.verifyEqual(fieldnames(outN), fieldnames(outM));
                tc.verifyEqual(fieldnames(sN), fieldnames(sM));
                for f = string(fieldnames(outM)).'
                    tc.verifySize(outN.(f), size(outM.(f)), sprintf( ...
                        'out.%s differs in shape after %d step(s)', f, steps));
                    tc.verifyClass(outN.(f), class(outM.(f)));
                end
                tc.verifyEqual(outN.Nodes, outM.Nodes);
                tc.verifyEqual(outN.T, outM.T, ['the native span names ' ...
                    'different instants from the MATLAB one']);
                tc.verifyEqual(sN.Node, sM.Node);
                tc.verifyEqual(sN.Slot, sM.Slot);
                tc.verifyFalse(outN.Stopped);
            end
        end

        function tEventsAreLocatedTheSameWayByBothEngines(tc)
            % [CONTRACT] Events are served, and D-153 says why: propagate
            %   locates them from the state a span STARTED in and the history
            %   the span returned, and both engines hand those back in one
            %   layout - the acceleration each reports for a step being the
            %   one it committed to the ring. The crossings are in the MIDDLE
            %   of the arc; D-142 was the finding that only the last step
            %   used to be examined, and this test placed its crossing there.
            %
            %   AND A TERMINAL EVENT COSTS BOTH ENGINES THE SAME. The second
            %   pass of D-154 runs on the plan's stepper, so the native run
            %   must end at the same node, reproduce its own non-terminal
            %   run to the bit, and be charged the same integers phase by
            %   phase (D-136). If event location ever moves inside the
            %   stepping loop, the engines stop agreeing here, which is the
            %   moment to revisit D-134 and D-153.
            if ~gjToolbox.nativeStepper("available")
                tc.verifyError(@() tNative.nativeDynamics(), ...
                    'gjToolbox:native:notBuilt');
                return
            end
            h = tNative.StepSeconds;
            watch = @(term) gjToolbox.Options(Order = tNative.Order, ...
                Step = h, Events = @(t, r, v) deal(r(3), term, -1));
            [solN, solM] = tNative.bothRuns(watch(0));
            tc.assertGreaterThanOrEqual(numel(solM.Events.T), 2, ['the ' ...
                'fixture no longer holds two descending crossings']);
            tc.verifyLessThan(max(solM.Events.T), solM.T(end) - h, ...
                'the last crossing is not in the middle of the arc');
            tc.assertEqual(numel(solN.Events.T), numel(solM.Events.T), ...
                'the engines located a different number of events');
            tc.verifyLessThanOrEqual(abs(solN.Events.T - solM.Events.T), ...
                tNative.UlpBand * eps(max(solM.Events.T)), ['the engines ' ...
                'located the events at different times']);

            [stopN, stopM] = tNative.bothRuns(watch(1));
            K = numel(stopM.T);
            tc.assertEqual(numel(stopN.T), K, ['the engines ended a terminal ' ...
                'run at different nodes']);
            tc.verifyLessThan(stopM.T(K), solM.T(end), ...
                'the terminal run did not stop before the end of the arc');
            tc.verifyEqual(stopN.R, solN.R(1:K, :), ['the native second ' ...
                'pass did not reproduce the native first pass to the bit']);
            tc.verifyEqual(stopN.Diagnostics.ForceEvals.byPhase, ...
                stopM.Diagnostics.ForceEvals.byPhase, ['the engines were ' ...
                'charged differently for the same terminal run']);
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
                [~, outM] = gjToolbox.internal.coreStep(dyn, grid, state, C, ...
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

        function tTheTwoEnginesAgreeThroughPropagate(tc)
            % [PRECISION] The kernel comparison again, one level up.
            %   Same arc, same model bitwise, two engines: what a Solution
            %   carries must differ only by the summation order. The
            %   trajectory against the same band as the kernel comparison.
            %   The local error against that band CARRIED THROUGH the one
            %   thing between them: lte = |cP| * gap, and a gap is a
            %   difference of two positions each within the band, so
            %   |cP| * 2 * band ulps of the largest position (D-135). A
            %   PECE run takes no contraction sample, so both read zero
            %   exactly.
            if ~gjToolbox.nativeStepper("available")
                tc.verifyError(@() tNative.nativeDynamics(), ...
                    'gjToolbox:native:notBuilt');
                return
            end
            opts = gjToolbox.Options(Order = tNative.Order, ...
                Step = tNative.StepSeconds);
            [solN, solM] = tNative.bothRuns(opts);
            tc.verifyEqual(solN.T, solM.T);
            worst = max([tNative.ulps(solN.R, solM.R), ...
                tNative.ulps(solN.V, solM.V), tNative.ulps(solN.A, solM.A)]);
            tc.verifyLessThanOrEqual(worst, tNative.UlpBand, sprintf( ...
                ['through propagate the engines differ by %.2f ulp against ' ...
                 'a band of %d'], worst, tNative.UlpBand));

            % THE MILNE CONSTANT FROM ITS ONE AUTHORITY: coreLte applied to
            % a unit difference returns |vCorrect / (rPredict - rCorrect)|.
            C = gjToolbox.coeffTables(tNative.Order);
            cP = gjToolbox.internal.coreLte(0, 1, 0, 0, C, tNative.StepSeconds) ...
                .maxPosition;
            allowed = cP * 2 * tNative.UlpBand * ...
                eps(max(abs(solM.R), [], 'all'));
            dN = solN.Diagnostics;
            dM = solM.Diagnostics;
            tc.verifyGreaterThan(dM.LteMax, 10 * allowed, ['the arc''s ' ...
                'local error no longer stands clear of the band, so this ' ...
                'comparison could not fail']);
            tc.verifyLessThanOrEqual(abs(dN.LteMax - dM.LteMax), allowed, ...
                sprintf('LteMax %.17g native against %.17g MATLAB', ...
                dN.LteMax, dM.LteMax));
            tc.verifyLessThanOrEqual(abs(dN.LteMean - dM.LteMean), allowed, ...
                sprintf('LteMean %.17g native against %.17g MATLAB', ...
                dN.LteMean, dM.LteMean));
            % BOTH ENGINES SAY "NOT MEASURED", AND SAY IT THE SAME WAY.
            % This run uses one corrector iteration, so there is never a
            % second correction to form a ratio with and no rate can be
            % sampled. It used to assert 0 for both, which was the sentinel
            % standing in for exactly that - and reading as the best
            % achievable rate. The C kernel still keeps 0 internally;
            % coreStepNative normalises it at the boundary so a MATLAB
            % caller sees one sentinel from either engine (decision D-233).
            tc.verifyTrue(isnan(dN.Contraction), ...
                'the native engine must report NaN, not a rate');
            tc.verifyTrue(isnan(dM.Contraction), ...
                'the MATLAB engine must report NaN, not a rate');
            fprintf(['    tNative: through propagate the engines agree to ' ...
                '%.2f ulp\n'], worst);
        end

        function tTheContractionFactorAgreesUnderPECEC(tc)
            % [PRECISION] Theta is the kernel's, under D-58's rule, in C.
            %   Order 4 at 120 s, where the second corrector delta is about
            %   5.6e-4 m: the two trajectories' shared offset of a few
            %   1e-9 m cancels in a difference of two iterates of one step,
            %   so theta carries about 2e-6 relative. The bound is 1e-4,
            %   fifty times that; a floor off by a factor of eight, or a
            %   sample taken from the first iterate, moves theta by orders
            %   of magnitude. At order 8 and 60 s the same delta is at the
            %   rounding level, and a comparison there would grade noise.
            if ~gjToolbox.nativeStepper("available")
                tc.verifyError(@() tNative.nativeDynamics(), ...
                    'gjToolbox:native:notBuilt');
                return
            end
            opts = gjToolbox.Options(Order = 4, Step = 120, ...
                CorrectorIters = 2);
            [solN, solM] = tNative.bothRuns(opts, [0 4800]);
            thetaN = solN.Diagnostics.Contraction;
            thetaM = solM.Diagnostics.Contraction;
            tc.verifyGreaterThan(thetaM, 0, 'no contraction was sampled');
            tc.verifyLessThanOrEqual(abs(thetaN - thetaM), 1e-4 * thetaM, ...
                sprintf('theta %.17g native against %.17g MATLAB', ...
                thetaN, thetaM));
            worst = max(tNative.ulps(solN.R, solM.R), ...
                tNative.ulps(solN.V, solM.V));
            tc.verifyLessThanOrEqual(worst, tNative.UlpBand);
        end

        function tANativeArcAsksOnItsOwnSideOfADeclaredRestart(tc)
            % [PRECISION] The native arc binds a restart's side as MATLAB does.
            %   ORACLE: the exact piecewise solution of x'' = -w^2 x + F
            %   H(t - 1800), tGjPropagate.stepTruth, and the MATLAB engine on
            %   the same C model (tests/nativeStepSource.m, H(0) = 1). The C
            %   arc asked the model at the closing restart node itself, so on
            %   a forward arc the last sample before the step took the step's
            %   branch: 14.8 m at h = 60 s and 7.4 m at 30 s, O(h), against
            %   6.4e-08 m for MATLAB; backward it happened to be right
            %   (D-302). Measured after the fix: 6.4e-08 m forward and
            %   6.0e-08 m backward against the truth, and within 1.3e-04 ulp
            %   of the MATLAB engine both ways (band UlpBand). Bound 1e-06 m, the
            %   bound tGjPropagate holds the MATLAB engine to (D-261), 2e7x
            %   under the defect.
            if ~gjToolbox.nativeStepper("available")
                tc.verifyError(@() gjToolbox.Dynamics(nativeStepSource(), ...
                    Binding = "native"), 'gjToolbox:native:notBuilt');
                return
            end
            for h = [60, -60]
                span = [0 5400];
                if h < 0
                    span = flip(span);
                end
                [r0, v0] = tGjPropagate.stepTruth(span(1));
                opts = gjToolbox.Options(Order = 8, Step = h);
                solN = gjToolbox.propagate(gjToolbox.Dynamics( ...
                    nativeStepSource(), Binding = "native"), span, r0, v0, opts);
                solM = gjToolbox.propagate(gjToolbox.Dynamics( ...
                    nativeStepSource()), span, r0, v0, opts);
                tc.assertEqual(solN.Plan.Engine, "native");
                tc.assertEqual(solN.Restarts.Node, solM.Restarts.Node, ...
                    'the engines restarted at different nodes');
                truth = tGjPropagate.stepTruth(solN.T.').';
                err = max(vecnorm(solN.R - truth, 2, 2));
                tc.verifyLessThan(err, 1e-6, sprintf( ...
                    'h = %d s: native node error %.3g m', h, err));
                worst = tNative.ulps(solN.R, solM.R);
                tc.verifyLessThanOrEqual(worst, tNative.UlpBand, sprintf( ...
                    'h = %d s: the engines differ by %.3g ulp', h, worst));
                fprintf(['    tNative: restart side, h = %d s: %.3g m, ' ...
                    '%.2f ulp from MATLAB\n'], h, err, worst);
            end
        end

        function tRestartContinuesANativeRunBitForBit(tc)
            % [PRECISION] The stored sums are the native kernel's, exactly.
            %   The C state comes back through gjToolbox.nativeState with its
            %   Neumaier compensations and the ring as it stands, and the C
            %   contraction reads the ring oldest-first whatever its
            %   rotation. So a native arc stopped, stored and restarted must
            %   equal one long native arc to the last bit - the same claim
            %   tGjPropagate makes for the MATLAB engine, and for the same
            %   reason: it is the strongest statement the stored sums allow.
            if ~gjToolbox.nativeStepper("available")
                tc.verifyError(@() tNative.nativeDynamics(), ...
                    'gjToolbox:native:notBuilt');
                return
            end
            opts = gjToolbox.Options(Order = tNative.Order, ...
                Step = tNative.StepSeconds);
            long = gjToolbox.propagate(tNative.nativeDynamics(), [0 7200], ...
                tNative.R0, tNative.V0, opts);
            first = gjToolbox.propagate(tNative.nativeDynamics(), [0 3600], ...
                tNative.R0, tNative.V0, opts);
            second = first.restart(tNative.nativeDynamics(), [3600 7200]);
            tc.verifyEqual(second.Plan.Engine, "native");
            tc.verifyEqual(second.R(end, :), long.R(end, :), 'AbsTol', 0, ...
                'the native continuation is not bit-identical');
            tc.verifyEqual(second.V(end, :), long.V(end, :), 'AbsTol', 0);
        end
    end

    % =====================================================================
    methods (Static)

        function [dyn, grid, C, state] = fixture(src, binding)
            %FIXTURE One started arc, from whichever source is handed in.
            %   INPUTS   src      gjToolbox.DynamicsSource [1x1]
            %            binding  string [1x1], default "auto"
            %   OUTPUTS  dyn, grid, C, state, the last one from coreStartup
            arguments
                src
                binding (1, 1) string = "auto"
            end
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
            dyn = gjToolbox.Dynamics(src, Binding = binding, ...
                FiniteDifferenceFallback = false);
            dyn = dyn.prepare(struct());
            state = gjToolbox.internal.coreStartup(dyn, grid, tNative.R0, ...
                tNative.V0, C);
        end

        function dyn = nativeDynamics(opt)
            %NATIVEDYNAMICS tests/nativeJ2Source bound "native", unprepared.
            %   FiniteDifferenceFallback = false for the reason fixture()
            %   gives: the entry publishes no gradient and this arc asks for
            %   none, and saying so is not the same as muting the warning.
            %   INPUTS   ServedUntil  double [1x1] s, default Inf
            %            Budget       gjToolbox.Budget, default a fresh one
            %   OUTPUTS  dyn  gjToolbox.Dynamics [1x1]
            arguments
                opt.ServedUntil (1, 1) double = Inf
                opt.Budget = []
            end
            dyn = gjToolbox.Dynamics( ...
                nativeJ2Source(ServedUntil = opt.ServedUntil), ...
                Binding = "native", FiniteDifferenceFallback = false, ...
                Budget = opt.Budget);
        end

        function dyn = matlabDynamics()
            %MATLABDYNAMICS The SAME source, stepped in MATLAB.
            %   Bound "auto", which resolves to "vectorized": accel() then
            %   evaluates the very entry the native run calls (D-125).
            %   INPUTS   (none)
            %   OUTPUTS  dyn  gjToolbox.Dynamics [1x1]
            dyn = gjToolbox.Dynamics(nativeJ2Source(), ...
                FiniteDifferenceFallback = false);
        end

        function [solN, solM] = bothRuns(opts, tspan)
            %BOTHRUNS One arc through gjToolbox.propagate on each engine.
            %   The default span is the kernel comparison's: Steps steps
            %   after a centred startup, whose stencil top sits Order/2 nodes
            %   in.
            %   INPUTS   opts   gjToolbox.Options [1x1]
            %            tspan  double [1x2], s, optional
            %   OUTPUTS  solN, solM  gjToolbox.Solution [1x1], native first
            if nargin < 2
                tspan = [0, (tNative.Steps + tNative.Order / 2) * ...
                    tNative.StepSeconds];
            end
            solN = gjToolbox.propagate(tNative.nativeDynamics(), tspan, ...
                tNative.R0, tNative.V0, opts);
            solM = gjToolbox.propagate(tNative.matlabDynamics(), tspan, ...
                tNative.R0, tNative.V0, opts);
        end

        function state = steppedState(taken)
            %STEPPEDSTATE A started state advanced TAKEN nodes in MATLAB.
            %   gjToolbox.referenceJ2 and not the native model on purpose:
            %   the conversion tests must run where there is no kernel.
            %   INPUTS   taken  double [1x1]  steps to advance
            %   OUTPUTS  state  struct [1x1]
            [dyn, grid, C, state] = tNative.fixture(gjToolbox.referenceJ2());
            if taken > 0
                state = gjToolbox.internal.coreStep(dyn, grid, state, C, ...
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
            %   OUTPUTS  outM  struct [1x1]  from gjToolbox.internal.coreStep
            %            outN  struct [1x1]  from nativeStepper("run", ...)
            entry = gjToolbox.nativeStepper("model");
            call = @(t, R, V) gjToolbox.nativeStepper("accel", entry, ...
                t, R, V);
            src = gjToolbox.FunctionHandleSource(call, StateSize = 3, ...
                Vectorized = "on");
            [dyn, grid, C, state] = tNative.fixture(src);
            [~, outM] = gjToolbox.internal.coreStep(dyn, grid, state, C, ...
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
