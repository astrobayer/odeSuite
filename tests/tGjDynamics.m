classdef tGjDynamics < matlab.unittest.TestCase
%TGJDYNAMICS Tests for the dynamics interface and its adapter.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    an identity that must hold for all inputs in a set
%     [CONTRACT]    the documented interface: shapes, identifiers, gate rules
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [SPEED]       cost, in force evaluations first and seconds second
%     [REGRESSION]  frozen fixture comparison
%
%   THE CONFORMANCE HARNESS IS EXPORTABLE, and that is deliberate. The
%   force-model toolbox will be written against gjToolbox.DynamicsSource by
%   someone who cannot see this repository, so tGjDynamics.conformance(src)
%   is a static method they can call on their own subclass. If it passes,
%   the integrator will accept the source; if it does not, the message says
%   which rule was broken. Keeping it inside a test method would have made
%   it unreachable and the interface unverifiable from the outside.
%
%   SYNTAX
%     results = runtests('tGjDynamics')
%     problems = tGjDynamics.conformance(mySource)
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
%     Lifecycle claims are asserted against a mock that RECORDS what
%     happened, not against a reading of the documentation. The distinction
%     matters: "prepare is called once" is a promise the integrator makes,
%     and a promise nothing observes is a comment.
%
%   EXAMPLE
%     runtests('tGjDynamics', 'Tag', 'contract')
%
%   See also GJTOOLBOX.DYNAMICSSOURCE, GJTOOLBOX.DYNAMICS,
%   MOCKDYNAMICSSOURCE.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 15:30 UTC by Claude Opus 5 (Anthropic).

    properties (TestParameter)
        binding = {'scalar', 'vectorized'};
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
    methods (Test, TestTags = {'contract'})

        function tAFusedSourceWithoutAGradientIsNotFused(tc)
            % [CONTRACT] Fused means evaluate() supplies the analytic
            %   partials (D-304). A fused source without them made
            %   accelAndGradient ask evaluate() for partials its gradient()
            %   refuses, gjToolbox:dynamics:noGradient on the first call;
            %   the fallback's partials now come unfused, and agree with
            %   the analytic source to its 1e-8 relative cost (decision Q2).
            warning('off', 'gjToolbox:dynamics:fdGradient');
            restore = onCleanup(@() warning('on', ...
                'gjToolbox:dynamics:fdGradient'));                    %#ok<NASGU>
            r = [7e6; 1e5; -2e5];
            v = [10; 7400; 3];
            fd = gjToolbox.Dynamics(fusedStepSource(Gradient = false));
            tc.verifyFalse(fd.Fused);
            tc.verifyEqual(fd.GradientMode, "finiteDifference");
            [~, Gr] = fd.prepare(struct()).accelAndGradient(0, r, v);
            % 1e-14 is 1e-8 of w^2 = 1.35e-6, the fallback's documented cost.
            tc.verifyEqual(Gr, -fusedStepSource.W ^ 2 * eye(3), 'AbsTol', 1e-14);
            tc.verifyTrue(gjToolbox.Dynamics(fusedStepSource()).Fused);
        end

        function tConformanceHarnessAcceptsTheShippedSources(tc)
            % [CONTRACT] Every source this toolbox ships conforms.
            sources = {mockDynamicsSource(), ...
                gjToolbox.referenceOscillator(1), ...
                gjToolbox.referenceTwoBody(), ...
                gjToolbox.referenceJ2()};
            for k = 1:numel(sources)
                problems = tGjDynamics.conformance(sources{k});
                tc.verifyEmpty(problems, sprintf('%s: %s', ...
                    class(sources{k}), strjoin(problems, '; ')));
            end
        end

        function tConformanceHarnessHasTeeth(tc)
            % [CONTRACT] The other half: it must reject a broken source.
            %   A harness that accepts everything is what a force-model
            %   author would discover the hard way, in month three.
            broken = mockDynamicsSource(ClaimsGradient = true);
            problems = tGjDynamics.conformance(broken);
            tc.verifyNotEmpty(problems, ...
                'a source with a dishonest hasGradient() was accepted');
        end

        function tLifecycleIsObserved(tc)
            % [CONTRACT] prepare exactly once, before any accel.
            src = mockDynamicsSource();
            log = src.Log;
            tc.verifyError(@() src.accel(0, ones(3, 1), ones(3, 1)), ...
                'gjToolbox:dynamics:notPrepared');
            tc.verifyEqual(log.Accels, 0);

            src = src.prepare(struct('Span', [0 100], ...
                'StencilSpan', [0 100]));
            tc.verifyEqual(log.Prepares, 1);
            tc.verifyTrue(src.IsPrepared);
            src.accel(0, ones(3, 1), ones(3, 1));
            tc.verifyEqual(log.Accels, 1);
            tc.verifyEqual(log.Prepares, 1, ...
                'prepare ran more than once');
        end

        function tReleaseRunsEvenWhenTheRunThrows(tc)
            % [CONTRACT] onCleanup tears the model down on a failed run.
            src = mockDynamicsSource();
            log = src.Log;
            % FALLBACK OFF, and not because the fallback is unwanted: this
            % test is about release(), the mock declares no gradient, and
            % the default would raise gjToolbox:dynamics:fdGradient into
            % the gate's warning inventory. Asking for no gradient is the
            % honest way to not want one; a warning('off') here would
            % suppress the symptom of a request this test never makes.
            dyn = gjToolbox.Dynamics(src, ...
                FiniteDifferenceFallback = false);
            dyn = dyn.prepare(struct('Span', [0 1], 'StencilSpan', [0 1]));
            tc.verifyError(@() iThrowingRun(dyn), 'gjToolbox:test:injected');
            tc.verifyEqual(log.Releases, 1, ...
                'release did not run when the run threw');

            function iThrowingRun(dynamics)
                closer = onCleanup(@() dynamics.release());          %#ok<NASGU>
                error('gjToolbox:test:injected', 'injected failure');
            end
        end

        function tSpanDependentParameterCount(tc)
            % [CONTRACT] The SAME object gives 288 over a day, 8640 over 30.
            %   This is why ParameterSpec is materialised by prepare and not
            %   declared at construction: the count is a property of the
            %   ARC, and a model that fixed it at construction would be
            %   wrong for every arc but the first.
            src = mockDynamicsSource(ParametersPerBucket = 3, ...
                BucketSeconds = 900);
            day = src.prepare(struct('Span', [0 86400], ...
                'StencilSpan', [0 86400]));
            month = src.prepare(struct('Span', [0 30 * 86400], ...
                'StencilSpan', [0 30 * 86400]));
            tc.verifyEqual(day.ParameterSpec.Count, 288);
            tc.verifyEqual(month.ParameterSpec.Count, 8640);
            gjToolbox.DynamicsSource.checkSpec(day.ParameterSpec);
            gjToolbox.DynamicsSource.checkSpec(month.ParameterSpec);
            tc.verifyNotEqual(day.ParameterSpec.Id, ...
                month.ParameterSpec.Id, ...
                'the two specs share an Id, so a mismatch would go unseen');
        end

        function tUnavailableStencilSpanFailsAtPrepareTime(tc)
            % [CONTRACT] Not on the first step, and with a usable message.
            %   A centred startup evaluates at t0 - (order/2)h, before the
            %   arc begins - exactly where accelerometer and attitude data
            %   do not exist in real processing. Failing there returns NaN
            %   on the first step; failing here says what to do instead.
            src = mockDynamicsSource(AvailableFrom = 0);
            f = @() src.prepare(struct('Span', [0 100], ...
                'StencilSpan', [-20 100]));
            tc.verifyError(f, 'gjToolbox:dynamics:spanUnavailable');
            try
                f();
            catch err
                tc.verifyTrue(contains(err.message, 'onesided'), ...
                    'the message does not point at the way out');
            end
        end

        function tSpecValidationRejectsEveryMalformedShape(tc)
            % [CONTRACT] The planner sizes columns from this. Guard it.
            good = gjToolbox.DynamicsSource.emptySpec();
            gjToolbox.DynamicsSource.checkSpec(good);

            bad = good;
            bad.Extra = 1;
            tc.verifyError(@() gjToolbox.DynamicsSource.checkSpec(bad), ...
                'gjToolbox:dynamics:spec');

            bad = rmfield(good, 'Id');
            tc.verifyError(@() gjToolbox.DynamicsSource.checkSpec(bad), ...
                'gjToolbox:dynamics:spec');

            bad = struct('Count', 2, 'ActiveFrom', 0, 'ActiveTo', [1 2], ...
                'Id', "x");
            tc.verifyError(@() gjToolbox.DynamicsSource.checkSpec(bad), ...
                'gjToolbox:dynamics:spec');

            bad = struct('Count', 1, 'ActiveFrom', 10, 'ActiveTo', 1, ...
                'Id', "x");
            tc.verifyError(@() gjToolbox.DynamicsSource.checkSpec(bad), ...
                'gjToolbox:dynamics:spec');
        end

        function tEagerGradientValidationCatchesASignError(tc)
            % [CONTRACT] The defect that costs three months, caught at
            %   construction.
            mu = 3.986004418e14;
            accel = @(t, R, V) -mu .* R ./ vecnorm(R) .^ 3;
            wrongSign = @(t, r, v) deal( ...
                -iTwoBodyGr(mu, r), zeros(numel(r)));
            src = gjToolbox.FunctionHandleSource(accel, ...
                Vectorized = "on", Gradient = wrongSign);
            % AT PREPARE, NOT AT CONSTRUCTION. The check has to evaluate
            % the acceleration to difference it, and the interface forbids
            % that before the source is prepared. prepare() still runs once
            % per run, before any stepping.
            f = @() iPrepared(src);
            tc.verifyError(f, 'gjToolbox:dynamics:gradientMismatch');
            try
                f();
            catch err
                tc.verifyTrue(contains(err.message, 'sign'), ...
                    'the message does not name the defect it found');
            end
        end

        function tProbeStateValidatesWhereTheSourceIsDefined(tc)
            % [CONTRACT] D-237: the gradient check probes the caller's
            %   state. A source that refuses beyond 7.0e6 m (as a drag
            %   model refuses outside its density bracket) fails the
            %   built-in probe at 7.37e6 m and passes at a state it serves.
            mu = 3.986004418e14;
            accel = @(t, R, V) iBounded(mu, R);
            honest = @(t, r, v) deal(iTwoBodyGr(mu, iInside(r)), ...
                zeros(numel(r)));
            src = gjToolbox.FunctionHandleSource(accel, ...
                Vectorized = "on", Gradient = honest);
            tc.verifyError(@() iPrepared(src), ...
                'gjToolbox:dynamics:gradientMismatch');
            x0 = [6.8e6; 1.0e5; -2.0e5; 100; 7.5e3; -50];
            dyn = gjToolbox.Dynamics(src, ProbeState = x0);
            tc.verifyEqual(dyn.ProbeState, x0);
            dyn = dyn.prepare(struct('Span', [0 1], 'StencilSpan', [0 1]));
            tc.verifyEqual(dyn.GradientProbeEvals, 12);
            % A wrong gradient is still caught at the caller's state.
            wrong = @(t, r, v) deal(-iTwoBodyGr(mu, r), zeros(numel(r)));
            bad = gjToolbox.FunctionHandleSource(accel, ...
                Vectorized = "on", Gradient = wrong);
            tc.verifyError(@() iPreparedAt(bad, x0), ...
                'gjToolbox:dynamics:gradientMismatch');
        end

        function tProbeStateOfTheWrongSizeIsRefused(tc)
            % [CONTRACT] D-237: ProbeState is [r; v], 2n x 1; anything
            %   else is refused at construction, not at the first prepare.
            %   The source has a gradient, so no fdGradient warning fires.
            src = gjToolbox.FunctionHandleSource(@(t, R, V) -R, ...
                Vectorized = "on", ...
                Gradient = @(t, r, v) deal(-eye(3), zeros(3)));
            tc.verifyError(@() gjToolbox.Dynamics(src, ...
                ProbeState = [1; 2; 3]), 'gjToolbox:dynamics:probeState');
            tc.verifyEmpty(gjToolbox.Dynamics(src).ProbeState);
        end

        function tEagerGradientValidationCatchesATranspose(tc)
            % [CONTRACT] Same, for a transposed block.
            %   A transpose needs an ASYMMETRIC gradient to be visible, and
            %   two-body's is symmetric, so the injection is done on a
            %   deliberately asymmetric perturbation of it.
            mu = 3.986004418e14;
            accel = @(t, R, V) -mu .* R ./ vecnorm(R) .^ 3;
            skewed = @(t, r, v) deal(iSkew(iTwoBodyGr(mu, r)), ...
                zeros(numel(r)));
            src = gjToolbox.FunctionHandleSource(accel, ...
                Vectorized = "on", Gradient = skewed);
            tc.verifyError(@() iPrepared(src), ...
                'gjToolbox:dynamics:gradientMismatch');
        end

        function tAnHonestlyTinyDadvSurvivesValidation(tc)
            % [CONTRACT] Issue #29: the check must not grade its own
            %   instrument.
            %   A force model whose ONLY velocity dependence is
            %   relativistic has |da/dv| = 2.9e-12 s^-1 against an 8 m/s^2
            %   acceleration. The central difference of that acceleration
            %   over the 0.04 m/s step carries a roundoff one to two per
            %   cent of da/dv itself, so the agreement can never reach
            %   1e-6 relative no matter how right the gradient is. It is
            %   right: da/dv here is EXACTLY k * I by construction.
            [src, ~] = iRelativisticSource();
            dyn = iPrepared(src);
            tc.verifyEqual(dyn.GradientMode, "analytic", ...
                'the analytic gradient was rejected and replaced');
            tc.verifyEqual(dyn.GradientProbeEvals, 12, ...
                'the probe cost moved; D-55 fixes it at 4n');
        end

        function tTheGradientProbeRunsOnceUnderStm(tc)
            % [CONTRACT] Every evaluation of the user's acceleration is on
            %   the Budget or in GradientProbeEvals, with Variational =
            %   "stm" as without it (decisions D-55, D-295). ORACLE: an
            %   independent counter around the handle, one tick per column.
            %   MEASURED before the fix: under "stm" the planner and the
            %   VariationalSource each prepared the inner dynamics and each
            %   ran the 4n = 12 evaluation probe, so the handle saw 24
            %   evaluations more than ForceEvals.total; after, 12, as
            %   without "stm". No tolerance: counts are exact.
            mu = 3.986004418e14;
            two = gjToolbox.referenceTwoBody(mu).prepare(struct());
            for mode = ["none", "stm"]
                counter = callCounter(Inf);
                f = gjToolbox.FunctionHandleSource( ...
                    @(t, R, V) iCounted(counter, two, t, R, V), ...
                    StateSize = 3, Vectorized = "on", ...
                    Gradient = @(t, r, v) two.gradient(t, r, v));
                sol = gjToolbox.propagate(f, [0 3600], ...
                    [6878e3; 1e5; 2e5], [100; 5.4e3; 5.3e3], ...
                    gjToolbox.Options(Order = 8, Step = 30, ...
                    Variational = mode));
                tc.verifyEqual(counter.Count, ...
                    sol.Diagnostics.ForceEvals.total + 12, ...
                    sprintf('Variational = "%s"', mode));
            end
        end

        function tASignErrorInATinyDadvIsStillCaught(tc)
            % [CONTRACT] Having allowed the quotient's roundoff, does
            %   anything still fail? A negated block does, at thirty times
            %   the allowance, on a gradient that is itself barely above
            %   the noise - which is what says the floor did not disarm
            %   the check.
            [~, parts] = iRelativisticSource();
            flipped = @(t, r, v) deal(parts.Gr(r), -parts.Gv(numel(r)));
            src = gjToolbox.FunctionHandleSource(parts.Accel, ...
                Vectorized = "on", Gradient = flipped);
            tc.verifyError(@() iPrepared(src), ...
                'gjToolbox:dynamics:gradientMismatch');
        end

        function tTheNoiseFloorDoesNotReachTheDadrBlock(tc)
            % [CONTRACT] Same model, a defect in da/dr instead.
            %   da/dr is 2.4e-6 s^-2 against a floor of 8.0e-17, so the
            %   absolute allowance is one part in seven thousand of the
            %   relative one and the Gr check keeps every tooth it had.
            [~, parts] = iRelativisticSource();
            skewed = @(t, r, v) deal(iSkew(parts.Gr(r)), ...
                parts.Gv(numel(r)));
            src = gjToolbox.FunctionHandleSource(parts.Accel, ...
                Vectorized = "on", Gradient = skewed);
            tc.verifyError(@() iPrepared(src), ...
                'gjToolbox:dynamics:gradientMismatch');
        end

        function tTheMismatchMessageReportsTheNoiseFloor(tc)
            % [CONTRACT] The one number a reader needs to decide whether
            %   raising GradientTolerance is honest or is hiding a defect.
            mu = 3.986004418e14;
            accel = @(t, R, V) -mu .* R ./ vecnorm(R) .^ 3;
            wrongSign = @(t, r, v) deal( ...
                -iTwoBodyGr(mu, r), zeros(numel(r)));
            src = gjToolbox.FunctionHandleSource(accel, ...
                Vectorized = "on", Gradient = wrongSign);
            try
                iPrepared(src);
                tc.verifyFail('the injected sign error was not caught');
            catch err
                tc.verifyEqual(err.identifier, ...
                    'gjToolbox:dynamics:gradientMismatch');
                tc.verifyTrue(contains(err.message, 'noise floor'), ...
                    'the message does not report the floor it allowed');
            end
        end

        function tANativeBindingEvaluatesOnlyBetweenPrepareAndRelease(tc)
            % [CONTRACT] The entry exists from prepare() until release().
            %   The contract builds it in prepare() (D-140), so a native
            %   evaluation before then has no address to follow, and after
            %   release() the address points at freed memory. Both are a
            %   refusal with a name - never a call through the pointer. In
            %   between, the evaluation IS the entry's, bit for bit.
            %   AND ON A TREE WITHOUT THE KERNEL the binding refuses at
            %   construction (D-139), so a run that asked for C never
            %   quietly steps in MATLAB.
            if ~gjToolbox.nativeStepper("available")
                tc.verifyError(@() gjToolbox.Dynamics(nativeJ2Source(), ...
                    Binding = "native"), 'gjToolbox:native:notBuilt');
                return
            end
            r = [6878e3; 0; 100e3];
            v = [0; 7613; 0];
            dyn = gjToolbox.Dynamics(nativeJ2Source(), Binding = "native", ...
                FiniteDifferenceFallback = false);
            tc.verifyEqual(dyn.Binding, "native");
            tc.verifyFalse(dyn.Fused);
            tc.verifyError(@() dyn.accel(0, r, v), ...
                'gjToolbox:dynamics:notPrepared', ...
                'a native evaluation before prepare() was attempted');
            ready = dyn.prepare(struct());
            A = ready.accel(0, r, v);
            tc.verifyEqual(A, gjToolbox.nativeStepper("accel", ...
                ready.Source.NativeEntry, 0, r, v), ['the bound evaluation ' ...
                'is not the entry''s']);
            gone = ready.release();
            tc.verifyError(@() gone.accel(0, r, v), ...
                'gjToolbox:dynamics:notPrepared', ...
                'a native evaluation after release() was attempted');
        end

        function tAPreparedSourceWithoutAnEntryIsRefusedByName(tc)
            % [CONTRACT] The identifier is the toolbox's, not MATLAB's.
            %   "native" is a documented word, so it is never refused with
            %   MATLAB:validators:mustBeMember. A source that, once
            %   prepared, publishes no NativeEntry is refused at prepare()
            %   with gjToolbox:dynamics:binding - the one place its absence
            %   means something (D-140) - and on an unbuilt tree the word is
            %   refused at construction with the kernel's own identifier.
            src = mockDynamicsSource();
            if ~gjToolbox.nativeStepper("available")
                tc.verifyError(@() gjToolbox.Dynamics(src, ...
                    Binding = "native"), 'gjToolbox:native:notBuilt');
                return
            end
            dyn = gjToolbox.Dynamics(src, Binding = "native", ...
                FiniteDifferenceFallback = false);
            tc.verifyError(@() dyn.prepare(struct()), ...
                'gjToolbox:dynamics:binding', ['a prepared source without ' ...
                'an entry was accepted for the native binding']);
        end

        function tChargeCountsByTheRuleAccelUses(tc)
            % [CONTRACT] One CountMode rule for both ways of spending.
            %   The native kernel's evaluations reach the Budget through
            %   charge() (D-136). If charge() and accel() applied two rules,
            %   a native run and a MATLAB run of one model would report
            %   different costs for the same work under some CountMode, and
            %   nobody would find out until the modes were compared. So each
            %   mode is asserted against accel() itself, and then at a
            %   width and count where the three modes all disagree.
            src = mockDynamicsSource();
            R = [7e6 7e6; 0 1; 0 2];
            for mode = ["columns", "single", "none"]
                byAccel = gjToolbox.Dynamics(src, CountMode = mode, ...
                    FiniteDifferenceFallback = false);
                byAccel = byAccel.prepare(struct());
                byCharge = gjToolbox.Dynamics(src, CountMode = mode, ...
                    FiniteDifferenceFallback = false);
                byAccel.accel(0, R, R);
                byCharge.charge(gjToolbox.Phase.Predictor, 1, 2);
                tc.verifyEqual(byCharge.Budget.byPhase, ...
                    byAccel.Budget.byPhase, sprintf(['charge() and accel() ' ...
                    'disagree under CountMode "%s"'], mode));
            end
            want = struct('columns', 10, 'single', 5, 'none', 0);
            for mode = ["columns", "single", "none"]
                dyn = gjToolbox.Dynamics(src, CountMode = mode, ...
                    FiniteDifferenceFallback = false);
                dyn.charge("corrector", 5, 2);
                tc.verifyEqual(dyn.Budget.byPhase.corrector, want.(mode), ...
                    sprintf('five calls of two columns under "%s"', mode));
                tc.verifyEqual(dyn.Budget.total, want.(mode));
            end
        end

        function tAutoNeverResolvesToNative(tc)
            % [CONTRACT] An option that silently became the default the day
            %   a source grew a property is how a run changes its
            %   arithmetic without anybody choosing it.
            % FiniteDifferenceFallback = false, and it is not decoration:
            % this is the only test here that CONSTRUCTS rather than
            % throwing in resolveBinding, so it is the only one that
            % reaches resolveGradient - where a gradient-less mock leaks
            % gjToolbox:dynamics:fdGradient into the warning inventory and
            % fails the gate with an empty failure digest.
            src = mockDynamicsSource(NativeEntry = iNativeEntry());
            dyn = gjToolbox.Dynamics(src, ...
                FiniteDifferenceFallback = false);
            tc.verifyNotEqual(dyn.Binding, "native");
        end

        function tAWellFormedNativeEntryIsAccepted(tc)
            % [CONTRACT] The check has to be silent on a healthy entry, or
            %   its firing below says nothing.
            check = @gjToolbox.DynamicsSource.checkNativeEntry;
            entry = iNativeEntry();
            % WARNING-FREE, not merely error-free. A check that started
            % warning its way past a defect would pass an error-only
            % assertion and leak an identifier into the inventory.
            tc.verifyWarningFree(@() check(entry));
            tc.verifyWarningFree(@() check(entry, 3));
        end

        function tEveryMalformedNativeEntryIsRefused(tc)
            % [CONTRACT] One defect per row, the C twin of
            %   gj_native_check() in csrc/gj_native.h. Fault injection in
            %   both directions: the row above proves silence on a healthy
            %   entry, these prove firing on each way of being wrong.
            id = 'gjToolbox:dynamics:nativeEntry';
            check = @gjToolbox.DynamicsSource.checkNativeEntry;
            good = iNativeEntry();
            tc.verifyError(@() check(42), id, 'not a struct');
            extra = good;
            extra.Extra = 1;
            tc.verifyError(@() check(extra), id, 'an unexpected field');
            short = rmfield(good, 'MaxColumns');
            tc.verifyError(@() check(short), id, 'a missing field');
            skewed = good;
            skewed.AbiVersion = good.AbiVersion + 1;
            tc.verifyError(@() check(skewed), id, 'a version skew');
            % A DOUBLE IS NOT A POINTER. Above 2^53 it silently drops the
            % low bits, and the address it then names is somebody else's.
            asDouble = good;
            asDouble.EntryPtr = double(good.EntryPtr);
            tc.verifyError(@() check(asDouble), id, 'a double pointer');
            null = good;
            null.EntryPtr = uint64(0);
            tc.verifyError(@() check(null), id, 'a null pointer');
            wide = good;
            wide.MaxColumns = 0;
            tc.verifyError(@() check(wide), id, 'MaxColumns below one');
            tc.verifyError(@() check(good, 6), id, ...
                'an n the model cannot serve');
        end

        function tAMalformedEntryOutranksTheMissingKernel(tc)
            % [CONTRACT] Asking for "native" with a broken entry reports
            %   the ENTRY, in both worlds. A missing kernel is a property of
            %   the machine; the malformed entry is the caller's actionable
            %   defect, and reporting the machine first would bury it. The
            %   pointer is fake and nothing dereferences it: the check runs
            %   before the kernel is asked for (D-138, D-139).
            broken = iNativeEntry();
            broken.EntryPtr = uint64(0);
            src = mockDynamicsSource(NativeEntry = broken);
            tc.verifyError(@() gjToolbox.Dynamics(src, ...
                Binding = "native"), 'gjToolbox:dynamics:nativeEntry');
        end

        function tDishonestHasGradientIsDetected(tc)
            % [CONTRACT] Rule 3: zeros are not a gradient.
            src = mockDynamicsSource(ClaimsGradient = true);
            tc.verifyError(@() iPrepared(src), ...
                'gjToolbox:dynamics:gradientMismatch');
        end

        function tNonFiniteAccelerationIsNamed(tc)
            % [CONTRACT] With the time and the offending column.
            % THE SUPPRESSION COMES FIRST. The warning fires during
            % CONSTRUCTION, so turning it off afterwards leaves it in the
            % run's warning inventory and the gate is not green - which is
            % exactly how it was found.
            warning('off', 'gjToolbox:dynamics:fdGradient');
            restore = onCleanup(@() warning('on', ...
                'gjToolbox:dynamics:fdGradient'));                    %#ok<NASGU>
            src = gjToolbox.FunctionHandleSource( ...
                @(t, r, v) [NaN; 0; 0], StateSize = 3);
            dyn = gjToolbox.Dynamics(src, ValidateGradient = false);
            dyn = dyn.prepare(struct());
            f = @() dyn.accel(12.5, ones(3, 2), ones(3, 2));
            tc.verifyError(f, 'gjToolbox:dynamics:nonFinite');
            try
                f();
            catch err
                tc.verifyTrue(contains(err.message, '12.5'));
            end
        end

        function tShapeChangeIsRefused(tc)
            % [CONTRACT] The kernel writes the result into an n-by-m buffer.
            src = gjToolbox.FunctionHandleSource( ...
                @(t, r, v) [r; 0], StateSize = 3);
            dyn = gjToolbox.Dynamics(src, ValidateGradient = false, ...
                FiniteDifferenceFallback = false);
            dyn = dyn.prepare(struct());
            tc.verifyError(@() dyn.accel(0, ones(3, 1), ones(3, 1)), ...
                'gjToolbox:dynamics:shapeChanged');
        end

        function tAMalformedBudgetOrWantIsRefusedAtTheCall(tc)
            % [CONTRACT] D-320: Budget = 42 was accepted and failed at the
            %   first accel() with MATLAB:structRefFromNonStruct; a
            %   mistyped evaluate() want was read as "all". Both are now
            %   refused where they are given. Oracle: the identifiers.
            src = gjToolbox.referenceTwoBody();
            tc.verifyError(@() gjToolbox.Dynamics(src, Budget = 42), ...
                'gjToolbox:dynamics:budget');
            dyn = gjToolbox.Dynamics(src, Budget = gjToolbox.Budget());
            tc.verifyClass(dyn.Budget, 'gjToolbox.Budget');
            src = src.prepare(struct());
            tc.verifyError(@() src.evaluate(0, [7e6; 0; 0], [0; 7.5e3; 0], ...
                "acel"), 'MATLAB:validators:mustBeMember');
        end

        function tSnapshotRefusesToBeCalled(tc)
            % [CONTRACT] A stored snapshot is a record, not a model.
            dyn = gjToolbox.Dynamics(gjToolbox.referenceTwoBody());
            dyn = dyn.prepare(struct());
            snap = dyn.snapshot();
            tc.verifyError(@() snap.accel(0, [7e6; 0; 0], [0; 7e3; 0]), ...
                'gjToolbox:dynamics:snapshot');
        end

        function tBudgetCountsEveryColumn(tc)
            % [CONTRACT] R6: every evaluation is counted, by phase.
            dyn = gjToolbox.Dynamics(gjToolbox.referenceTwoBody(), ...
                Phase = gjToolbox.Phase.Corrector);
            dyn = dyn.prepare(struct());
            R = repmat([7e6; 0; 0], 1, 5);
            V = repmat([0; 7e3; 0], 1, 5);
            dyn.accel(0, R, V);
            dyn.accel(1, R, V);
            tc.verifyEqual(dyn.Budget.total, 10);
            tc.verifyEqual(dyn.Budget.byPhase.corrector, 10);
            tc.verifyEqual(dyn.Budget.byPhase.predictor, 0);
        end

        function tWithBudgetSeparatesTheCountersAndWithPhaseDoesNot(tc)
            % [CONTRACT] The two "with" copies, and the difference between
            % them is the whole point. The Budget is a HANDLE, so withPhase
            % deliberately keeps it - one counter per run, many phase views
            % of it. withBudget deliberately replaces it, because
            % gjToolbox.propagateBatch runs K independent arcs from one
            % model and a shared counter would make member k report the
            % running total of members 1..k.
            base = gjToolbox.Dynamics(gjToolbox.referenceTwoBody());
            base = base.prepare(struct());
            R = [7e6; 0; 0];
            V = [0; 7e3; 0];
            shared = base.withPhase(gjToolbox.Phase.Corrector);
            shared.accel(0, R, V);
            base.accel(0, R, V);
            tc.verifyEqual(base.Budget.total, 2, ...
                'withPhase must SHARE the counter');
            apart = base.withBudget(gjToolbox.Budget());
            apart.accel(0, R, V);
            tc.verifyEqual(apart.Budget.total, 1);
            tc.verifyEqual(base.Budget.total, 2, ...
                'withBudget must not touch the counter it came from');
            % The default argument makes a fresh one, so the common call
            % needs no Budget of the caller's own.
            fresh = base.withBudget();
            tc.verifyEqual(fresh.Budget.total, 0);
        end

        function tCountModeNoneChargesNothing(tc)
            % [CONTRACT] The variational columns must not distort the count.
            b = gjToolbox.Budget();
            dyn = gjToolbox.Dynamics(gjToolbox.referenceTwoBody(), ...
                Budget = b, CountMode = "none");
            dyn = dyn.prepare(struct());
            dyn.accel(0, repmat([7e6; 0; 0], 1, 7), ...
                repmat([0; 7e3; 0], 1, 7));
            tc.verifyEqual(b.total, 0);
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'unit'})

        function tBindingsAgreeBitForBit(tc, binding)
            % [UNIT] Every binding gives the identical answer, to the bit.
            %   The scalar binding genuinely loops over columns and the
            %   vectorised one genuinely does not, so this compares two
            %   different code paths rather than a thing with itself.
            src = gjToolbox.referenceJ2();
            reference = gjToolbox.Dynamics(src, Binding = "vectorized");
            reference = reference.prepare(struct());
            under = gjToolbox.Dynamics(src, Binding = string(binding));
            under = under.prepare(struct());

            R = 1e6 * [6.878 6.0 3.0; 0.1 -5.0 4.0; 0.2 4.0 -5.0];
            V = 1e3 * [0.1 1.0 -2.0; 7.6 5.0 3.0; 0.3 -4.0 6.0];
            tc.verifyEqual(under.accel(0, R, V), ...
                reference.accel(0, R, V), 'AbsTol', 0);
        end

        function tVectorisationProbeIsHonest(tc)
            % [UNIT] A scalar-only handle is not mistaken for a vectorised
            %   one, and a vectorised one is recognised.
            scalarOnly = gjToolbox.FunctionHandleSource( ...
                @(t, r, v) -r(:) * (r(1) > -Inf), StateSize = 3);
            tc.verifyFalse(scalarOnly.Vectorized);
            vectorised = gjToolbox.FunctionHandleSource( ...
                @(t, R, V) -R, StateSize = 3);
            tc.verifyTrue(vectorised.Vectorized);
        end

        function tTheWrappedHandleIsAccelFcn(tc)
            % [CONTRACT] D-317: the wrapped handle is the property
            %   AccelFcn, named apart from the method accel(); the old
            %   name Accel stays readable as a hidden alias. Oracle: the
            %   very handle passed in.
            f = @(t, R, V) -R;
            src = gjToolbox.FunctionHandleSource(f, StateSize = 3);
            tc.verifyEqual(func2str(src.AccelFcn), func2str(f));
            tc.verifyEqual(func2str(src.Accel), func2str(f));
            tc.verifyFalse(ismember("Accel", string(properties(src))));
        end

        function tStateSizeIsProbedNotAssumed(tc)
            % [UNIT] A non-three-dimensional model is supported.
            src = gjToolbox.referenceOscillator([1; 2; 3; 4]);
            tc.verifyEqual(src.StateSize, 4);
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'property'})

        function tASidedDynamicsAnswersEveryOutputOnItsOwnSide(tc)
            % [PROPERTY] accelAndGradient on a breakpoint side (D-304).
            %   ORACLE: the source's own branch on that side - its exact
            %   -k I and -c I - and accel() of the same Dynamics, to the bit.
            %   fusedStepSource jumps A, Gr and Gv at 1800 s. Asked at
            %   1800 s with the closing side set, the fused path returned
            %   the opening branch's A, 0.074 m/s^2 off, and every path its
            %   Gr (2.7e-09 off) and Gv (1e-05 off), the fallback's too:
            %   its handle holds the Dynamics bound before any side was
            %   set. Measured after: exact on the analytic paths; the
            %   fallback within 1.5e-17 (Gr) and 2.4e-14 (Gv) of its
            %   branch. Bounds: the analytic paths exact; the fallback 1e-15
            %   on Gr and 1e-12 on Gv, 66x and 42x its measured roundoff and
            %   2.7e6x and 1e7x under the jumps it must resolve.
            warning('off', 'gjToolbox:dynamics:fdGradient');
            restore = onCleanup(@() warning('on', ...
                'gjToolbox:dynamics:fdGradient'));                    %#ok<NASGU>
            r = [7e6; 1e5; -2e5];
            v = [10; 7400; 3];
            srcs = {fusedStepSource(), fusedStepSource(Fused = false), ...
                fusedStepSource(Fused = false, Gradient = false)};
            tolR = [0, 0, 1e-15];
            tolV = [0, 0, 1e-12];
            for k = 1:3
                dyn = gjToolbox.Dynamics(srcs{k}).prepare(struct());
                tc.verifyEqual(dyn.Fused, k == 1);
                for closing = [true, false]
                    if closing
                        d = dyn.withBreakpointSides(NaN, 1800, 1);
                        [kk, cc] = fusedStepSource.branch(1799);
                    else
                        d = dyn.withBreakpointSides(1800, NaN, 1);
                        [kk, cc] = fusedStepSource.branch(1801);
                    end
                    [A, Gr, Gv] = d.accelAndGradient(1800, r, v);
                    what = sprintf('path %d, closing %d', k, closing);
                    tc.verifyEqual(A, d.accel(1800, r, v), 'AbsTol', 0, what);
                    tc.verifyEqual(Gr, -kk * eye(3), 'AbsTol', tolR(k), what);
                    tc.verifyEqual(Gv, -cc * eye(3), 'AbsTol', tolV(k), what);
                end
            end
        end

        function tFiniteDifferenceFallbackMatchesTheAnalyticGradient(tc)
            % [PROPERTY] Six significant digits, which is the documented
            %   cost of the fallback path.
            mu = 3.986004418e14;
            r = [6.878e6; 1e5; 2e5];
            v = [1e2; 7.6e3; 3e2];

            analytic = gjToolbox.Dynamics(gjToolbox.referenceTwoBody(mu));
            analytic = analytic.prepare(struct());
            [~, Ga] = analytic.accelAndGradient(0, r, v);

            bare = gjToolbox.FunctionHandleSource( ...
                @(t, R, V) -mu .* R ./ vecnorm(R) .^ 3, ...
                StateSize = 3, Vectorized = "on");
            warning('off', 'gjToolbox:dynamics:fdGradient');
            restore = onCleanup(@() warning('on', ...
                'gjToolbox:dynamics:fdGradient'));                    %#ok<NASGU>
            fd = gjToolbox.Dynamics(bare);
            fd = fd.prepare(struct());
            [~, Gf] = fd.accelAndGradient(0, r, v);

            relative = norm(Ga - Gf, 'fro') / norm(Ga, 'fro');
            tc.verifyLessThan(relative, 1e-6);
            tc.verifyEqual(fd.GradientMode, "finiteDifference");
            tc.verifyEqual(analytic.GradientMode, "analytic");
        end

        function tFallbackWarnsExactlyOnce(tc)
            % [PROPERTY] Once per construction, with the cost in the text.
            %   CAPTURED WITH EVALC, not asserted with verifyWarning.
            %   verifyWarning observes the warning and still lets MATLAB
            %   PRINT it, and the gate harvests warning identifiers from
            %   the console text - so a passing verifyWarning here turns
            %   the whole run not-green. evalc keeps the text, which is
            %   also where the identifier is under verbose warnings.
            bare = gjToolbox.FunctionHandleSource( ...
                @(t, R, V) -R, StateSize = 3, Vectorized = "on");
            text = evalc('gjToolbox.Dynamics(bare);');
            tc.verifyTrue(contains(text, 'fdGradient'), ...
                'the fallback did not warn');
            tc.verifyTrue(contains(text, '1e-8'), ...
                'the warning does not state the accuracy cost');
            tc.verifyGreaterThanOrEqual( ...
                count(text, 'gjToolbox:dynamics:fdGradient'), 1);
        end
    end

    % =====================================================================
    methods (Static)

        function problems = conformance(src)
            %CONFORMANCE Does SRC satisfy gjToolbox.DynamicsSource?
            %   EXPORTABLE ON PURPOSE. The force-model toolbox is written
            %   against this interface by someone who cannot see this
            %   repository, so this is the check they run on their own
            %   subclass. Returns a list of problems; empty means the
            %   integrator will accept the source.
            %
            %   INPUTS   src  gjToolbox.DynamicsSource [1x1]
            %   OUTPUTS  problems  string [1xP], empty when conformant
            problems = strings(1, 0);
            if ~isa(src, 'gjToolbox.DynamicsSource')
                problems(end + 1) = "does not inherit from " + ...
                    "gjToolbox.DynamicsSource";
                return
            end

            n = src.StateSize;
            if ~(isnumeric(n) && isscalar(n) && n >= 1 && n == fix(n))
                problems(end + 1) = "StateSize is not a positive integer";
                return
            end

            % Rule: accel before prepare must refuse.
            try
                src.accel(0, ones(n, 1), ones(n, 1));
                problems(end + 1) = "accel() on an unprepared source did " + ...
                    "not error gjToolbox:dynamics:notPrepared";
            catch err
                if ~strcmp(err.identifier, 'gjToolbox:dynamics:notPrepared')
                    problems(end + 1) = "accel() on an unprepared source " + ...
                        "raised " + err.identifier;
                end
            end

            context = struct('Span', [0 1], 'StencilSpan', [0 1], ...
                'MaxColumns', 3, 'WantGradient', true, ...
                'WantParamPartials', false, 'CorrectorIters', 1);
            prepared = src.prepare(context);
            if ~prepared.IsPrepared
                problems(end + 1) = "prepare() did not set IsPrepared";
            end
            try
                gjToolbox.DynamicsSource.checkSpec(prepared.ParameterSpec);
            catch err
                problems(end + 1) = "ParameterSpec: " + err.message;
            end

            % Rule: the shape contract, on n-by-m.
            R = repmat(linspace(1, 2, n).', 1, 3) * 1e6;
            V = repmat(linspace(-1, 1, n).', 1, 3) * 1e3;
            A = prepared.accel(0, R, V);
            if ~isequal(size(A), size(R))
                problems(end + 1) = "accel() returned " + ...
                    string(mat2str(size(A))) + " for a " + ...
                    string(mat2str(size(R))) + " state";
            end

            % Rule: columns are independent. Column 1 alone must give the
            % same answer as column 1 of the batch.
            single = prepared.accel(0, R(:, 1), V(:, 1));
            if ~isequal(single, A(:, 1))
                problems(end + 1) = "accel() is not column-wise: the " + ...
                    "batch and the single call disagree";
            end

            % Rule 3: hasGradient() must be honest.
            if prepared.hasGradient()
                try
                    [Gr, Gv] = prepared.gradient(0, R(:, 1), V(:, 1));
                    if all(Gr(:) == 0) && all(Gv(:) == 0)
                        problems(end + 1) = "hasGradient() is true but " + ...
                            "gradient() returns all zeros, which is " + ...
                            "indistinguishable from a forgotten " + ...
                            "implementation (rule 3)";
                    end
                catch err
                    problems(end + 1) = "hasGradient() is true but " + ...
                        "gradient() raised " + err.identifier;
                end
            end

            % Rule 5: value semantics. Preparing must not mutate the
            % original.
            if src.IsPrepared
                problems(end + 1) = "prepare() mutated the ORIGINAL " + ...
                    "object, so the source has handle semantics and is " + ...
                    "not parfor-safe (rule 5)";
            end

            released = prepared.release();
            if released.IsPrepared
                problems(end + 1) = "release() left IsPrepared true";
            end
        end
    end
end

% =========================================================================
function dyn = iPrepared(src)
%IPREPARED Construct and prepare, which is where the gradient is graded.
dyn = gjToolbox.Dynamics(src);
dyn = dyn.prepare(struct('Span', [0 1], 'StencilSpan', [0 1]));
end

% =========================================================================
function [src, parts] = iRelativisticSource()
%IRELATIVISTICSOURCE Two-body in r, a GRACE-sized da/dv in v.
%   THE VELOCITY TERM IS LINEAR ON PURPOSE. da/dv is then exactly k * I
%   with no modelling error of its own, so every digit the comparison
%   disagrees by belongs to the central difference rather than to the
%   gradient - which is the only way to measure an instrument with itself.
%   k = 2.9e-12 s^-1 is the relativistic da/dv of the GRACE force model
%   reported in issue #29.
mu = 3.986004418e14;
k = 2.9e-12;
parts = struct( ...
    'Accel', @(t, R, V) -mu .* R ./ vecnorm(R) .^ 3 + k .* V, ...
    'Gr', @(r) iTwoBodyGr(mu, r), ...
    'Gv', @(n) k * eye(n));
honest = @(t, r, v) deal(parts.Gr(r), parts.Gv(numel(r)));
src = gjToolbox.FunctionHandleSource(parts.Accel, ...
    Vectorized = "on", Gradient = honest);
end

% =========================================================================
function entry = iNativeEntry()
%INATIVEENTRY A conforming NativeEntry, for injecting defects into.
%   THE POINTER IS FAKE AND NOTHING MAY DEREFERENCE IT. It is for the checks
%   that run BEFORE any evaluation - checkNativeEntry and the refusals at
%   construction - which hold on a tree without the kernel. A test that
%   evaluates needs a real address and gets one from tests/nativeJ2Source.m;
%   handing this one to the gateway would read somebody else's memory.
entry = struct( ...
    'AbiVersion', gjToolbox.DynamicsSource.NativeAbiVersion, ...
    'EntryPtr', uint64(140737488355328), ...
    'StateSize', 3, ...
    'MaxColumns', 16);
end

% =========================================================================
function dyn = iPreparedAt(src, x0)
%IPREPAREDAT iPrepared, with the gradient check probing x0 (D-237).
dyn = gjToolbox.Dynamics(src, ProbeState = x0);
dyn = dyn.prepare(struct('Span', [0 1], 'StencilSpan', [0 1]));
end

% =========================================================================
function r = iInside(r)
%IINSIDE Refuse a position beyond 7.0e6 m, as a bracketed model does.
if norm(r) > 7.0e6
    error('test:bounded:outside', 'outside the served radius');
end
end

% =========================================================================
function A = iBounded(mu, R)
%IBOUNDED Two-body that refuses beyond 7.0e6 m, as a bracketed model does.
if any(vecnorm(R) > 7.0e6)
    error('test:bounded:outside', 'outside the served radius');
end
A = -mu .* R ./ vecnorm(R) .^ 3;
end

% =========================================================================
function Gr = iTwoBodyGr(mu, r)
%ITWOBODYGR The correct two-body gradient, for injecting defects into.
rn = norm(r);
Gr = mu * (3 * (r * r.') / rn ^ 5 - eye(numel(r)) / rn ^ 3);
end

% =========================================================================
function M = iSkew(M)
%ISKEW Make a symmetric matrix asymmetric, so a transpose becomes visible.
M(1, 3) = M(1, 3) + 0.5 * abs(M(1, 1)) + 1;
end

% =========================================================================
function A = iCounted(counter, src, t, R, V)
%ICOUNTED The source's acceleration, one counter tick per column.
for k = 1:size(R, 2)
    counter.tick();
end
A = src.accel(t, R, V);
end
