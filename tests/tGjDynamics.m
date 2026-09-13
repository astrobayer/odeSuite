classdef tGjDynamics < matlab.unittest.TestCase
%TGJDYNAMICS Tests for the L3.1 dynamics interface, adapter and harness.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    a mathematical identity that must hold for all inputs
%     [CONTRACT]    the documented interface: shapes, identifiers, counts
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [PERF]        cost, in force evaluations first and seconds second
%     [REGRESSION]  frozen fixture comparison
%   The non-monotonic-call proof and the mismatched-Id rejection of the L3.1
%   prompt need the kernel and the Solution; they are asserted at L4/L6
%   (handover D-38, section 5c).

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 09:30 UTC by Claude Fable 5.1 (Anthropic).

    properties
        Grid
        Probe
    end

    methods (TestClassSetup)
        function addRepoToPath(tc)
            root = fileparts(fileparts(mfilename('fullpath')));
            tc.applyFixture(matlab.unittest.fixtures.PathFixture( ...
                {fullfile(root, 'toolbox'), fullfile(root, 'tools'), ...
                 fullfile(root, 'tests')}));
            tc.Grid = gjToolbox.Grid(0, 5, 17280);
            tc.Probe = struct('t', 100, 'r', [7e6; 1e5; -2e5], 'v', [10; 7.5e3; 20]);
        end
    end

    methods (Access = private)
        function ctx = context(tc, varargin)
            ctx = gjToolbox.DynamicsSource.context(tc.Grid, 'StateSize', 3, ...
                'ProbeState', tc.Probe, varargin{:});
        end
        function dyn = quiet(tc, fcn)
            % construct a Dynamics whose fdGradient warning is expected
            dyn = tc.verifyWarning(fcn, 'gjToolbox:dynamics:fdGradient');
        end
    end

    methods (Test, TestTags = {'contract'})

        function tConformingSourcePassesTheHarness(tc)
            % [CONTRACT] The reference source passes every check, with and
            % without bucketed parameters; the harness returns one row per
            % documented check.
            [ok, rep] = gjToolbox.checkSource(gjTestSupport.OscillatorSource(), ...
                tc.context());
            tc.verifyTrue(ok, strjoin(rep.Detail(~rep.Passed), '; '));
            tc.verifyEqual(rep.Check.', ["value class", "no handle state", ...
                "unprepared", "prepare copy", "parameter spec", "breakpoints", ...
                "accel shape", "repeatable", "gradient honesty", "param columns", ...
                "needsRestart", "release"]);
            src = gjTestSupport.OscillatorSource(BucketSeconds = 900, ...
                Breakpoints = [3600 7200], ...
                BreakpointKinds = ["discontinuity" "marker"]);
            [ok, rep] = gjToolbox.checkSource(src, tc.context());
            tc.verifyTrue(ok, strjoin(rep.Detail(~rep.Passed), '; '));
        end

        function tHarnessFiresOnEachPlantedDefect(tc)
            % [CONTRACT] Fault injection: every check fires on the defect it
            % exists for (an instrument that cannot fail is not evidence).
            ctx = tc.context();
            mk = @(varargin) gjTestSupport.OscillatorSource(varargin{:});
            cases = { ...
                mk('Gradient', "zeros"),                   "gradient honesty"; ...
                mk('Gradient', "sign"),                    "gradient honesty"; ...
                mk('Gradient', "transpose"),               "gradient honesty"; ...
                mk('Gradient', "allColumns", ...
                   'BucketSeconds', 900),                  "param columns"; ...
                mk('Cursor', true),                        "repeatable"; ...
                mk('Breakpoints', 3601),                   "breakpoints"; ...
                gjTestSupport.RecordingSource( ...
                    gjTestSupport.CallLog()),              "no handle state"};
            for k = 1:size(cases, 1)
                [ok, rep] = gjToolbox.checkSource(cases{k, 1}, ctx);
                tc.verifyFalse(ok, cases{k, 2});
                tc.verifyTrue(any(rep.Check(~rep.Passed) == cases{k, 2}), ...
                    sprintf('%s: failing checks were %s', cases{k, 2}, ...
                    strjoin(rep.Check(~rep.Passed), ', ')));
            end
            % the one the harness cannot see from outside: hasGradient
            % false but gradient returning zeros is caught as "honesty"
            tc.verifyError(@() gjToolbox.checkSource(struct(), ctx), ...
                'gjToolbox:checkSource:notASource');
            noProbe = gjToolbox.DynamicsSource.context(tc.Grid);
            tc.verifyError(@() gjToolbox.checkSource( ...
                gjTestSupport.OscillatorSource(), noProbe), ...
                'gjToolbox:checkSource:noProbe');
        end

        function tLifecycleIsEnforced(tc)
            % [CONTRACT] prepare exactly once before any accel; accel on an
            % unprepared adapter errors; release runs under onCleanup even
            % when the run throws; accel after release errors again.
            log = gjTestSupport.CallLog();
            dyn = tc.quiet(@() gjToolbox.Dynamics(gjTestSupport.RecordingSource(log)));
            r = tc.Probe.r; v = tc.Probe.v;
            tc.verifyError(@() dyn.accel(0, r, v), 'gjToolbox:dynamics:notPrepared');
            tc.verifyError(@() dyn.gradient(0, r, v), 'gjToolbox:dynamics:notPrepared');
            tc.verifyError(@() dyn.evaluate(0, r, v, [true false false]), ...
                'gjToolbox:dynamics:notPrepared');
            tc.verifyEqual(log.Prepared, 0);
            function run()
                dyn.prepare(tc.context());
                guard = onCleanup(@() dyn.release());               %#ok<NASGU>
                dyn.accel(0, r, v);
                error('tGjDynamics:injected', 'the run throws mid-arc');
            end
            tc.verifyError(@run, 'tGjDynamics:injected');
            tc.verifyEqual(log.Prepared, 1);
            tc.verifyEqual(log.Released, 1);
            tc.verifyFalse(dyn.IsPrepared);
            tc.verifyEqual(log.T, 0);
            tc.verifyError(@() dyn.accel(0, r, v), 'gjToolbox:dynamics:notPrepared');
        end

        function tParameterCountFollowsTheArc(tc)
            % [CONTRACT] The SAME object materialises 288 parameters over a
            % day and 8640 over 30 days; the spec carries five fields and
            % half-open windows; global parameters are never active.
            src = gjTestSupport.OscillatorSource(BucketSeconds = 900);
            day = gjToolbox.Grid(0, 5, 17280);
            month = gjToolbox.Grid(0, 5, 30 * 17280);
            p1 = src.prepare(gjToolbox.DynamicsSource.context(day, StateSize = 3));
            p30 = src.prepare(gjToolbox.DynamicsSource.context(month, StateSize = 3));
            tc.verifyEqual(p1.ParameterSpec.Count, 288);
            tc.verifyEqual(p30.ParameterSpec.Count, 8640);
            tc.verifyFalse(src.IsPrepared);
            tc.verifyEqual(sort(fieldnames(p1.ParameterSpec)), ...
                sort({'Count'; 'ActiveFrom'; 'ActiveTo'; 'Id'; 'Meta'}));
            tc.verifyEqual(p1.ParameterSpec.Meta.names(4), "emp4");
            active = gjToolbox.DynamicsSource.activeAt(p1.ParameterSpec, 900);
            tc.verifyEqual(find(active), 4:6);              % bucket 2, half-open
            spec = gjToolbox.DynamicsSource.parameterSpec([-Inf 0], [Inf 900], "x");
            tc.verifyEqual(gjToolbox.DynamicsSource.isGlobal(spec), [true false]);
            tc.verifyEqual(gjToolbox.DynamicsSource.activeAt(spec, 10), [false true]);
        end

        function tUnavailableSpanOrOffNodeFailsAtPrepare(tc)
            % [CONTRACT] A source that cannot serve the stencil span, or
            % off-node evaluations, refuses at prepare with the convention
            % identifiers (D-39), never on the first step.
            dyn = gjToolbox.Dynamics(gjTestSupport.OscillatorSource(ValidUntil = 3600));
            tc.verifyError(@() dyn.prepare(tc.context()), ...
                'gjToolbox:dynamics:spanUnavailable');
            tc.verifyFalse(dyn.IsPrepared);
            dyn = gjToolbox.Dynamics( ...
                gjTestSupport.OscillatorSource(RefuseOffNode = true));
            tc.verifyError(@() dyn.prepare(tc.context(OffNodeEvaluations = true)), ...
                'gjToolbox:dynamics:offNodeUnsupported');
            dyn.prepare(tc.context());                       % nodes only: fine
            tc.verifyTrue(dyn.IsPrepared);
        end

        function tShapeAndFiniteValidation(tc)
            % [CONTRACT] shapeChanged on a wrong n, a V that disagrees, and
            % a source returning the wrong size; nonFinite names t and the
            % offending column.
            log = gjTestSupport.CallLog();
            dyn = tc.quiet(@() gjToolbox.Dynamics( ...
                gjTestSupport.RecordingSource(log, NanColumn = 2)));
            dyn.prepare(tc.context());
            r = tc.Probe.r; v = tc.Probe.v;
            id = 'gjToolbox:dynamics:shapeChanged';
            tc.verifyError(@() dyn.accel(0, [r; 1], [v; 1]), id);
            tc.verifyError(@() dyn.accel(0, r, [v v]), id);
            tc.verifyEqual(dyn.accel(0, r, v), zeros(3, 1));  % one column: finite
            e = iCatch(@() dyn.accel(12.5, [r r r], [v v v]));
            tc.verifyEqual(e.identifier, 'gjToolbox:dynamics:nonFinite');
            tc.verifySubstring(e.message, '12.5');
            tc.verifySubstring(e.message, 'column 2');
            bad = tc.quiet(@() gjToolbox.Dynamics(@(t, r, v) [r; 0], ...
                Binding = "vectorized"));
            bad.prepare(tc.context());
            tc.verifyError(@() bad.accel(0, r, v), id);
        end

        function tBudgetCountsColumnsAndFiniteDifferences(tc)
            % [CONTRACT] m columns count as m in the named phase; a
            % finite-difference gradient costs exactly 4n; an analytic one
            % costs nothing.
            b = gjToolbox.Budget();
            dyn = tc.quiet(@() gjToolbox.Dynamics( ...
                gjTestSupport.OscillatorSource(Gradient = "none"), Budget = b));
            dyn.prepare(tc.context());
            r = tc.Probe.r; v = tc.Probe.v;
            dyn.accel(0, [r r r r], [v v v v], gjToolbox.Phase.Predictor);
            tc.verifyEqual(b.byPhase.predictor, 4);
            dyn.gradient(0, r, v, gjToolbox.Phase.Corrector);
            tc.verifyEqual(b.byPhase.corrector, 12);
            tc.verifyEqual(b.total, 16);
            b2 = gjToolbox.Budget();
            dyn2 = gjToolbox.Dynamics(gjTestSupport.OscillatorSource(), Budget = b2);
            dyn2.prepare(tc.context());
            dyn2.gradient(0, r, v);
            tc.verifyEqual(b2.total, 0);
            dyn2.evaluate(0, [r r], [v v], [true true false], "startup");
            tc.verifyEqual(b2.byPhase.startup, 2);
        end

        function tEagerValidationCatchesSignAndTranspose(tc)
            % [CONTRACT] With a ProbeState, prepare compares a declared
            % gradient against central differences: a sign error, a
            % transpose and a zero gradient are refused; the true gradient
            % passes; without a probe no check runs (documented).
            for mode = ["sign", "transpose", "zeros"]
                dyn = gjToolbox.Dynamics( ...
                    gjTestSupport.OscillatorSource(Gradient = mode));
                tc.verifyError(@() dyn.prepare(tc.context()), ...
                    'gjToolbox:dynamics:gradientMismatch', mode);
            end
            dyn = gjToolbox.Dynamics(gjTestSupport.OscillatorSource());
            dyn.prepare(tc.context());
            tc.verifyTrue(dyn.IsPrepared);
            dyn = gjToolbox.Dynamics(gjTestSupport.OscillatorSource(Gradient = "sign"));
            dyn.prepare(gjToolbox.DynamicsSource.context(tc.Grid, StateSize = 3));
            tc.verifyTrue(dyn.IsPrepared);
        end

        function tParamColumnsMismatchIsRefused(tc)
            % [CONTRACT] Gp must carry the active columns only (D-37 I1).
            src = gjTestSupport.OscillatorSource(Gradient = "allColumns", ...
                BucketSeconds = 900);
            dyn = gjToolbox.Dynamics(src);
            dyn.prepare(tc.context());
            tc.verifyError(@() dyn.gradient(100, tc.Probe.r, tc.Probe.v), ...
                'gjToolbox:dynamics:paramColumns');
            good = gjToolbox.Dynamics( ...
                gjTestSupport.OscillatorSource(BucketSeconds = 900));
            good.prepare(tc.context());
            [~, ~, Gp] = good.gradient(1000, tc.Probe.r, tc.Probe.v);
            tc.verifySize(Gp, [3 3]);
            tc.verifyEqual(Gp, eye(3));
        end

        function tBindingIsResolvedOnceAndValidated(tc)
            % [CONTRACT] "auto" resolves from the source; "scalar" is for
            % handles only; unknown names and non-sources are refused.
            d = gjToolbox.Dynamics(gjTestSupport.OscillatorSource());
            tc.verifyEqual(d.Binding, "vectorized");
            d = tc.quiet(@() gjToolbox.Dynamics(@(t, r, v) -r));
            tc.verifyEqual(d.Binding, "scalar");
            d = tc.quiet(@() gjToolbox.Dynamics( ...
                gjToolbox.FunctionHandleSource(@(t, r, v) -r, Vectorized = true)));
            tc.verifyEqual(d.Binding, "vectorized");
            tc.verifyError(@() gjToolbox.Dynamics(gjTestSupport.OscillatorSource(), ...
                Binding = "scalar"), 'gjToolbox:dynamics:binding');
            tc.verifyError(@() gjToolbox.Dynamics(gjTestSupport.OscillatorSource(), ...
                Binding = "fortran"), 'gjToolbox:dynamics:binding');
            vid = 'gjToolbox:validator:dynamics';
            tc.verifyError(@() gjToolbox.Dynamics("kepler"), vid);
            tc.verifyError(@() gjToolbox.Dynamics(struct()), vid);
            % the L0 validator now runs its strict branch
            tc.verifyError(@() gjToolbox.mustBeDynamics(@(t, r, v) -r), ...
                'gjToolbox:validator:dynamics');
            gjToolbox.mustBeDynamics(d);
        end

        function tEveryDocumentedErrorIdentifierExists(tc)
            % [CONTRACT] Per file: every identifier raised is documented in
            % that file; every identifier documented is raised somewhere in
            % the toolbox or the test doubles (the two D-39 conventions).
            root = fileparts(fileparts(mfilename('fullpath')));
            files = ["DynamicsSource", "Dynamics", "FunctionHandleSource", ...
                "checkSource"];
            pat = 'gjToolbox:(dynamics|checkSource|validator):[a-zA-Z]\w*';
            everywhere = strings(0, 1);
            all = [dir(fullfile(root, 'toolbox', '+gjToolbox', '*.m')); ...
                   dir(fullfile(root, 'tests', '+gjTestSupport', '*.m'))];
            for k = 1:numel(all)
                lines = readlines(fullfile(all(k).folder, all(k).name));
                code = lines(~startsWith(strtrim(lines), "%"));
                everywhere = [everywhere; string(regexp(strjoin(code, newline), ...
                    pat, 'match')).'];                                %#ok<AGROW>
            end
            for f = files
                file = fullfile(root, 'toolbox', '+gjToolbox', f + ".m");
                lines = readlines(file);
                [~, ~, block] = gjToolboxBuild.helpBlock(file);
                documented = unique(string(regexp(strjoin(block, newline), pat, ...
                    'match')));
                code = lines(~startsWith(strtrim(lines), "%"));
                thrown = unique(string(regexp(strjoin(code, newline), pat, 'match')));
                tc.verifyEmpty(setdiff(thrown, documented), ...
                    f + ": raised but undocumented");
                tc.verifyEmpty(setdiff(documented, everywhere), ...
                    f + ": documented, never raised");
            end
        end

    end

    methods (Test, TestTags = {'unit'})

        function tBindingModesAgreeBitwise(tc)
            % [UNIT] A column-safe handle through the scalar loop and the
            % vectorized path gives the same n-by-m result bitwise; fused
            % evaluate equals accel + gradient bitwise.
            mu = 3.986004418e14;
            f = @(t, r, v) -mu * r ./ vecnorm(r).^3;
            g = @(t, r, v) iKeplerGradient(mu, r);
            s = gjToolbox.FunctionHandleSource(f, Gradient = g, Vectorized = false);
            vec = gjToolbox.FunctionHandleSource(f, Gradient = g, Vectorized = true);
            R = [tc.Probe.r, 1.1 * tc.Probe.r, [1e7; 2e6; 3e6]];
            V = [tc.Probe.v, tc.Probe.v, [0; 0; 7e3]];
            ds = gjToolbox.Dynamics(s); ds.prepare(tc.context());
            dv = gjToolbox.Dynamics(vec); dv.prepare(tc.context());
            dm = gjToolbox.Dynamics(vec, Binding = "mex"); dm.prepare(tc.context());
            As = ds.accel(0, R, V); Av = dv.accel(0, R, V); Am = dm.accel(0, R, V);
            tc.verifyEqual(As, Av);
            tc.verifyEqual(Am, Av);
            [A, Gr, Gv, Gp] = dv.evaluate(0, R, V, [true true true]);
            [Gr2, Gv2, Gp2] = dv.gradient(0, R(:, 1), V(:, 1));
            tc.verifyEqual(A, Av);
            tc.verifyEqual(Gr, Gr2); tc.verifyEqual(Gv, Gv2); tc.verifyEqual(Gp, Gp2);
            [A, Gr, Gv, Gp] = dv.evaluate(0, R, V, [true false false]);
            tc.verifyEqual(A, Av);
            tc.verifyEmpty(Gr); tc.verifyEmpty(Gv); tc.verifyEmpty(Gp);
        end

        function tFunctionHandleSourceBasics(tc)
            % [UNIT] State size from the context, honest hasGradient, an
            % empty parameter spec, Gp with zero columns.
            s = gjToolbox.FunctionHandleSource(@(t, r, v) -r);
            tc.verifyEmpty(s.StateSize);
            tc.verifyFalse(s.hasGradient());
            tc.verifyFalse(s.isVectorized());
            p = s.prepare(tc.context());
            tc.verifyEqual(p.StateSize, 3);
            tc.verifyEqual(p.ParameterSpec.Count, 0);
            tc.verifyError(@() p.gradient(0, tc.Probe.r, tc.Probe.v), ...
                'gjToolbox:dynamics:noGradient');
            g = gjToolbox.FunctionHandleSource(@(t, r, v) -r, ...
                Gradient = @(t, r, v) deal(-eye(3), zeros(3)), StateSize = 3);
            tc.verifyTrue(g.hasGradient());
            [Gr, Gv, Gp] = g.gradient(0, tc.Probe.r, tc.Probe.v);
            tc.verifyEqual(Gr, -eye(3)); tc.verifyEqual(Gv, zeros(3));
            tc.verifySize(Gp, [3 0]);
            tc.verifyError(@() gjToolbox.FunctionHandleSource(@(t) t), ...
                'gjToolbox:validator:finiteHandle');
            tc.verifyError(@() gjToolbox.FunctionHandleSource(@(t, r, v) -r, ...
                Gradient = @(r) r), 'gjToolbox:validator:finiteHandle');
        end

        function tContextAndParameterSpecValidation(tc)
            % [UNIT] The two builders refuse what the interface forbids.
            tc.verifyError(@() gjToolbox.DynamicsSource.context(tc.Grid, ...
                StencilSpan = [0 100]), 'gjToolbox:dynamics:context');
            tc.verifyError(@() gjToolbox.DynamicsSource.context(tc.Grid, ...
                ProbeState = struct('r', 1)), 'gjToolbox:dynamics:context');
            ctx = gjToolbox.DynamicsSource.context(tc.Grid, StencilSpan = [-100 86400]);
            tc.verifyEqual(ctx.StencilSpan, [-100 86400]);
            tc.verifyEqual(ctx.Span, [0 86400]);
            tc.verifyEqual(ctx.Epoch, tc.Grid.Epoch);
            ps = @gjToolbox.DynamicsSource.parameterSpec;
            pid = 'gjToolbox:dynamics:parameterSpec';
            tc.verifyError(@() ps([0 1], 1, "x"), pid);
            tc.verifyError(@() ps(5, 1, "x"), pid);
            tc.verifyError(@() ps(NaN, 1, "x"), pid);
        end

        function tAdapterPassesTimesThroughInOrder(tc)
            % [UNIT] The adapter neither reorders nor caches: repeated and
            % backward times reach the source exactly as asked, with the
            % column counts. (That the KERNEL makes such calls is asserted
            % at L4 - D-38.)
            log = gjTestSupport.CallLog();
            dyn = tc.quiet(@() gjToolbox.Dynamics(gjTestSupport.RecordingSource(log)));
            dyn.prepare(tc.context());
            r = tc.Probe.r; v = tc.Probe.v;
            for t = [0 5 5 3 5]
                dyn.accel(t, [r r], [v v]);
            end
            tc.verifyEqual(log.T.', [0 5 5 3 5]);
            tc.verifyEqual(log.Columns.', [2 2 2 2 2]);
            tc.verifyEqual(dyn.Budget.total, 10);
            tc.verifyFalse(dyn.needsRestart(0, r, v));
            rs = gjToolbox.Dynamics(gjTestSupport.OscillatorSource(RestartAt = 50));
            rs.prepare(tc.context());
            tc.verifyFalse(rs.needsRestart(49, r, v));
            tc.verifyTrue(rs.needsRestart(50, r, v));
            tc.verifyEqual(rs.BreakpointKinds, strings(1, 0));
            bk = gjToolbox.Dynamics( ...
                gjTestSupport.OscillatorSource(Breakpoints = [100 200]));
            bk.prepare(tc.context());
            tc.verifyEqual(bk.BreakpointKinds, ["discontinuity" "discontinuity"]);
        end

    end

    methods (Test, TestTags = {'property'})

        function tFiniteDifferenceMatchesAnalyticGradient(tc)
            % [PROPERTY] The fallback reproduces the analytic Kepler
            % gradient to 6 significant digits (the L3.1 prompt's figure;
            % the cbrt(eps) central difference is good to ~1e-10 here).
            mu = 3.986004418e14;
            f = @(t, r, v) -mu * r ./ vecnorm(r).^3;
            g = @(t, r, v) iKeplerGradient(mu, r);
            fd = tc.quiet(@() gjToolbox.Dynamics(gjToolbox.FunctionHandleSource(f)));
            an = gjToolbox.Dynamics(gjToolbox.FunctionHandleSource(f, Gradient = g));
            fd.prepare(tc.context()); an.prepare(tc.context());
            for r = {[7e6; 0; 0], [7e6; 1e6; -2e6], [-1e7; 3e6; 5e6]}
                [Gf, Gvf] = fd.gradient(0, r{1}, tc.Probe.v);
                [Ga, Gva] = an.gradient(0, r{1}, tc.Probe.v);
                tc.verifyEqual(Gf, Ga, 'RelTol', 1e-6);
                tc.verifyEqual(Gvf, zeros(3), 'AbsTol', 1e-6 * norm(Ga));
            end
        end

    end

    methods (Test, TestTags = {'perf'})

        function tDispatchOverheadIsSmall(tc)
            % [PERF] Cost of the BOUND caller (what the stepping loop uses)
            % over the raw handle for a ~30 us model, every binding mode:
            % the prompt asks for < 5 %, budget 1.05. Median of 15 repeats
            % of 200 calls, both sides timed in the same repeat (a ratio on
            % one machine, VALIDATION_GUIDE Part 4). The validated method
            % path is measured and printed as well, not gated: its cost is
            % the reason the loop does not use it (section 5c).
            f = @(t, r, v) iBusy(r);
            R = tc.Probe.r; V = tc.Probe.v;
            vec = gjToolbox.FunctionHandleSource(f, Vectorized = true);
            col = gjToolbox.FunctionHandleSource(f, Vectorized = false);
            modes = {vec, "vectorized"; col, "scalar"; vec, "mex"};
            for k = 1:size(modes, 1)
                dyn = tc.quiet(@() gjToolbox.Dynamics(modes{k, 1}, ...
                    Binding = modes{k, 2}));
                dyn.prepare(tc.context());
                bound = dyn.Bound.accel;
                rb = zeros(1, 15); rm = zeros(1, 15); us = zeros(1, 15);
                for rep = 1:15
                    t0 = tic; for j = 1:200, f(0, R, V); end; raw = toc(t0);
                    t0 = tic; for j = 1:200, bound(0, R, V); end; viaB = toc(t0);
                    t0 = tic; for j = 1:200, dyn.accel(0, R, V, 2); end; viaM = toc(t0);
                    rb(rep) = viaB / raw; rm(rep) = viaM / raw;
                    us(rep) = 1e6 * raw / 200;
                end
                fprintf(['    gjToolbox.Dynamics %s: bound caller %+.1f %%, ' ...
                    'validated method %+.1f %% over a %.0f us model ' ...
                    '(%.2f us per call)\n'], ...
                    modes{k, 2}, 100 * (median(rb) - 1), 100 * (median(rm) - 1), ...
                    median(us), (median(rm) - 1) * median(us));
                tc.verifyLessThan(median(rb), 1.05, modes{k, 2});
            end
        end

    end
end

% -------------------------------------------------------------------------
function e = iCatch(f)
%ICATCH The error f raises, or [].
e = [];
try
    f();
catch e
end
end

function [Gr, Gv] = iKeplerGradient(mu, r)
%IKEPLERGRADIENT The analytic two-body gradient, for the handle tests.
n = norm(r);
Gr = mu * (3 * (r * r.') / n^5 - eye(3) / n^3);
Gv = zeros(3);
end

function a = iBusy(r)
%IBUSY A ~30 microsecond stand-in for a force model (600 vector updates).
a = r;
for k = 1:600
    a = a - 1e-3 * a ./ (1 + a.^2);
end
end
