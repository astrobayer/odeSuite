classdef tKink < matlab.unittest.TestCase
%TKINK Tests for the "kink" breakpoint: a table carried across a change of slope.
%   Class map (every test declares its class in its own H1 comment):
%     [PROPERTY]    an identity that must hold for all inputs in a set
%     [CONTRACT]    the documented interface: shapes, identifiers, gate rules
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [COST]        force evaluations, deterministic
%
%   The model is hatDynamicsSource: two-body motion plus piecewise-linear
%   empirical accelerations, whose sensitivities are the hats of the knots.
%   The oracle is the same arc at a quarter of the step with every knot a
%   restart, a route that uses nothing of what is tested (decision D-334).
%
%   SYNTAX
%     results = runtests('tKink')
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
%     None. This is a test class.
%
%   EXAMPLE
%     results = runtests('tKink');
%     assertSuccess(results)
%
%   See also GJTOOLBOX.INTERNAL.CORERESEED, HATDYNAMICSSOURCE, TRESEED.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-12-31 02:10 UTC by Claude Opus 5.6 (Anthropic).

    properties (Constant)
        R0 = [6.778e6; 0; 0];
        V0 = [0; 2.6228e3; 7.2061e3];
    end

    methods (TestClassSetup)
        function addPaths(tc)
            import matlab.unittest.fixtures.PathFixture
            here = fileparts(mfilename('fullpath'));
            tc.applyFixture(PathFixture(fileparts(here)));
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'property'})

        function tAKinkWhereNothingChangesIsNoBoundary(tc)
            % [PROPERTY] With accelerations of zero the orbit is, to the bit,
            %   the one of a run whose knots are carried, whatever columns ride
            %   along. This is what a restart cannot give: it leaves the
            %   truncation of its one-sided stencil behind at every knot.
            plain = tKink.arc("interpolate", "none", 0);
            for mode = ["none", "stm", "stm+params"]
                kink = tKink.arc("kink", mode, 0);
                tc.verifyEqual(kink.R, plain.R, 'AbsTol', 0, mode);
                tc.verifyEqual(kink.V, plain.V, 'AbsTol', 0, mode);
            end
            restart = tKink.arc("restart", "none", 0);
            tc.verifyGreaterThan(max(abs(restart.R - plain.R), [], 'all'), 0);
        end

        function tTheOrbitDoesNotDependOnTheColumns(tc)
            % [PROPERTY] D-326 across a kink that does change the force.
            alone = tKink.arc("kink", "none", 1e-6);
            for mode = ["stm", "stm+params"]
                ridden = tKink.arc("kink", mode, 1e-6);
                tc.verifyEqual(ridden.R, alone.R, 'AbsTol', 0, mode);
            end
        end

        function tAReusedColumnIsTheHatCarriedAlone(tc)
            % [PROPERTY] Five hats share columns; each equals the one of a run
            %   that declares it alone. 1e-10 relative is L3.3's figure for
            %   this comparison (D-187): the boundary solve's roundoff.
            shared = tKink.arc("kink", "stm+params", 0);
            for q = 1:5
                ref = tKink.arc("kink", "stm+params", 0, Only = q);
                own = 3 * (q - 1) + (1:3);
                for t = [900 1320 1800 2700 3600]
                    want = ref.sensitivity(t);
                    S = shared.sensitivity(t);
                    tc.verifyEqual(S(:, own), want, 'AbsTol', ...
                        1e-10 * max(norm(want), 1), sprintf('hat %d at %d s', q, t));
                end
            end
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'precision'})

        function tAChangeOfSlopeKeepsTheOrder(tc)
            % [PRECISION] Orbit and sensitivities against the fine reference,
            %   accelerations of 1e-6 m/s^2 changing sign at every knot.
            %   Measured: orbit 1.4e-6 m, of which 1.4e-6 m is the smooth arc's
            %   own truncation at h = 60 s; sensitivities 7.7e-10 relative.
            %   Carrying the table without correcting it gives 7.4e-3 m and
            %   2.7e-3, so the bounds (three times measured) are far from it.
            tKink.expectTheMonitor(tc);
            ref = tKink.arc("restart", "stm+params", 1e-6, Step = 15);
            kink = tKink.arc("kink", "stm+params", 1e-6);
            carried = tKink.arc("interpolate", "none", 1e-6);
            [~, at] = ismember(kink.T, ref.T);
            err = @(s) max(vecnorm(s.R - ref.R(at, :), 2, 2));
            tc.verifyLessThan(err(kink), 4.5e-6);
            tc.verifyGreaterThan(err(carried), 1e-3);      % the fault is visible
            for t = [900 1800 2700 3600]
                want = ref.sensitivity(t);
                S = kink.sensitivity(t);
                on = vecnorm(want) > 0;
                tc.verifyLessThan(max(vecnorm(S(:, on) - want(:, on)) ./ ...
                    vecnorm(want(:, on))), 2.5e-9, sprintf('at %d s', t));
            end
        end

        function tABackwardArcCrossesAKink(tc)
            % [PRECISION] "After" and "before" are times; the table goes along
            %   the step (D-261). Back over the arc from its end state returns
            %   to the start as the fine reference does.
            tKink.expectTheMonitor(tc);
            ref = tKink.arc("restart", "none", 1e-6, Step = 15);
            back = @(kind) gjToolbox.propagate(gjToolbox.Dynamics( ...
                hatDynamicsSource(Amplitude = 1e-6, Kind = kind), ...
                ValidateGradient = false), [3600 0], ...
                ref.R(end, :).', ref.V(end, :).', ...
                gjToolbox.Options(Order = 8, Step = -60, Startup = "onesided"));
            miss = @(s) norm(s.R(end, :).' - tKink.R0);
            tc.verifyLessThan(miss(back("kink")), 1e-5);
            tc.verifyGreaterThan(miss(back("interpolate")), 1e-3);
        end

        function tEnckeCrossesAKinkAsCowellDoes(tc)
            % [PRECISION] The change of the force is asked for at the total
            %   state; the deviations' table is corrected with it. 1e-5 m is
            %   what the two formulations' truncation at h = 60 s allows.
            cowell = tKink.arc("kink", "none", 1e-6);
            encke = tKink.arc("kink", "none", 1e-6, Encke = true);
            tc.verifyLessThan(max(vecnorm(encke.R - cowell.R, 2, 2)), 1e-5);
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'cost'})

        function tAKinkCostsLessThanARestart(tc)
            % [COST] Nothing where nothing changes; else M-1 evaluations before
            %   the passes and M-1 in each. At order 8 and h = 5 s four passes
            %   are 40 against a restart's 77 and more.
            free = tKink.arc("kink", "none", 0);
            plain = tKink.arc("interpolate", "none", 0);
            tc.verifyEqual(free.Diagnostics.ForceEvals.total, ...
                plain.Diagnostics.ForceEvals.total);
            kink = tKink.arc("kink", "stm+params", 0, Step = 5);
            carried = tKink.arc("interpolate", "none", 0, Step = 5);
            tc.verifyEqual(kink.Diagnostics.ForceEvals.total - ...
                carried.Diagnostics.ForceEvals.total, 3 * 40);
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tTheWindowEdgesStayKinks(tc)
            % [CONTRACT] D-187 makes a window edge a restart; an edge its source
            %   declares a kink is one, and a restart where it says so.
            for kind = ["kink", "restart"]
                sol = tKink.arc(kind, "stm+params", 0);
                tc.verifyEqual(sol.Plan.Breakpoints.ReseedMode.', ...
                    repmat(kind, 1, 3));
                tc.verifyEqual(sol.Plan.Breakpoints.Origin.', repmat("model", 1, 3));
            end
            sol = tKink.arc("interpolate", "stm+params", 0);
            tc.verifyEqual(sol.Plan.Breakpoints.ReseedMode.', ...
                repmat("restart", 1, 3));
        end

        function tDenseOutputStaysOnOneSide(tc)
            % [CONTRACT] The knots are recorded like restarts, so eval does not
            %   interpolate across one (D-262).
            sol = tKink.arc("kink", "none", 1e-6);
            tc.verifyEqual(sol.Restarts.Node.', [15 30 45]);
            ref = tKink.arc("restart", "none", 1e-6);
            tc.verifyEqual(ref.Restarts.Node.', sol.Restarts.Node.');
        end

        function tAKinkWithoutItsChangeIsRefused(tc)
            % [CONTRACT] Only the source knows how its formula changes. Refused
            %   before the run, and by the method itself.
            src = mockDynamicsSource(Breakpoints = 1800, BreakpointKinds = "kink");
            tc.verifyError(@() gjToolbox.propagate(gjToolbox.Dynamics(src, ...
                FiniteDifferenceFallback = false), [0 3600], tKink.R0, tKink.V0, ...
                gjToolbox.Options(Order = 8, Step = 60)), ...
                'gjToolbox:plan:breakpointKind');
            tc.verifyError(@() src.kinkChange(0, tKink.R0, tKink.V0, 1800), ...
                'gjToolbox:dynamics:noKinkChange');
        end

        function tAJumpDeclaredAKinkIsRefused(tc)
            % [CONTRACT] A force that changes AT the knot needs a restart.
            tc.verifyError(@() tKink.arc("kink", "none", 1e-6, Jump = 1e-7), ...
                'gjToolbox:reseed:kink');
        end

        function tAKinkInsideTheStartupIsRefused(tc)
            % [CONTRACT] The placement rules of a restart (D-281, D-299).
            tc.verifyError(@() tKink.arc("kink", "none", 0, Seconds = 120), ...
                'gjToolbox:plan:restartInStartup');
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tAKinkIsNotFlagged(tc)
            % [CONTRACT] The monitor's window never spans a declared kink
            %   (D-193): no flag, at an amplitude that is flagged when carried.
            sol = tKink.arc("kink", "none", 1e-6);
            tc.verifyEqual(sol.Diagnostics.DiscontinuitiesFlagged, 0);
        end
    end

    % =====================================================================
    methods (Static)
        function expectTheMonitor(tc)
            %EXPECTTHEMONITOR A run that carries a changed slope is flagged, rightly.
            tc.applyFixture(matlab.unittest.fixtures.SuppressedWarningsFixture( ...
                'gjToolbox:propagate:discontinuity'));
        end

        function sol = arc(kind, variational, amplitude, opt)
            %ARC Five knots over an hour, one-sided startup, order 8.
            arguments
                kind (1, 1) string
                variational (1, 1) string
                amplitude (1, 1) double
                opt.Step (1, 1) double = 60
                opt.Only (1, 1) double = 0
                opt.Seconds (1, 1) double = 900
                opt.Jump (1, 1) double = 0
                opt.Encke (1, 1) logical = false
            end
            src = hatDynamicsSource(Seconds = opt.Seconds, Amplitude = amplitude, ...
                Kind = kind, Only = opt.Only, Jump = opt.Jump);
            dyn = gjToolbox.Dynamics(src, ValidateGradient = false);
            if opt.Encke
                dyn = gjToolbox.modelEncke(dyn, src.Mu, R0 = tKink.R0, V0 = tKink.V0);
            end
            sol = gjToolbox.propagate(dyn, [0 4 * opt.Seconds], tKink.R0, tKink.V0, ...
                gjToolbox.Options(Order = 8, Step = opt.Step, Startup = "onesided", ...
                Variational = variational));
        end
    end
end
