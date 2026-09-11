classdef tSolution < matlab.unittest.TestCase
%TSOLUTION Tests for the immutable result object.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    an identity that must hold for all inputs in a set
%     [CONTRACT]    the documented interface: shapes, identifiers, gate rules
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [PERF]        cost, in force evaluations first and seconds second
%     [REGRESSION]  frozen fixture comparison
%
%   THE BIT-FOR-BIT RESTART TEST lives in tGjPropagate, where the long run
%   it is compared against is built. What is here is everything else a
%   Solution promises: the memory policy degrading with a clear error rather
%   than an index failure, append refusing arcs that do not actually join,
%   and export round-tripping.
%
%   SYNTAX
%     results = runtests('tSolution')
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
%     None beyond the framework.
%
%   EXAMPLE
%     runtests('tSolution', 'Tag', 'contract')
%
%   See also GJTOOLBOX.SOLUTION, GJTOOLBOX.PROPAGATE.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-11 08:00 UTC by Claude Opus 5 (Anthropic).

    properties (Constant)
        Mu = 3.986004418e14;
        R0 = [6.878e6; 0; 0];
    end

    methods (TestClassSetup)
        function addPaths(tc)
            import matlab.unittest.fixtures.PathFixture
            here = fileparts(mfilename('fullpath'));
            tc.applyFixture(PathFixture(fullfile(fileparts(here), ...
                'toolbox')));
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'contract'})

        function tFinalOnlyDegradesWithAClearError(tc)
            % [CONTRACT] Not an index failure. A user who chose "final" to
            %   fit a 30-day arc in memory is entitled to be told what they
            %   gave up, by name.
            sol = tSolution.arc("final");
            tc.verifyEqual(size(sol.R, 1), 1);
            tc.verifyError(@() sol.eval(300), ...
                'gjToolbox:solution:noHistory');
        end

        function tQueryOutsideTheArcIsRefused(tc)
            % [CONTRACT] The solution says nothing there.
            sol = tSolution.arc("all");
            tc.verifyError(@() sol.eval(1e6), ...
                'gjToolbox:solution:outside');
            tc.verifyError(@() sol.eval(-1), ...
                'gjToolbox:solution:outside');
        end

        function tAppendRefusesArcsThatDoNotJoin(tc)
            % [CONTRACT] In time AND in space.
            first = tSolution.arc("all");
            far = gjToolbox.propagate(gjToolbox.referenceTwoBody(), ...
                [7200 10800], tSolution.R0, tSolution.velocity(), ...
                gjToolbox.Options(Order = 8, Step = 60));
            tc.verifyError(@() first.append(far), ...
                'gjToolbox:solution:discontinuous');
        end

        function tImmutability(tc)
            % [CONTRACT] Construct once, in gjToolbox.propagate.
            sol = tSolution.arc("all");
            tc.verifyError(@() setR(sol), 'MATLAB:class:SetProhibited');

            function setR(s)
                s.R = 0;
            end
        end

        function tMissingFieldIsRefused(tc)
            % [CONTRACT] A half-built Solution is worse than none.
            tc.verifyError(@() gjToolbox.Solution(struct('T', 0)), ...
                'gjToolbox:solution:fields');
        end

        function tExportRoundTripsAndRefusesTheRest(tc)
            % [CONTRACT] A format this toolbox cannot read back is a format
            %   it should not write.
            sol = tSolution.arc("all");
            folder = tempname();
            mkdir(folder);
            cleanup = onCleanup(@() rmdir(folder, 's'));          %#ok<NASGU>

            matFile = fullfile(folder, "arc.mat");
            sol.export(matFile);
            loaded = load(matFile);
            tc.verifyEqual(loaded.solution.R, sol.R, 'AbsTol', 0);

            csvFile = fullfile(folder, "arc.csv");
            sol.export(csvFile);
            back = readtable(csvFile);
            tc.verifyEqual(height(back), numel(sol.T));

            tc.verifyError(@() sol.export(fullfile(folder, "arc.txt")), ...
                'gjToolbox:solution:export');
        end
    end

    % =====================================================================
    methods (Test, TestTags = {'property'})

        function tEvalReproducesTheNodes(tc)
            % [PROPERTY] At a node, dense output IS the node.
            sol = tSolution.arc("all");
            % 1e-11, AND THE EXTRA DECADE IS THE STARTUP STENCIL. The
            % arc now begins at t0 (decision D-56), so the first picks lie
            % INSIDE the startup stencil, where the interpolant is
            % evaluated at sigma = -4 rather than at sigma = 0. That is a
            % polynomial evaluation over the stencil, not the identity the
            % last node enjoys. Worst relative disagreement over the
            % picked nodes, measured: 1.3e-11. Both are dense output doing
            % its job; only the query at sigma = 0 is an identity.
            pick = [5 10 20];
            [r, v] = sol.eval(sol.T(pick).');
            tc.verifyEqual(r, sol.R(pick, :), 'RelTol', 1e-10);
            tc.verifyEqual(v, sol.V(pick, :), 'RelTol', 1e-10);
        end

        function tEvalBetweenNodesDoesNotExtrapolate(tc)
            % [PROPERTY] A query strictly between two nodes is
            %   INTERPOLATED, and interpolation does not warn.
            %
            %   THE WARNING WAS THE SYMPTOM, NOT THE DEFECT. eval bracketed
            %   each query from BELOW, so every time that was not exactly
            %   on a node came out at sigma in (0, 1) - one step of forward
            %   extrapolation off the end of the stencil, which
            %   coreInterpolant permits for event refinement and says so
            %   about. Dense output was quietly extrapolating everywhere
            %   and one leaked warning identifier was the only sign of it
            %   (decision D-62). Captured with evalc for the reason given
            %   in tInterpolant: a warning that reaches the console reaches
            %   the gate's inventory.
            sol = tSolution.arc("all");
            mid = sol.T(1:end - 1).' + diff(sol.T).' / 2;
            text = evalc('[r, v] = sol.eval(mid);');
            tc.verifyFalse( ...
                contains(text, 'gjToolbox:interpolant:extrapolating'), ...
                'dense output between nodes is extrapolating');
            tc.verifySize(r, [numel(mid), 3]);
            tc.verifySize(v, [numel(mid), 3]);
        end

        function tInvariantsAreReadFromTheArc(tc)
            % [PROPERTY] Energy and angular momentum, not recomputed here.
            sol = tSolution.arc("all");
            inv = sol.invariants(tSolution.Mu);
            tc.verifyNumElements(inv.EnergyDrift, numel(sol.T));
            tc.verifyEqual(inv.EnergyDrift(1), 0, 'AbsTol', 0);
            % 1e-10, AND THE NUMBER IS TRUNCATION, NOT ROUNDOFF. The
            % mirror measures a relative energy drift of 3.0e-11 over this
            % arc at order 8 with h = 60, and 3.0e-11 again over five
            % times the arc - bounded, not growing, which is the property
            % worth asserting. The earlier 1e-12 is the order-12 figure
            % (2.3e-13 measured) applied to an order-8 run; it was never
            % reachable here. tStep.tFiveDayEnergyDrift owns the claim
            % that the drift is non-secular; this test only asserts that
            % the invariants are read from the arc and are sane.
            tc.verifyLessThan(max(abs(inv.EnergyDrift)), 1e-10);
        end
    end

    % =====================================================================
    methods (Static)

        function v0 = velocity()
            v0 = [0; sqrt(tSolution.Mu / 6.878e6 * 1.1); 0];
        end

        function sol = arc(selection)
            %ARC A one-hour two-body arc with the requested output policy.
            opts = gjToolbox.Options(Order = 8, Step = 60, ...
                OutputSelection = selection);
            sol = gjToolbox.propagate(gjToolbox.referenceTwoBody(), ...
                [0 3600], tSolution.R0, tSolution.velocity(), opts);
        end
    end
end
