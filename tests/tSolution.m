classdef tSolution < matlab.unittest.TestCase
%TSOLUTION Tests for the immutable result object.
%   Class map (every test declares its class in its own H1 comment):
%     [UNIT]        one function, one behaviour, deterministic
%     [PROPERTY]    an identity that must hold for all inputs in a set
%     [CONTRACT]    the documented interface: shapes, identifiers, gate rules
%     [PRECISION]   roundoff, conditioning, scale and epoch invariance
%     [SPEED]       cost, in force evaluations first and seconds second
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

        function tAppendJoinsARunThatRepeatsTheJoinNode(tc)
            % [CONTRACT] A fresh run from the last state joins at its node 0.
            %   On one axis the second run over [3600 7200] starts AT 3600,
            %   where the first ends, so append drops that repeated row and
            %   keeps the rest (D-160). On the re-based axis it started at 0
            %   and append refused every real pair of arcs.
            first = tSolution.arc("all");
            fresh = gjToolbox.propagate(gjToolbox.referenceTwoBody(), ...
                [3600 7200], first.R(end, :).', first.V(end, :).', ...
                gjToolbox.Options(Order = 8, Step = 60));
            joined = first.append(fresh);
            tc.verifyEqual(numel(joined.T), numel(first.T) + ...
                numel(fresh.T) - 1);
            tc.verifyEqual(joined.T([1 end]).', [0 7200], 'AbsTol', 0);
            tc.verifyEqual(joined.Nodes.', 0:120);
            tc.verifyEqual(diff(joined.T), 60 * ones(120, 1), 'AbsTol', 0);
        end

        function tStmAnswersAtStoredNodesAndRefusesOtherTimes(tc)
            % [CONTRACT] No time gets another time's matrix (D-166).
            %   stm used to read the stored row NEAREST each time: 1829 s
            %   answered with the matrix of 1800 s, and 1e6 s on a one-hour
            %   arc with the matrix of its last node, silently. At a stored
            %   node - or a node time one ulp off, which is roundoff and not
            %   another time - the answer is what it always was, to the bit.
            sol = tSolution.withStm();
            cols = [sol.ColumnMap.PhiR, sol.ColumnMap.PhiV];
            k = find(sol.T == 1800);
            atNode = [sol.RColumns(:, cols, k); sol.VColumns(:, cols, k)] / ...
                [sol.RColumns(:, cols, 1); sol.VColumns(:, cols, 1)];
            tc.verifyEqual(sol.stm(0, 1800), atNode, 'AbsTol', 0);
            tc.verifyEqual(sol.stm(0, 1800 + eps(1800)), atNode, ...
                'AbsTol', 0);
            tc.verifyError(@() sol.stm(0, 1829), ...
                'gjToolbox:solution:offNode');
            tc.verifyError(@() sol.stm(1829, 0), ...
                'gjToolbox:solution:offNode');
            tc.verifyError(@() sol.stm(0, 1e6), 'gjToolbox:solution:outside');
            tc.verifyError(@() sol.stm(-60, 0), 'gjToolbox:solution:outside');
        end

        function tSensitivityAnswersAtStoredNodesAndRefusesOtherTimes(tc)
            % [CONTRACT] The same rule, and the history refusal stm has.
            %   sensitivity also used to read the nearest row, and on a run
            %   that kept no column history it died in MATLAB's index error
            %   instead of naming the output policy (D-166).
            %   IT ANSWERS FOR ALL p DECLARED PARAMETERS (D-187), where it
            %   used to return the three carried columns. At 1800 s bucket 2
            %   closes, so its three are read from their columns; bucket 1
            %   closed at 900 s and is reconstructed through the Phi stored
            %   there; buckets 3 and 4 have not opened, and are zero.
            sol = tSolution.withParameters("all");
            k = find(sol.T == 1800);
            S = sol.sensitivity(1800);
            tc.verifySize(S, [6 12]);
            sched = sol.Plan.ActivationSchedule;
            cols = sched.Column(4:6).';
            tc.verifyEqual(S(:, 4:6), [sol.RColumns(:, cols, k); ...
                sol.VColumns(:, cols, k)], 'AbsTol', 0);
            phiCols = [sol.ColumnMap.PhiR, sol.ColumnMap.PhiV];
            Phi = [sol.RColumns(:, phiCols, k); sol.VColumns(:, phiCols, k)];
            first = sol.ClosedWindows.Parameter <= 3;
            tc.verifyEqual(S(:, sol.ClosedWindows.Parameter(first)), ...
                Phi * (sol.ClosedWindows.Phi(:, :, find(first, 1)) \ ...
                sol.ClosedWindows.S(:, first)), 'AbsTol', 0);
            tc.verifyEqual(S(:, 7:12), zeros(6, 6), 'AbsTol', 0);
            tc.verifyEqual(sol.sensitivity(1800 + eps(1800)), S, 'AbsTol', 0);
            tc.verifyError(@() sol.sensitivity(1829), ...
                'gjToolbox:solution:offNode');
            tc.verifyError(@() sol.sensitivity(1e6), ...
                'gjToolbox:solution:outside');
            final = tSolution.withParameters("final");
            tc.verifyError(@() final.sensitivity(3600), ...
                'gjToolbox:solution:noHistory');
        end

        function tARunWithSensitivitiesIsNotRestarted(tc)
            % [CONTRACT] The continuation's plan lays out its own windows for
            %   its own span, and the stored columns belong to the old ones
            %   (D-187). Continuing would start the new windows from the old
            %   parameters' values, which is a trajectory rather than an
            %   error.
            sol = tSolution.withParameters("all");
            tc.verifyError(@() sol.restart(sol.Dynamics, [3600 7200]), ...
                'gjToolbox:solution:restartParams');
        end

        function tARestartStartsWhereTheArcEnds(tc)
            % [CONTRACT] The stored sums belong to the last node (D-282).
            %   ORACLE: the arc's own last node time. The seeded startup put
            %   the sums at the new grid's node 0 whatever tspan(1) was, so
            %   [0 600] after this arc returned T = 0..600 holding the
            %   states of 600..1200: measured 4.7e6 m off, and no error.
            %   A start one step late is refused the same way, and the start
            %   the contract names still resumes.
            first = gjToolbox.propagate(gjToolbox.referenceTwoBody(), ...
                [0 600], tSolution.R0, tSolution.velocity(), ...
                gjToolbox.Options(Order = 8, Step = 60));
            dyn = gjToolbox.Dynamics(gjToolbox.referenceTwoBody());
            id = 'gjToolbox:solution:restartStart';
            tc.verifyError(@() first.restart(dyn, [0 600]), id);
            tc.verifyError(@() first.restart(dyn, [660 1200]), id);
            second = first.restart(dyn, [600 1200]);
            tc.verifyEqual(second.T([1 end]).', [600 1200]);
        end

        function tNonFiniteTimesAreRefusedAndNoTimesAnswered(tc)
            % [CONTRACT] Not finite is outside the arc (D-283).
            %   Measured before: stm(0, NaN) and stm(0, -Inf) returned
            %   eye(6) - NaN failed every comparison and the nearest-row
            %   search picked row 1 - and eval(Inf) returned a row of NaN.
            %   eval of no times raised MATLAB:badsubscript; it is one row
            %   per query, so none.
            sol = tSolution.withStm();
            out = 'gjToolbox:solution:outside';
            tc.verifyError(@() sol.stm(0, NaN), out);
            tc.verifyError(@() sol.stm(0, -Inf), out);
            tc.verifyError(@() sol.stm(Inf, 0), out);
            tc.verifyError(@() sol.eval(Inf), out);
            tc.verifyError(@() sol.eval([0 NaN]), out);
            tc.verifyError(@() sol.eval(-Inf), out);
            [r, v, a] = sol.eval(zeros(1, 0));
            tc.verifySize(r, [0 3]);
            tc.verifySize(v, [0 3]);
            tc.verifySize(a, [0 3]);
        end

        function tEachOutputSelectionStoresWhatItNames(tc)
            % [CONTRACT] D-178. "nodes" used to store and price exactly what
            %   "all" did, and an index vector crashed the planner with
            %   MATLAB's own badSwitchExpression. A selection chooses what is
            %   KEPT and never what is computed, so every stored row is the
            %   "all" run's row at its node, to the bit.
            full = tSolution.withStm("all");
            nodes = tSolution.withStm("nodes");
            some = tSolution.withStm([0 30 60]);
            last = tSolution.withStm("final");

            tc.verifyEqual(nodes.Nodes.', 0:60);
            tc.verifyEqual([nodes.R, nodes.V, nodes.A], ...
                [full.R, full.V, full.A], 'AbsTol', 0);
            tc.verifyEmpty(nodes.RColumns, '"nodes" kept the column history');
            tc.verifyEmpty(nodes.VColumns, '"nodes" kept the column history');
            tc.verifyEqual(nodes.eval(1830), full.eval(1830), 'AbsTol', 0);
            tc.verifyError(@() nodes.stm(0, 1800), ...
                'gjToolbox:solution:noHistory');

            rows = [1 31 61];
            tc.verifyEqual(some.Nodes.', [0 30 60]);
            tc.verifyEqual(some.T.', [0 1800 3600], 'AbsTol', 0);
            tc.verifyEqual([some.R, some.V, some.A], ...
                [full.R(rows, :), full.V(rows, :), full.A(rows, :)], ...
                'AbsTol', 0);
            tc.verifyEqual(some.RColumns, full.RColumns(:, :, rows), 'AbsTol', 0);
            tc.verifyEqual(some.VColumns, full.VColumns(:, :, rows), 'AbsTol', 0);
            tc.verifyEqual(some.stm(0, 1800), full.stm(0, 1800), 'AbsTol', 0);
            tc.verifyError(@() some.stm(0, 1200), ...
                'gjToolbox:solution:offNode');
            tc.verifyError(@() some.eval(1800), ...
                'gjToolbox:solution:noHistory');

            tc.verifyEqual(last.Nodes, 60);
            tc.verifyEqual(last.R, full.R(end, :), 'AbsTol', 0);
            tc.verifyEmpty(last.RColumns);
        end

        function tEveryIntegratorKeepsTheSameSelection(tc)
            % [CONTRACT] One rule, Plan.stored, applied by every integrator
            %   (D-178). Each handled "final" in its own copy of the same
            %   lines and stored "nodes" as "all", and none reached an index
            %   vector at all.
            %
            %   EVERY MEANS EVERY, AND THE LIST IS THE CLAIM. A fourth
            %   integrator arrived with L8.1 and this list said "every
            %   integrator" while naming three, which is how a shared rule
            %   quietly stops being shared (decision D-201). A fifth
            %   arrived with L8.4 and it happened AGAIN, which is why the
            %   list is now checked against the namespace rather than
            %   trusted: see tTheListAboveNamesEveryIntegratorThereIs.
            runs = tSolution.integrators();
            for c = 1:numel(runs)
                what = func2str(runs{c});
                full = runs{c}(gjToolbox.Options(Step = 60));
                some = runs{c}(gjToolbox.Options(Step = 60, ...
                    OutputSelection = [0 5 10]));
                nodes = runs{c}(gjToolbox.Options(Step = 60, ...
                    OutputSelection = "nodes"));
                tc.verifyEqual(some.Nodes.', [0 5 10], what);
                tc.verifyEqual(some.R, full.R([1 6 11], :), 'AbsTol', 0, what);
                tc.verifyEqual(some.RColumns, ...
                    full.RColumns(:, :, [1 6 11]), 'AbsTol', 0, ...
                    what);
                tc.verifyEqual(nodes.R, full.R, 'AbsTol', 0, what);
                tc.verifyEmpty(nodes.RColumns, what);
            end
        end

        function tTheListAboveNamesEveryIntegratorThereIs(tc)
            % [CONTRACT] THE LIST IS COUNTED AGAINST THE NAMESPACE, not
            %   trusted. tEveryIntegratorKeepsTheSameSelection says "every
            %   integrator" and is only as true as its list, and that list
            %   fell behind TWICE - once when gjToolbox.altRkn1210 arrived
            %   with L8.1 and again when gjToolbox.altMcpi arrived with
            %   L8.4. Both times the rule silently stopped being shared and
            %   every test still passed.
            %
            %   So the claim is mechanical now: the integrators are
            %   gjToolbox.propagate and everything matching alt*.m, counted
            %   from the shipped namespace. A sixth integrator fails this
            %   test until it joins the list above. gjToolbox.propagateBatch
            %   is deliberately not counted - it drives arcs through an
            %   integrator rather than being one.
            here = fileparts(mfilename('fullpath'));
            folder = fullfile(fileparts(here), 'toolbox', '+gjToolbox');
            alts = dir(fullfile(folder, 'alt*.m'));
            expected = numel(alts) + 1;
            tc.verifyEqual(numel(tSolution.integrators()), expected, ...
                sprintf(['the shipped namespace holds %d alt*.m plus ' ...
                         'propagate; the list names %d'], numel(alts), ...
                        numel(tSolution.integrators())));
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

        function tSensitivityWithoutColumnsHasItsOwnIdentifier(tc)
            % [CONTRACT] One identifier per condition (decision D-316). A
            %   run that carried no sensitivity columns used to raise
            %   solution:noStm from sensitivity(), the identifier of a
            %   missing state transition matrix. Oracle: the identifier.
            sol = tSolution.arc("all");
            tc.verifyError(@() sol.sensitivity(0), ...
                'gjToolbox:solution:noSensitivity');
            tc.verifyError(@() sol.stm(0, 600), 'gjToolbox:solution:noStm');
        end

        function tCsvOfALongerStateIsRefusedByName(tc)
            % [CONTRACT] A .csv names x, y, z and vx, vy, vz, so a state of
            %   four components has no column names; it used to fail with
            %   MATLAB:badsubscript inside export (decision D-316). The
            %   .mat form, which keeps the whole Solution, still writes.
            src = gjToolbox.referenceOscillator(ones(4, 1));
            sol = gjToolbox.propagate(src, [0 1], ones(4, 1), ...
                zeros(4, 1), gjToolbox.Options(Order = 8, Step = 0.1));
            folder = tempname();
            mkdir(folder);
            cleanup = onCleanup(@() rmdir(folder, 's'));          %#ok<NASGU>
            tc.verifyError(@() sol.export(fullfile(folder, "arc.csv")), ...
                'gjToolbox:solution:export');
            sol.export(fullfile(folder, "arc.mat"));
            loaded = load(fullfile(folder, "arc.mat"));
            tc.verifyEqual(loaded.solution.R, sol.R, 'AbsTol', 0);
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

        function tAResumedArcIsTheLongArcOnTheSameAxis(tc)
            % [PROPERTY] Rows, dense output and append, against one long run.
            %   A continuation over [3600 7200] reports its join node first
            %   (D-160), so its T is 3600 .. 7200; its rows are the long
            %   run's rows bit for bit; and eval reads them through the node
            %   each row belongs to - on the re-based axis it read the row
            %   one node late and was 456 677 m out at its own nodes (D-159).
            [long, first, second] = tSolution.continuation();
            C = gjToolbox.coeffTables(8);
            M = C.M;
            tc.verifyEqual(second.T([1 end]).', [3600 7200], 'AbsTol', 0);
            tc.verifyEqual(second.Nodes.', 0:60);
            tc.verifyEqual(second.R, long.R(61:end, :), 'AbsTol', 0, ...
                'the continuation''s rows are not the long run''s');
            % WHERE THE TWO STENCILS ARE THE SAME NODES the answers are the
            % same bits: from the M-th row of the continuation on, both
            % interpolate from an identical window.
            tq = [second.T(M:end - 1).', second.T(M:end - 1).' + 30];
            tc.verifyEqual(second.eval(tq), long.eval(tq), 'AbsTol', 0);
            % IN ITS FIRST M-1 INTERVALS the continuation has no history
            % before its join node, so its stencil is the one hung from row
            % M rather than the long run's own. Both are the order-8
            % interpolant through the same nodes, and measured on this
            % fixture they differ by 8.6e-9 m. The bound is 1e-7 m, about
            % ten times that: far inside the 1.2e-5 m an interpolant misses
            % Kepler truth by in a window's last interval (theory section
            % 4.3, 8.7e-13 relative, twice, times |r|), which is the size a
            % wrong or extrapolating stencil would show.
            early = linspace(3600, second.T(M), 17);
            bound = 1e-7;
            tc.verifyLessThan(max(vecnorm(second.eval(early) - ...
                long.eval(early), 2, 2)), bound);
            % AND THE PAIR APPENDS INTO THE LONG RUN, bit for bit.
            joined = first.append(second);
            tc.verifyEqual(joined.T, long.T, 'AbsTol', 0);
            tc.verifyEqual(joined.R, long.R, 'AbsTol', 0);
            tc.verifyEqual(joined.V, long.V, 'AbsTol', 0);
            tc.verifyEqual(joined.Nodes, long.Nodes);
        end

        function tEvalReadsRowsThroughTheirNodes(tc)
            % [PROPERTY] A history that does not begin at node 0 reads right.
            %   Every run stores rows from its own node 0, so the row a node
            %   lives in and the node plus one coincide - and a mapping that
            %   assumed so would pass every other test (D-159's record was
            %   fault-injected that way and nothing failed). This history is
            %   the same arc with its first twelve rows dropped; eval must
            %   read each kept window through the nodes the rows record and
            %   return the full arc's bits.
            full = tSolution.arc("all");
            fields = struct();
            for p = string(properties(full)).'
                fields.(p) = full.(p);
            end
            keep = 13:numel(full.T);
            fields.T = full.T(keep);
            fields.Nodes = full.Nodes(keep);
            fields.R = full.R(keep, :);
            fields.V = full.V(keep, :);
            fields.A = full.A(keep, :);
            fields.RColumns = full.RColumns(:, :, keep);
            fields.VColumns = full.VColumns(:, :, keep);
            part = gjToolbox.Solution(fields);
            M = gjToolbox.coeffTables(8).M;
            tq = [part.T(M:end - 1).', part.T(M:end - 1).' + 30];
            tc.verifyEqual(part.eval(tq), full.eval(tq), 'AbsTol', 0, ...
                'a history that starts at node 12 was not read by node');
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

        function runs = integrators()
            %INTEGRATORS Every integrator, as a one-argument run.
            %   ONE LIST, read by the rule test and by the count test, so
            %   that they cannot disagree about what "every" means.
            two = gjToolbox.referenceTwoBody();
            v0 = tSolution.velocity();
            runs = {
                @(opts) gjToolbox.propagate(two, [0 600], tSolution.R0, ...
                    v0, opts)
                @(opts) gjToolbox.altStormerCowell(two, [0 600], ...
                    tSolution.R0, v0, opts)
                @(opts) gjToolbox.altIrkGauss(two, [0 600], tSolution.R0, ...
                    v0, opts, Stages = 4)
                @(opts) gjToolbox.altRkn1210(two, [0 600], tSolution.R0, ...
                    v0, opts)
                @(opts) gjToolbox.altMcpi(two, [0 600], tSolution.R0, ...
                    v0, opts, Degree = 16)
                };
        end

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

        function sol = withStm(selection)
            %WITHSTM A one-hour two-body arc carrying the transition matrix.
            arguments
                selection = "all"
            end
            sol = gjToolbox.propagate(gjToolbox.referenceTwoBody(), ...
                [0 3600], tSolution.R0, tSolution.velocity(), ...
                gjToolbox.Options(Order = 8, Step = 60, Variational = "stm", ...
                OutputSelection = selection));
        end

        function sol = withParameters(selection)
            %WITHPARAMETERS A one-hour arc with 15-minute parameter buckets.
            %   Three parameters per bucket, four buckets, so twelve declared
            %   and three carried; the gradient is the analytic two-body one,
            %   and Gp is full width over every declared parameter.
            mu = tSolution.Mu;
            src = mockDynamicsSource( ...
                Accel = @(t, R, V) -mu .* R ./ vecnorm(R) .^ 3, ...
                ParametersPerBucket = 3, BucketSeconds = 900, ...
                Gradient = @(t, r, v) deal(-mu / norm(r) ^ 3 * ...
                    (eye(3) - 3 * (r * r.') / (r.' * r)), zeros(3)), ...
                Gp = @(t, r, v) repmat(eye(3), 1, 4));
            dyn = gjToolbox.Dynamics(src, FiniteDifferenceFallback = false);
            sol = gjToolbox.propagate(dyn, [0 3600], tSolution.R0, ...
                tSolution.velocity(), gjToolbox.Options(Order = 8, ...
                Step = 60, Variational = "stm+params", ...
                OutputSelection = selection));
        end

        function [long, first, second] = continuation()
            %CONTINUATION One two-hour run, and the same two hours restarted.
            opts = gjToolbox.Options(Order = 8, Step = 60);
            two = gjToolbox.referenceTwoBody();
            long = gjToolbox.propagate(two, [0 7200], tSolution.R0, ...
                tSolution.velocity(), opts);
            first = gjToolbox.propagate(two, [0 3600], tSolution.R0, ...
                tSolution.velocity(), opts);
            second = first.restart(gjToolbox.Dynamics(two), [3600 7200]);
        end
    end
end
