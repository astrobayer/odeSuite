classdef Solution
%SOLUTION The immutable result of a propagation, and everything about it.
%   Returned by every propagator in this toolbox, so that alternatives are
%   drop-in substitutable. It carries not only the trajectory but the PLAN
%   that produced it, the options, a snapshot of the dynamics and the
%   diagnostics - because a number without its provenance is not a result,
%   it is a number.
%
%   THE SUMS ARE STORED, AND THAT IS WHAT MAKES restart() EXACT. The
%   compensated s and S at the final node are kept, so continuing an arc is
%   not a new startup with a new startup error: it is the same integration,
%   resumed. restart() reproducing a single long run BIT FOR BIT is the
%   strongest available statement that the stored sums are right, and
%   tSolution asserts exactly that.
%
%   MEMORY IS A POLICY, NOT AN ACCIDENT. .RColumns may be empty because
%   OutputSelection said so - a 30-day 5 s arc with m = 13 is 174 MB - and
%   every method that needs it fails with a clear error rather than an
%   index failure.
%
%   SYNTAX
%     sol = gjToolbox.Solution(fields)
%     [r, v, a] = sol.eval(tq)
%     Phi = sol.stm(t1, t2)
%     S = sol.sensitivity(t)
%     inv = sol.invariants()
%     inv = sol.invariants(mu)
%     sol.report()
%     rep = sol.report()
%     sol = sol.append(other)
%     sol2 = sol.restart(dyn, tspan)
%     sol.export(filename)
%
%   PROPERTIES
%     Grid           gjToolbox.Grid [1 x 1]  The time grid of the run.
%     T              double [N x 1]  Node times, s, on the axis of opts.Epoch.
%     Nodes          double [N x 1]  The grid node of every row.
%     R, V, A        double [N x n]  Trajectory: column 1 of the state, in
%                                    m, m/s and m/s^2.
%     RColumns       double [n x m x N]  Position of EVERY state column (the
%                                    trajectory, then the variational
%                                    columns), or empty.
%     VColumns       double [n x m x N]  Velocity of every column, likewise.
%     ColumnMap      struct [1 x 1]  Which state column is which; the
%                                    plan's ColumnMap.
%     Sums           struct [1 x 1]  What restart() needs to continue.
%     Coefficients   struct [1 x 1]  Order, stencil and provenance.
%     Options        gjToolbox.Options [1 x 1]
%     Plan           gjToolbox.Plan [1 x 1]
%     Dynamics       gjToolbox.Dynamics [1 x 1]  A snapshot, no live budget.
%     Diagnostics    struct [1 x 1]  Cost, error and conditioning figures.
%     Events         struct [1 x 1]  .T, .R, .V, .Index.
%     Output         struct [1 x 1]  The trajectory at Options.OutputTimes.
%     ClosedWindows  struct [1 x 1]  The sensitivity windows that closed
%                                    during the arc.
%     Restarts       struct [1 x 1]  The declared restarts the table was
%                                    rebuilt at: .Node [P x 1] and .A
%                                    [P x n], m/s^2, the acceleration on the
%                                    side each one OPENS.
%
%   NOTES ON THE PROPERTIES
%     Restarts is what keeps dense output on one side of a force jump. A
%     row at a restart node carries the acceleration of the segment it
%     closes, and a stencil that opens there reads .A instead; eval and
%     Output hold the base node at restart + M - 1 exactly as at the arc's
%     first node + M - 1, so no stencil crosses the jump (decision D-262).
%
%     T is on the axis tspan was written on: a run over [3600 7200] reports
%     3600 .. 7200, a restart included (decisions D-159, D-160).
%
%     Nodes is the record every method reads rows through; none assumes
%     row 1 is node 0. It is recovered from T on Grid when a Solution is
%     built without it.
%
%     RColumns and VColumns are empty when the output policy keeps no column
%     history: "nodes" and "final" (decision D-178). They are two arrays and
%     not one because the kernel carries the halves separately and the
%     state transition matrix needs both: Phi(t_k, t0) is
%     [RColumns(:, c, k); VColumns(:, c, k)] with c = [ColumnMap.PhiR,
%     ColumnMap.PhiV] - which is what stm() returns.
%
%     Sums.Formulation, one of "summed", "ordinate", "collocation", "rkn" or
%     "picard", says which kernel produced the rest of the struct.
%     gjToolbox.altStormerCowell and gjToolbox.altIrkGauss store no sums;
%     the collocation form stores its stage count. A summed run stores the
%     final sHalf and S with their compensation terms, the acceleration
%     window, and the final state in the coordinates the kernel carried it
%     in - the DEVIATION for an Encke run, so that restart() does not
%     recover it from the total it was reported as.
%
%     Diagnostics holds .ForceEvals (by phase), .LteMax, .LteMean,
%     .Contraction, .StartupIterations, .StartupNodes, .Rectifications,
%     .WallTime, .DiscontinuitiesFlagged, .DiscontinuityTimes, .CondPhi and
%     .Warnings.
%       .LteMax and .LteMean are the TRAJECTORY's local truncation error,
%       m: the variational columns, in other units, are not in them
%       (decision D-305).
%       .Contraction is the worst corrector contraction factor MEASURED, and
%       NaN when none could be: theta is sampled only while the iteration is
%       still contracting above roundoff, so one corrector iteration never
%       yields one. NaN is "not measured", never "zero" (D-233).
%       .CondPhi is cond(Phi) where it is inverted: .Final at the last node,
%       .Closed at each window closing, and .Max. It is present for every
%       integrator, NaN without transition columns (decision D-318).
%       .Rectifications counts how often an Encke run re-osculated its
%       conic; zero for every other formulation.
%       .StartupNodes is how many nodes the run held before its first
%       step: the startup stencil's for the summed and ordinate forms, the
%       one join node for a restart, and 1 for a self-starting integrator
%       (altIrkGauss, altMcpi, altRkn1210), whose first node is the
%       initial state (decision D-318).
%       An adaptive integrator adds .Steps (.Taken, .Rejected, .Min and .Max
%       of |h|, decision D-200); a Picard run adds .Picard
%       (.WorstIterations, .TotalIterations, .Degree, .Parallel, D-204).
%
%     Output is evaluated as the run passed the times and kept whatever
%     OutputSelection keeps: .T [K x 1] the times reached, in the caller's
%     order; .R, .V, .A [K x n]. A time a terminal event kept the run from
%     reaching is not in it (decision D-190).
%
%     ClosedWindows has one entry per parameter whose window closed:
%     .Parameter [1xB] the declared index; .Node and .Time [1xB] where it
%     closed; .S [2n x B] its d[r;v]/dp there; .Phi [2n x 2n x B]
%     Phi(t_j, t0) there; .Cond [1xB] cond of that Phi. Empty for a run
%     carrying no sensitivities (decision D-187).
%
%   METHODS
%     Solution     Constructor. INPUT fields struct [1x1]. OUTPUT sol.
%     eval         Dense output on the native interpolant. INPUT tq double
%                  [1 x K] times on the axis, s; K may be 0. OUTPUTS r, v,
%                  a double [K x n]. CONSISTENT: v is exactly dr/dt.
%     stm          The state transition matrix. INPUTS t1, t2 double [1x1]
%                  times on the axis, s, each a STORED NODE (to the roundoff
%                  of a node time) inside the arc. OUTPUT Phi double
%                  [2n x 2n].
%     sensitivity  Parameter sensitivities d[r;v]/dp. INPUT t double [1x1],
%                  a stored node inside the arc. OUTPUT S double [2n x p],
%                  one column per DECLARED parameter: zero at and before the
%                  node its window opens; its carried column while the
%                  window is open, the closing node included; and
%                  Phi(t,t0) (Phi(t_j,t0) \ S(t_j)) after it closed at t_j
%                  (L3.3, decision D-187).
%     invariants   Two-body invariants along the arc. INPUT mu double [1x1],
%                  m^3/s^2, optional, default the Earth's GM of
%                  gjToolbox.internal.earthConstants (3.986004418e14).
%                  OUTPUT inv struct [1x1], the fields of
%                  gjToolbox.referenceInvariants: Energy, AngularMomentum,
%                  EnergyDrift, MomentumDrift, SemiMajorAxis, Eccentricity,
%                  EccentricityVect.
%     report       A formatted numerical health report. INPUTS none. OUTPUT
%                  rep string [1x1] when requested, otherwise printed. ONE
%                  call that tells a user whether to trust the run. It
%                  names the stepping engine, read from the stored Plan.
%     append       Concatenate contiguous arcs. INPUT other
%                  gjToolbox.Solution [1x1], on the same axis with the same
%                  step, whose first row is this arc's last node - which a
%                  restart and a fresh run from the last state both are.
%                  That row is dropped. OUTPUT sol.
%     restart      Continue from the stored sums. INPUTS dyn
%                  gjToolbox.Dynamics [1x1] (a constructed Dynamics; a bare
%                  handle or source is not wrapped here), tspan double [1x2] on the same
%                  axis, starting where this arc ends - at the node its
%                  sums were stored at, or it is refused. OUTPUT sol, whose
%                  first row is the join node. Refused for a run that
%                  carried sensitivity columns.
%     export       Write to .mat or .csv. INPUT filename string [1x1].
%                  OUTPUT none. A .mat file holds the whole Solution as
%                  the variable "solution". A .csv file holds the
%                  trajectory only, one row per node: t (s), then x, y, z
%                  (m) and vx, vy, vz (m/s) for as many of the n
%                  components as there are (n <= 3); no acceleration,
%                  events or epoch.
%
%   ERRORS
%     gjToolbox:solution:fields      A required field is missing; Nodes does
%                                    not have one entry per row; or, built
%                                    without Nodes, a row of T is not a node
%                                    of Grid.
%     gjToolbox:solution:noStm       stm() on a run that carried no state
%                                    transition columns (Variational
%                                    "none" or "params").
%     gjToolbox:solution:noSensitivity  sensitivity() on a run that
%                                    carried no sensitivity columns
%                                    (decision D-316).
%     gjToolbox:solution:noHistory   A method needs .RColumns and the
%                                    output policy dropped it, or eval() needs a
%                                    contiguous node history and the rows
%                                    skip nodes.
%     gjToolbox:solution:outside     A query time is outside the arc, or is
%                                    not finite (decision D-283).
%     gjToolbox:solution:offNode     stm() or sensitivity() was given a time
%                                    inside the arc that is not a stored
%                                    node. The message names the nodes
%                                    either side.
%     gjToolbox:solution:discontinuous  append() was given an arc that does
%                                    not continue this one: another axis
%                                    or step, or a first row that is not
%                                    this arc's last node, or a position
%                                    that does not match there.
%     gjToolbox:solution:export      An unsupported file extension, or a
%                                    .csv of a state with more than three
%                                    components, which its x, y, z
%                                    columns cannot name (decision D-316).
%     gjToolbox:solution:formulation restart() or append() was given a
%                                    solution the summed kernel did not
%                                    produce, or two solutions from
%                                    different formulations; or eval() was
%                                    given a Chebyshev-Picard solution
%                                    (decision D-303), or one whose order is above
%                                    gjToolbox.orderRange, which only a
%                                    collocation run reaches and which the
%                                    Gauss-Jackson stencil cannot be built
%                                    for.
%     gjToolbox:solution:restartParams  restart() of a run that carried
%                                    sensitivity columns: the continuation
%                                    would lay out its own windows over
%                                    columns that belong to this run's.
%     gjToolbox:solution:restartStart  restart() was given a span that does
%                                    not start at this arc's last node
%                                    (decision D-282).
%     gjToolbox:encke:resume         restart() was given a dynamics whose
%                                    Encke reference does not match the one
%                                    that produced this solution - one has a
%                                    reference conic and the other does not.
%
%   ALGORITHM
%     eval() groups queries by their bracketing node and calls
%     gjToolbox.internal.coreInterpolant once per group, which is one matrix multiply
%     per group rather than one per query. The same computation answers
%     Options.OutputTimes inside gjToolbox.propagate, from the rows the run
%     holds at the time, so Output equals eval at those times to the bit
%     wherever eval can be asked (decision D-190).
%
%     stm(t1, t2) composes Phi(t2,t0) Phi(t1,t0)^-1. THE INVERSE IS THE
%     DELICATE STEP over a long arc, so .Diagnostics records cond(Phi) and
%     report() prints it: a user must be able to SEE the conditioning
%     degrading rather than infer it from a bad answer. Over a LEO day it
%     grows as t^2, to 6.5e10 at 24 h at h = 60 s (decision D-187).
%
%     sensitivity(t) reconstructs a closed window by SOLVING against the
%     Phi stored where it closed, never by inverting it, and solves every
%     parameter that closed at one node in one call.
%
%   EXAMPLE
%     mu = 3.986004418e14;
%     r0 = [6878e3; 0; 0];
%     v0 = [0; sqrt(mu / 6878e3); 0];
%     dyn = gjToolbox.referenceTwoBody(mu);
%     sol = gjToolbox.propagate(dyn, [0 86400], r0, v0);
%     sol.report();
%     [r, v] = sol.eval(0:10:86400);
%
%   REFERENCES
%     Montenbruck, O. and Gill, E. (2000). Satellite Orbits, section 7.1.
%
%   See also GJTOOLBOX.PROPAGATE, GJTOOLBOX.PLAN, GJTOOLBOX.INTERNAL.COREINTERPOLANT.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 19:30 UTC by Claude Opus 5 (Anthropic).

    properties (SetAccess = immutable)
        Grid
        T
        Nodes
        R
        V
        A
        RColumns
        VColumns
        ColumnMap
        Sums
        Coefficients
        Options
        Plan
        Dynamics
        Diagnostics
        Events
        ClosedWindows
        Output
        Restarts
    end

    methods
        function obj = Solution(fields)
            %SOLUTION Construct from a fully populated struct.
            arguments
                fields (1, 1) struct
            end
            required = ["Grid", "T", "R", "V", "A", "RColumns", ...
                "VColumns", "ColumnMap", "Sums", "Coefficients", "Options", "Plan", ...
                "Dynamics", "Diagnostics", "Events"];
            missing = setdiff(required, string(fieldnames(fields)).');
            if ~isempty(missing)
                error('gjToolbox:solution:fields', ...
                    ['A Solution needs every field; missing %s. It is ' ...
                     'built by gjToolbox.propagate, which fills all of ' ...
                     'them.'], strjoin(missing, ", "));
            end
            for f = required
                obj.(f) = fields.(f);
            end
            % OPTIONAL, because only a run carrying sensitivities has any,
            % and a Solution built by hand or by another integrator has none.
            if isfield(fields, 'ClosedWindows')
                obj.ClosedWindows = fields.ClosedWindows;
            else
                obj.ClosedWindows = iNoClosed();
            end
            if isfield(fields, 'Output')
                obj.Output = fields.Output;
            else
                obj.Output = gjToolbox.Solution.noOutput(size(fields.R, 2));
            end
            % OPTIONAL, because only a summed run with a declared restart
            % rebuilt its table mid-arc; every other Solution has none.
            if isfield(fields, 'Restarts')
                obj.Restarts = fields.Restarts;
            else
                obj.Restarts = gjToolbox.Solution.noRestarts(size(fields.R, 2));
            end
            % THE NODE OF EVERY ROW, recorded by the integrator that knows it.
            % A solution built without the record - by an alternative
            % integrator, or saved before the record existed - has its rows'
            % nodes RECOVERED from T on its own grid, and a row that is not
            % on the grid is refused rather than rounded onto it (D-159).
            if isfield(fields, 'Nodes')
                obj.Nodes = reshape(fields.Nodes, [], 1);
            else
                obj.Nodes = iNodesOf(fields.Grid, fields.T);
            end
            if numel(obj.Nodes) ~= numel(obj.T)
                error('gjToolbox:solution:fields', ...
                    ['Nodes has %d entries and T has %d; there is one node ' ...
                     'per stored row.'], numel(obj.Nodes), numel(obj.T));
            end
        end

        function [r, v, a] = eval(obj, tq)
            %EVAL Dense output. CONSISTENT: v is exactly dr/dt.
            arguments
                obj (1, 1) gjToolbox.Solution
                tq (1, :) double
            end
            % ENOUGH HISTORY TO INTERPOLATE, not merely some.
            % OutputSelection = "final" keeps exactly one row, and the
            % useful diagnosis is that the history was given up - not that
            % the query lies outside an arc one instant wide - so that is
            % the error raised.
            % THE STENCIL THIS INTERPOLANT USES IS THE GAUSS-JACKSON ONE,
            % whatever ran. That is legitimate - it interpolates the stored
            % node history and does not care which integrator produced it -
            % but it is only CONSTRUCTIBLE for an order inside
            % gjToolbox.orderRange, and a collocation solution reports 2s,
            % which reaches 16. Refusing here names the formulation and the
            % alternative; letting coeffTables refuse would report a bad
            % order for a run whose order is perfectly good.
            % A PICARD SOLUTION IS REFUSED. Its rows are segment boundaries,
            % and Chebyshev-Picard exists to make segments LONG: on a day at
            % 1350 s segments the Gauss-Jackson stencil through those rows was
            % 1.5e+05 m off at a query where altMcpi's own expansion is 2e-06
            % m off - silently. Whether a given run's segments are short enough
            % cannot be read from the rows, so the stencil is never offered;
            % the expansion answers through altMcpi's second output and
            % Options.OutputTimes (decision D-303, amending D-207).
            if iFormulationOf(obj.Sums) == "picard"
                error('gjToolbox:solution:formulation', ...
                    ['eval cannot answer for a Chebyshev-Picard ' ...
                     'solution: its rows are segment boundaries, and the ' ...
                     'Gauss-Jackson stencil through them is not the ' ...
                     'method''s interpolant - on long segments it is ' ...
                     'wrong by kilometres. Ask gjToolbox.altMcpi for the ' ...
                     'times through Options.OutputTimes, or take its ' ...
                     'second output, the dense output of the expansion.']);
            end
            [~, orderMax] = gjToolbox.orderRange();
            if obj.Coefficients.Order > orderMax
                error('gjToolbox:solution:formulation', ...
                    ['This solution was produced by the "%s" ' ...
                     'formulation at order %d, and eval interpolates ' ...
                     'with the Gauss-Jackson stencil, which exists only ' ...
                     'up to order %d. Use the integrator''s own dense ' ...
                     'output - gjToolbox.altIrkGauss returns it as a ' ...
                     'second output - or re-run at a lower order.'], ...
                    iFormulationOf(obj.Sums), obj.Coefficients.Order, ...
                    orderMax);
            end
            % NO QUERY IS AN EMPTY ANSWER, one row per query and none here
            % (decision D-283). It used to reach the grouping below with no
            % group and fail inside MATLAB's own indexing.
            if isempty(tq)
                n = size(obj.R, 2);
                [r, v, a] = deal(zeros(0, n));
                return
            end
            width = gjToolbox.coeffTables(obj.Coefficients.Order).M;
            if size(obj.A, 1) < width
                error('gjToolbox:solution:noHistory', ...
                    ['eval needs the acceleration history and the output ' ...
                     'policy %s discarded it. Re-run with ' ...
                     'OutputSelection = "all", or ask for OutputTimes at ' ...
                     'plan time.'], iSelectionText(obj.Options));
            end
            ends = sort([obj.T(1), obj.T(end)]);
            tol = 4 * eps * max(abs(tq), abs(obj.Grid.Step));
            % NOT FINITE IS OUTSIDE. Inf made the tolerance Inf and passed
            % both comparisons, and NaN fails every comparison, so neither
            % was refused; eval(Inf) returned a row of NaN (decision D-283).
            outside = ~isfinite(tq) | tq < ends(1) - tol | tq > ends(2) + tol;
            if any(outside)
                error('gjToolbox:solution:outside', ...
                    ['Query time %.17g s is outside the arc [%.17g ' ...
                     '%.17g]. The solution says nothing there and will ' ...
                     'not pretend to.'], tq(find(outside, 1)), ends(1), ...
                    ends(2));
            end
            [r, v, a] = iInterpolate(obj, tq);
        end

        function Phi = stm(obj, t1, t2)
            %STM The state transition matrix between two times.
            arguments
                obj (1, 1) gjToolbox.Solution
                t1 (1, 1) double
                t2 (1, 1) double
            end
            map = obj.ColumnMap;
            if isempty(map.PhiR)
                error('gjToolbox:solution:noStm', ...
                    ['This run carried no state transition columns: ' ...
                     'Variational was "%s". Re-run with "stm" or ' ...
                     '"stm+params".'], obj.Options.Variational);
            end
            P1 = obj.phiAt(t1);
            P2 = obj.phiAt(t2);
            Phi = P2 / P1;
        end

        function S = sensitivity(obj, t)
            %SENSITIVITY d[r;v]/dp for every declared parameter, at one node.
            %   L3.3's TIME-WINDOWED SCHEME, read back (decision D-187). A
            %   parameter's column is zero until its window opens, is carried
            %   while it is open, and is not carried after it closes: it
            %   obeys the homogeneous equation from there, so it is Phi
            %   applied to what was stored at the closing. The answer has
            %   one column per DECLARED parameter, however few columns were
            %   carried.
            arguments
                obj (1, 1) gjToolbox.Solution
                t (1, 1) double
            end
            map = obj.ColumnMap;
            if isempty(map.Parameter)
                error('gjToolbox:solution:noSensitivity', ...
                    ['This run carried no sensitivity columns: ' ...
                     'Variational was "%s".'], obj.Options.Variational);
            end
            if isempty(obj.RColumns)
                error('gjToolbox:solution:noHistory', ...
                    ['The sensitivities need the full column history and ' ...
                     'the output policy %s discarded it.'], ...
                    iSelectionText(obj.Options));
            end
            k = obj.storedRow(t, 'sensitivity');
            node = obj.Nodes(k);
            n = map.StateSize;
            [lo, hi, slot] = obj.Plan.windowNodes();
            S = zeros(2 * n, numel(lo));
            open = lo < node & node <= hi;
            cols = map.Parameter(slot(open));
            S(:, open) = [reshape(obj.RColumns(:, cols, k), n, []); ...
                reshape(obj.VColumns(:, cols, k), n, [])];
            after = find(hi < node & ...
                ismember(1:numel(lo), obj.ClosedWindows.Parameter));
            if isempty(after)
                return
            end
            phiCols = [map.PhiR, map.PhiV];
            Phi = [obj.RColumns(:, phiCols, k); obj.VColumns(:, phiCols, k)];
            done = ismember(obj.ClosedWindows.Parameter, after);
            for c = unique(obj.ClosedWindows.Node(done))
                at = find(done & obj.ClosedWindows.Node == c);
                S(:, obj.ClosedWindows.Parameter(at)) = Phi * ...
                    (obj.ClosedWindows.Phi(:, :, at(1)) \ obj.ClosedWindows.S(:, at));
            end
        end

        function invariantSet = invariants(obj, mu)
            %INVARIANTS Two-body energy and angular momentum along the arc.
            arguments
                obj (1, 1) gjToolbox.Solution
                mu (1, 1) double = gjToolbox.internal.earthConstants().Mu
            end
            invariantSet = gjToolbox.referenceInvariants(obj.R.', obj.V.', mu);
        end

        function out = report(obj)
            %REPORT One call that says whether to trust the run.
            d = obj.Diagnostics;
            lines = strings(0, 1);
            % THE HEADER IS READ FROM THE RUN, not from the class name.
            % Three integrators return this same type, and a report that
            % called any of their outputs a Gauss-Jackson solution would be
            % the one line of this file that is not measured (R3).
            lines(end + 1) = iHeaderFor(iFormulationOf(obj.Sums));
            lines(end + 1) = sprintf("  %s, step %.17g s, %d nodes", ...
                iMethodOrder(obj), obj.Grid.Step, numel(obj.T));
            % THE ENGINE IS READ FROM THE PLAN THAT RAN, like the header:
            % a report that inferred it from the dynamics' binding would be
            % a second authority for a decision the plan records (D-137).
            lines(end + 1) = sprintf("  engine %s", obj.Plan.Engine);
            lines(end + 1) = sprintf("  span  [%.17g %.17g] s", ...
                obj.T(1), obj.T(end));
            if ~isnat(obj.Grid.Epoch)
                lines(end + 1) = sprintf("  epoch %s TAI", ...
                    string(obj.Grid.Epoch, 'yyyy-MM-dd HH:mm:ss.SSS'));
            end
            lines(end + 1) = sprintf("  force evaluations %d", ...
                d.ForceEvals.total);
            fields = string(fieldnames(d.ForceEvals.byPhase)).';
            for f = fields
                if d.ForceEvals.byPhase.(f) > 0
                    lines(end + 1) = sprintf("    %-12s %8d", f, ...
                        d.ForceEvals.byPhase.(f));               %#ok<AGROW>
                end
            end
            lines(end + 1) = sprintf( ...
                "  local error  max %.3g m, mean %.3g m", d.LteMax, ...
                d.LteMean);
            % NOT MEASURED IS NOT ZERO, AND THE REASON IS READABLE FROM
            % THE RUN. theta is sampled only while the corrector is still
            % contracting above roundoff, so with one corrector iteration
            % there is never a second correction to form a ratio with, and
            % with more there may be none left above the floor. Printing a
            % bare 0 for either invited the best possible reading of the
            % least informative outcome (decision D-233). Rule R3: derive
            % the words from what the run holds.
            if isnan(d.Contraction)
                why = iWhyNoContraction( ...
                    iFormulationOf(obj.Sums), obj.Options.CorrectorIters);
                lines(end + 1) = sprintf("  contraction  not measured%s", ...
                    why);
            else
                lines(end + 1) = sprintf("  contraction  %.3g%s", ...
                    d.Contraction, gjToolbox.internal.ternary(d.Contraction > 0.5, ...
                    "   WEAK - the step is large for this order", ""));
            end
            lines(end + 1) = sprintf("  startup      %d iterations", ...
                d.StartupIterations);
            if isfield(d, 'Picard')
                % A PICARD RUN'S COST IS ITS ITERATION COUNT, and the
                % startup line above says 0 because there is no startup
                % (decision D-204).
                lines(end + 1) = sprintf("  picard       %d iterations " + ...
                    "worst, %d total, degree %d%s", ...
                    d.Picard.WorstIterations, d.Picard.TotalIterations, ...
                    d.Picard.Degree, gjToolbox.internal.ternary(d.Picard.Parallel, ...
                    ", nodes in parallel", ""));
            end
            if isfield(d, 'Steps')
                % AN ADAPTIVE RUN'S COST IS ITS STEP COUNT, not the grid's
                % (decision D-200). Reading "1440 nodes" off the header and
                % assuming 1440 steps is exactly the mistake this line stops.
                lines(end + 1) = sprintf("  steps        %d taken, %d " + ...
                    "rejected, h in [%.4g, %.4g] s", d.Steps.Taken, ...
                    d.Steps.Rejected, d.Steps.Min, d.Steps.Max);
            end
            if d.Rectifications > 0
                lines(end + 1) = sprintf( ...
                    "  rectified    %d time(s), analytically", ...
                    d.Rectifications);
            end
            if ~isempty(obj.Output.T)
                lines(end + 1) = sprintf("  output       %d time(s) of %d " + ...
                    "requested", numel(obj.Output.T), ...
                    numel(obj.Options.OutputTimes));
            end
            if isfield(d, 'CondPhi') && isfinite(d.CondPhi.Final)
                lines(end + 1) = sprintf( ...
                    "  cond(Phi)    final %.3g, worst %.3g", ...
                    d.CondPhi.Final, d.CondPhi.Max);
            end
            if d.DiscontinuitiesFlagged > 0
                lines(end + 1) = sprintf( ...
                    "  SMOOTHNESS   %d undeclared discontinuity flag(s)", ...
                    d.DiscontinuitiesFlagged);
                if isfield(d, 'DiscontinuityTimes') && ...
                        ~isempty(d.DiscontinuityTimes)
                    lines(end + 1) = sprintf( ...
                        "               the first at %.17g s", ...
                        d.DiscontinuityTimes(1));
                end
            end
            if ~isempty(obj.Events.T)
                lines(end + 1) = sprintf("  events       %d located", ...
                    numel(obj.Events.T));
            end
            if ~isempty(d.Warnings)
                lines(end + 1) = "  warnings";
                for w = d.Warnings(:).'
                    lines(end + 1) = "    " + w;                 %#ok<AGROW>
                end
            end
            lines(end + 1) = sprintf("  wall time    %.3g s", d.WallTime);

            text = strjoin(lines, newline);
            if nargout == 0
                fprintf("%s\n", text);
            else
                out = text;
            end
        end

        function obj = append(obj, other)
            %APPEND Concatenate a contiguous arc, checking that it is one.
            arguments
                obj (1, 1) gjToolbox.Solution
                other (1, 1) gjToolbox.Solution
            end
            % A FORMULATION MISMATCH IS A CATEGORY ERROR, and it is
            % checked before contiguity because two such arcs CAN meet
            % smoothly in time and space and still be two different
            % integrators' answers. The joined Solution would carry one
            % window and claim the other's provenance. Decision D-87.
            mine = iFormulationOf(obj.Sums);
            theirs = iFormulationOf(other.Sums);
            if mine ~= theirs
                error('gjToolbox:solution:formulation', ...
                    ['These arcs were produced by different ' ...
                     'formulations, "%s" and "%s". append() joins one ' ...
                     'integrator''s arc to its own continuation; the ' ...
                     'result here would be a trajectory neither kernel ' ...
                     'computed, carrying one of the two windows.'], ...
                    mine, theirs);
            end
            % ONE AXIS AND ONE STEP, OR THE JOINED ROWS MEAN NOTHING. The
            % joined Solution keeps this arc's grid, and every later eval()
            % reads the other arc's rows through it (D-159).
            sameAxis = (isnat(obj.Grid.Epoch) && isnat(other.Grid.Epoch)) || ...
                (~isnat(obj.Grid.Epoch) && ~isnat(other.Grid.Epoch) && ...
                obj.Grid.Epoch == other.Grid.Epoch);
            if ~sameAxis || other.Grid.Step ~= obj.Grid.Step
                error('gjToolbox:solution:discontinuous', ...
                    ['The arcs are not on one axis with one step: epochs ' ...
                     '%s and %s, steps %.17g s and %.17g s. append joins an ' ...
                     'arc to its own continuation, whose times are on the ' ...
                     'same axis and whose nodes are the same step apart.'], ...
                    iEpochText(obj.Grid.Epoch), iEpochText(other.Grid.Epoch), ...
                    obj.Grid.Step, other.Grid.Step);
            end
            % AT THE JOIN NODE: the second arc's first row is this arc's last
            % node, which every run - a restart included - reports (D-160).
            gap = other.T(1) - obj.T(end);
            if abs(gap) > 4 * eps * max(abs(obj.T(end)), abs(obj.Grid.Step))
                error('gjToolbox:solution:discontinuous', ...
                    ['The second arc starts at %.17g s and the first ' ...
                     'ends at %.17g s, a gap of %.3g s. append joins ' ...
                     'CONTIGUOUS arcs at the node they share; it does not ' ...
                     'interpolate across a hole.'], other.T(1), obj.T(end), ...
                    gap);
            end
            jump = norm(other.R(1, :) - obj.R(end, :));
            scale = max(norm(obj.R(end, :)), realmin);
            if jump / scale > 1e-9
                error('gjToolbox:solution:discontinuous', ...
                    ['The two arcs meet in time but not in space: the ' ...
                     'position jumps by %.3g m, which is %.3g relative. ' ...
                     'Joining them would produce a trajectory neither ' ...
                     'run computed.'], jump, jump / scale);
            end
            fields = struct();
            for f = ["Grid", "ColumnMap", "Coefficients", "Options", ...
                    "Plan", "Dynamics"]
                fields.(f) = obj.(f);
            end
            fields.T = [obj.T; other.T(2:end)];
            % INTEGER ARITHMETIC, NOT A ROUNDING: the other arc's nodes,
            % counted on from this arc's last one.
            fields.Nodes = [obj.Nodes; ...
                obj.Nodes(end) + (other.Nodes(2:end) - other.Nodes(1))];
            fields.R = [obj.R; other.R(2:end, :)];
            fields.V = [obj.V; other.V(2:end, :)];
            fields.A = [obj.A; other.A(2:end, :)];
            if isempty(obj.RColumns) || isempty(other.RColumns)
                fields.RColumns = [];
                fields.VColumns = [];
            else
                fields.RColumns = cat(3, obj.RColumns, ...
                    other.RColumns(:, :, 2:end));
                fields.VColumns = cat(3, obj.VColumns, other.VColumns(:, :, 2:end));
            end
            fields.Sums = other.Sums;
            fields.ClosedWindows = obj.ClosedWindows;
            shift = obj.Nodes(end) - other.Nodes(1);
            for f = ["Parameter", "Node", "Time", "Cond"]
                add = other.ClosedWindows.(f);
                if f == "Node"
                    add = add + shift;
                end
                fields.ClosedWindows.(f) = [obj.ClosedWindows.(f), add];
            end
            fields.ClosedWindows.S = [obj.ClosedWindows.S, other.ClosedWindows.S];
            fields.Restarts = struct( ...
                'Node', [obj.Restarts.Node; other.Restarts.Node + shift], ...
                'A', [obj.Restarts.A; other.Restarts.A]);
            fields.Output = obj.Output;
            for f = ["T", "R", "V", "A"]
                fields.Output.(f) = [obj.Output.(f); other.Output.(f)];
            end
            fields.ClosedWindows.Phi = cat(3, obj.ClosedWindows.Phi, ...
                other.ClosedWindows.Phi);
            fields.Events = iJoinEvents(obj.Events, other.Events);
            fields.Diagnostics = iJoinDiagnostics(obj.Diagnostics, ...
                other.Diagnostics);
            obj = gjToolbox.Solution(fields);
        end

        function sol = restart(obj, dyn, tspan)
            %RESTART Continue from the STORED SUMS. No new startup.
            %   This is the method the stored sums exist for, and
            %   reproducing a single long run bit for bit is the strongest
            %   available statement that they are right.
            arguments
                obj (1, 1) gjToolbox.Solution
                dyn (1, 1) gjToolbox.Dynamics
                tspan (1, 2) double
            end
            % THE STORED SUMS ARE THE SUMMED KERNEL'S, and only it can
            % resume from them. gjToolbox.altStormerCowell stores an
            % acceleration window and no sums, so a seeded startup would
            % rebuild sHalf and S from that window and continue with the
            % summed recursion - a perfectly convergent arc, and not a
            % continuation of the one that was run. Refusing is the only
            % honest answer; re-running the ordinate form from the final
            % state is what the caller wants. Decision D-87.
            % THE WINDOWS ARE THIS RUN'S. A continuation plans its own over
            % its own span, and its carried columns would start from values
            % that belong to parameters it does not know (decision D-187).
            if ~isempty(obj.ColumnMap.Parameter)
                error('gjToolbox:solution:restartParams', ...
                    ['This run carried %d sensitivity column(s) for %d ' ...
                     'declared parameter(s). restart() would lay out the ' ...
                     'continuation''s windows over columns holding this ' ...
                     'run''s parameters. Propagate the next arc afresh from ' ...
                     'sol.R(end, :) and sol.V(end, :).'], ...
                    numel(obj.ColumnMap.Parameter), ...
                    height(obj.Plan.ActivationSchedule));
            end
            form = iFormulationOf(obj.Sums);
            if form ~= "summed"
                error('gjToolbox:solution:formulation', ...
                    ['This solution was produced by the "%s" ' ...
                     'formulation, which stores no running sums. ' ...
                     'restart() continues the summed Gauss-Jackson ' ...
                     'kernel from ITS sums; there is nothing here for it ' ...
                     'to continue. Call the same integrator again from ' ...
                     'sol.R(end, :) and sol.V(end, :).'], form);
            end
            % THE CONTINUATION STARTS WHERE THE SUMS END. The seeded startup
            % puts the stored sums at the new grid's node 0, which is
            % tspan(1) whatever it is, so [0 600] after an arc ending at 600
            % s relabelled the states of 600..1200 as 0..600: 4.7e6 m off on
            % a LEO arc, and no error (decision D-282). The node is the one the sums
            % were stored at, and the tolerance is eval's, the roundoff of a
            % node time.
            last = obj.Grid.offset(obj.Sums.Node);
            tol = 4 * eps * max(abs(last), abs(obj.Grid.Step));
            if ~(abs(tspan(1) - last) <= tol)
                error('gjToolbox:solution:restartStart', ...
                    ['restart() continues from the stored sums, which belong ' ...
                     'to this arc''s last node at %.17g s, and was given a ' ...
                     'span starting at %.17g s. Start the continuation ' ...
                     'there: [%.17g t1].'], last, tspan(1), last);
            end

            % AN ENCKE SOLUTION'S CONIC TRAVELS WITH ITS SUMS. The stored
            % sums are expressed in the conic that was in force when the arc
            % ended - which, after a rectification, is not the one the
            % caller constructed. Putting that conic onto the supplied
            % dynamics is the only reading under which the resumed arc means
            % anything; re-osculating instead would make restart() agree
            % with a single long run to a few metres rather than to the last
            % bit, and the bit is the whole claim.
            stored = gjToolbox.EnckeSource.locate(obj.Dynamics);
            live = gjToolbox.EnckeSource.locate(dyn);
            if xor(isempty(stored), isempty(live))
                error('gjToolbox:encke:resume', ...
                    ['This solution was produced %s an Encke reference ' ...
                     'and DYN %s one. The stored sums are expressed in ' ...
                     'the coordinates the kernel carried - deviations for ' ...
                     'an Encke run, the trajectory otherwise - so ' ...
                     'resuming across that change would continue from ' ...
                     'sums that mean something else, silently and by a ' ...
                     'whole orbit radius.'], ...
                    gjToolbox.internal.ternary(isempty(stored), "without", "with"), ...
                    gjToolbox.internal.ternary(isempty(live), "has none", "has"));
            end
            if ~isempty(stored)
                % ONLY THE CONIC TRAVELS, AND IT TRAVELS UNSHIFTED. The
                % caller's dynamics keeps its own budget and its own inner
                % model; what it cannot know is which conic the stored sums
                % belong to, which after a rectification is not the one it
                % was constructed with. Its epoch is a time on the same axis
                % as the next arc's, so it means the same thing there
                % (D-159, which retired D-65's shift).
                dyn = gjToolbox.EnckeSource.rebind(dyn, ...
                    live.withConic(stored));
            end
            opts = gjToolbox.Options(obj.Options, Startup = "seeded");
            sol = gjToolbox.propagate(dyn, tspan, obj.R(end, :).', ...
                obj.V(end, :).', opts, Resume = obj.Sums);
        end

        function export(obj, filename)
            %EXPORT Write the trajectory to .mat or .csv.
            arguments
                obj (1, 1) gjToolbox.Solution
                filename (1, 1) string
            end
            [~, ~, ext] = fileparts(filename);
            switch lower(ext)
                case ".mat"
                    solution = obj;
                    save(filename, 'solution');
                case ".csv"
                    names = ["t", "x", "y", "z", "vx", "vy", "vz"];
                    n = size(obj.R, 2);
                    % THE COLUMNS ARE NAMED FOR THREE COMPONENTS AT MOST
                    % (decision D-316); a longer state used to fail inside
                    % the name indexing below with MATLAB:badsubscript.
                    if n > 3
                        error('gjToolbox:solution:export', ...
                            ['A .csv names its columns x, y, z and vx, vy, ' ...
                             'vz, so it holds a state of at most three ' ...
                             'components; this one has %d. Export to .mat, ' ...
                             'which keeps the whole Solution.'], n);
                    end
                    keep = [1, 1 + (1:n), 4 + (1:n)];
                    rows = array2table([obj.T, obj.R, obj.V], ...
                        'VariableNames', cellstr(names(keep(1:1 + 2 * n))));
                    writetable(rows, filename);
                otherwise
                    error('gjToolbox:solution:export', ...
                        ['Only .mat and .csv are supported; got "%s". A ' ...
                         'format this toolbox cannot read back is a ' ...
                         'format it should not write.'], ext);
            end
        end
    end

    methods (Static, Hidden)
        function [r, v, a] = interpolateRows(grid, C, nodes, R, V, A, tq, ...
                first, last, restarts)
            %INTERPOLATEROWS THE dense output, on whatever contiguous rows exist.
            %   ONE COMPUTATION, TWO CALLERS: eval on a Solution's rows, and
            %   gjToolbox.propagate answering Options.OutputTimes from the
            %   rows the run holds at the moment - so the two agree to the bit
            %   (decision D-190). FIRST and LAST are the arc's first and last
            %   nodes, which bound the base node; NODES, R, V and A are the
            %   rows at hand, and every query's stencil must lie inside them.
            %   ONE MATRIX MULTIPLY PER GROUP, not per query: a thirty-day arc
            %   queried at every second is 2.6 million points.
            %
            %   AND THE GROUPS ARE FOUND BY SORTING ONCE, not by scanning the
            %   queries once per group. That grouping is right and the
            %   indexing was not: `base == g` inside the loop reads all K
            %   queries for every distinct base node, so the cost was
            %   O(groups x K) - and since a longer arc has more nodes, a
            %   query got DEARER the longer the arc it was asked of. Measured
            %   at 5e4 queries: 0.89 us each over 61 nodes against 5.36 us
            %   each over 1441, for identical work per query. Sorting makes
            %   it O(K log K + groups), and the arithmetic is untouched - the
            %   same stencils, the same coreInterpolant calls, the same
            %   answers to the bit (decision D-221).
            %
            %   RESTARTS (optional, .Node and .A as Solution.Restarts) keep
            %   every stencil on one side of a declared restart: the base is
            %   held at restart + M - 1, and a stencil that opens at a
            %   restart node reads the acceleration of the side it opens
            %   (decision D-262).
            if nargin < 10
                restarts = gjToolbox.Solution.noRestarts(size(R, 2));
            end
            n = size(R, 2);
            K = numel(tq);
            r = zeros(K, n);
            v = zeros(K, n);
            a = zeros(K, n);
            M = C.M;
            k = grid.indexOf(tq);
            % CEIL, NOT FLOOR: THE STENCIL ENDS AT THE BASE NODE. The
            % interpolant is built on the M nodes UP TO and including the
            % base, so a query must sit at or before it - sigma in
            % [-(M-1), 0]. Bracketing from below put every query strictly
            % between two nodes at sigma in (0, 1): one step of FORWARD
            % EXTRAPOLATION off the end of the stencil, which coreInterpolant
            % allows for event refinement and warns about. Decision D-62.
            base = gjToolbox.Solution.baseNode(k, M, first, last, restarts.Node);
            % THE INTEGRAL STARTS AT THE NODE AT OR AFTER THE QUERY, which is
            % the window's last node everywhere except in a segment's first
            % M - 1 intervals, where the window cannot end there. Starting
            % from the window's far end instead carried the polynomial's
            % error back across up to M - 1 intervals: 12x the interior at
            % order 8 and 5.8x at order 4 with h = 60 s, 20x at order 12
            % with h = 180 s (decision D-263).
            % From the stored state at the node after the query the
            % integral crosses at most one interval, as in the interior, and
            % a query on a node returns that node's row to the bit.
            from = min(ceil(k), base);
            % SORTED ONCE, then walked in contiguous runs, one per window
            % and starting node. MATLAB's sort is stable, so the queries
            % inside a group keep the order they were given and each still
            % receives its own sigma and its own row.
            [ordered, ord] = sort(base(:).' * M + (base(:).' - from(:).'));
            breaks = [1, find(diff(ordered) ~= 0) + 1, numel(ordered) + 1];
            breaks = breaks(1:min(end, K + 1));       % no queries, no groups
            for j = 1:numel(breaks) - 1
                idx = ord(breaks(j):breaks(j + 1) - 1);
                g = base(idx(1));
                b = from(idx(1));
                row = g - nodes(1) + 1;
                Aw = A((row - M + 1):row, :);
                % A STENCIL THAT OPENS AT A RESTART reads the acceleration
                % of the side it opens, not the row's, which is the side the
                % node closed (decision D-262).
                opens = find(restarts.Node == g - M + 1, 1);
                if ~isempty(opens)
                    Aw(1, :) = restarts.A(opens, :);
                end
                state = struct('Aw', reshape(Aw.', n, M), ...
                    'Slot', M, 'n', n, 'm', 1, 'M', M, 'h', grid.Step, ...
                    'R', R(row - g + b, :).', 'V', V(row - g + b, :).');
                sigma = k(idx) - b;
                [Rq, Vq, Aq] = gjToolbox.internal.coreInterpolant(state, C, ...
                    sigma, Base = C.nodes(end) - (g - b));
                r(idx, :) = reshape(Rq(:, 1, :), n, []).';
                v(idx, :) = reshape(Vq(:, 1, :), n, []).';
                a(idx, :) = reshape(Aq(:, 1, :), n, []).';
            end
        end

        function base = baseNode(k, M, first, last, restartNodes)
            %BASENODE The node a query's stencil ends at, on one side only.
            %   THE ONE RULE eval and Options.OutputTimes both apply. A query
            %   at fractional node K takes the node at or after it, held at
            %   least M - 1 nodes past the node its segment OPENS at - the
            %   arc's first, or the last declared restart before K - and at
            %   most at LAST. Without restarts this is the rule of D-62
            %   unchanged; with them no stencil reaches back across one
            %   (decision D-262).
            %   INPUTS   k             double [1xK]  fractional node indices
            %            M             double [1x1]  stencil size
            %            first, last   double [1x1]  the arc's end nodes
            %            restartNodes  double [Px1]  declared restart nodes
            %   OUTPUTS  base          double [1xK]
            opens = first + zeros(size(k));
            for p = sort(restartNodes(:).')
                opens(k > p) = p;
            end
            base = min(max(ceil(k), opens + M - 1), last);
        end

        function out = noRestarts(n)
            %NORESTARTS The Restarts of a run that declared none.
            out = struct('Node', zeros(0, 1), 'A', zeros(0, n));
        end

        function out = noOutput(n)
            %NOOUTPUT The Output of a run that answered no output time.
            out = struct('T', zeros(0, 1), 'R', zeros(0, n), ...
                'V', zeros(0, n), 'A', zeros(0, n));
        end
    end

    methods (Access = private)
        function k = storedRow(obj, t, what)
            %STOREDROW The row stored AT time T, or a refusal that says why.
            %   NOT THE NEAREST ROW: a time between nodes or outside the arc
            %   is refused, never answered with a neighbour's matrix
            %   (decision D-166). The tolerance is eval's - the roundoff of a
            %   node time - so a node time one ulp off is the node, and
            %   nothing further is.
            ends = sort([obj.T(1), obj.T(end)]);
            tol = 4 * eps * max(abs(t), abs(obj.Grid.Step));
            % NOT FINITE IS OUTSIDE. NaN failed both comparisons and then
            % the nearest-row search, which picked row 1, and -Inf made the
            % tolerance infinite: stm(0, NaN) returned eye(6) (D-283).
            if ~isfinite(t) || t < ends(1) - tol || t > ends(2) + tol
                error('gjToolbox:solution:outside', ...
                    ['%s was asked for %.17g s, outside the arc [%.17g ' ...
                     '%.17g]. The solution says nothing there and will not ' ...
                     'pretend to.'], what, t, ends(1), ends(2));
            end
            [gap, k] = min(abs(obj.T - t));
            if gap > tol
                before = max(obj.T(obj.T < t));
                after = min(obj.T(obj.T > t));
                error('gjToolbox:solution:offNode', ...
                    ['%s was asked for %.17g s, which is not a stored node: ' ...
                     'the nodes either side are %.17g s and %.17g s. It ' ...
                     'answers at the nodes a solution stores; between them ' ...
                     'it would need each column''s acceleration history, ' ...
                     'which is not stored.'], what, t, before, after);
            end
        end

        function P = phiAt(obj, t)
            %PHIAT Phi(t, t0) as a 2n-by-2n matrix, from the stored columns.
            if isempty(obj.RColumns)
                error('gjToolbox:solution:noHistory', ...
                    ['The state transition matrix needs the full column ' ...
                     'history and the output policy discarded it.']);
            end
            map = obj.ColumnMap;
            k = obj.storedRow(t, 'stm');
            cols = [map.PhiR, map.PhiV];
            P = [obj.RColumns(:, cols, k); obj.VColumns(:, cols, k)];
        end
    end
end

% =========================================================================
function [r, v, a] = iInterpolate(sol, tq)
%IINTERPOLATE Dense output on this solution's own rows.
% ROWS ARE READ THROUGH THE NODES THEY RECORD, and nothing assumes row 1 is
% node 0 (D-159). Every history propagate stores begins at its own grid's
% node 0 - a resumed arc included, since it reports its join node (D-160). A
% history that does not begin at node 0 (tSolution builds one) is read
% through its record here. The window is M consecutive ROWS, so it is M
% consecutive NODES only when the rows are contiguous, and that is checked
% rather than assumed.
nodes = sol.Nodes;
if any(diff(nodes) ~= 1)
    error('gjToolbox:solution:noHistory', ...
        ['eval needs a contiguous node history and this solution''s rows ' ...
         'skip nodes. Re-run with OutputSelection = "all".']);
end
C = gjToolbox.coeffTables(sol.Coefficients.Order);
[r, v, a] = gjToolbox.Solution.interpolateRows(sol.Grid, C, nodes, sol.R, ...
    sol.V, sol.A, tq, nodes(1), nodes(end), sol.Restarts);
end

% =========================================================================
function text = iEpochText(epoch)
%IEPOCHTEXT An epoch for a message. NaT has no text, and sprintf refuses it.
if isnat(epoch)
    text = "none";
else
    text = string(epoch, 'yyyy-MM-dd HH:mm:ss.SSS');
end
end

% =========================================================================
function closed = iNoClosed()
%INOCLOSED The record of a run that closed no sensitivity window.
closed = struct('Parameter', zeros(1, 0), 'Node', zeros(1, 0), ...
    'Time', zeros(1, 0), 'S', [], 'Phi', [], 'Cond', zeros(1, 0));
end

% =========================================================================
function text = iSelectionText(opts)
%ISELECTIONTEXT The output policy as a message says it. A NAME IS QUOTED, AND
%   AN INDEX VECTOR IS COUNTED: sprintf's %s turns the vector [0 30 60] into
%   three control characters, which is not a diagnosis (decision D-178).
sel = opts.OutputSelection;
if isnumeric(sel)
    text = sprintf('of %d listed nodes', numel(sel));
else
    text = sprintf('"%s"', sel);
end
end

% =========================================================================
function nodes = iNodesOf(grid, T)
%INODESOF The node of every row, recovered from its time on GRID.
%   Only for a Solution built without the record. indexOf carries the node
%   time's residual, so a row the integrator put on the grid comes back
%   within a few ulp of its integer; a row further off than 1e-6 of a step is
%   not on this grid, and saying so is better than rounding it onto one.
nodes = zeros(numel(T), 1);
if isempty(T)
    return
end
k = grid.indexOf(reshape(T, 1, []));
nodes = reshape(round(k), [], 1);
off = abs(k(:) - nodes) > 1e-6;
if any(off)
    error('gjToolbox:solution:fields', ...
        ['Row %d of T, %.17g s, is not a node of the solution''s grid ' ...
         '(%.9g steps from its origin), so the row cannot be read through ' ...
         'the node it belongs to.'], find(off, 1), T(find(off, 1)), ...
        k(find(off, 1)));
end
end

% =========================================================================
function E = iJoinEvents(a, b)
%IJOINEVENTS Concatenate two event records.
E = struct('T', [a.T, b.T], 'R', cat(3, a.R, b.R), ...
    'V', cat(3, a.V, b.V), 'Index', [a.Index, b.Index]);
end

% =========================================================================
function d = iJoinDiagnostics(a, b)
%IJOINDIAGNOSTICS Sum what adds, take the worst of what does not.
d = a;
d.ForceEvals.total = a.ForceEvals.total + b.ForceEvals.total;
fields = string(fieldnames(a.ForceEvals.byPhase)).';
for f = fields
    d.ForceEvals.byPhase.(f) = a.ForceEvals.byPhase.(f) + ...
        b.ForceEvals.byPhase.(f);
end
d.LteMax = max(a.LteMax, b.LteMax);
d.LteMean = (a.LteMean + b.LteMean) / 2;
% max OMITS NaN, which is exactly the rule a merge wants: a segment that
% measured nothing must not outvote one that did, and two that measured
% nothing must stay unmeasured (decision D-233).
d.Contraction = max(a.Contraction, b.Contraction);
d.StartupIterations = a.StartupIterations + b.StartupIterations;
d.StartupNodes = a.StartupNodes + b.StartupNodes;
d.Rectifications = a.Rectifications + b.Rectifications;
d.WallTime = a.WallTime + b.WallTime;
d.DiscontinuitiesFlagged = a.DiscontinuitiesFlagged + ...
    b.DiscontinuitiesFlagged;
% THE FIELDS LATER DECISIONS ADDED, joined where both arcs carry them: the
% flag times in order (D-193), and cond(Phi) as the joined arc's - its last
% Phi is the second arc's, its closings both arcs' (D-187).
if isfield(a, 'DiscontinuityTimes') && isfield(b, 'DiscontinuityTimes')
    d.DiscontinuityTimes = [a.DiscontinuityTimes, b.DiscontinuityTimes];
end
if isfield(a, 'CondPhi') && isfield(b, 'CondPhi')
    d.CondPhi = struct('Final', b.CondPhi.Final, ...
        'Closed', [a.CondPhi.Closed, b.CondPhi.Closed], ...
        'Max', max([a.CondPhi.Max, b.CondPhi.Max]));
end
% A PICARD RUN'S ITERATION RECORD (D-204): the worst of the two, the
% totals added, the second arc's degree.
if isfield(a, 'Picard') && isfield(b, 'Picard')
    d.Picard = struct( ...
        'WorstIterations', max(a.Picard.WorstIterations, ...
            b.Picard.WorstIterations), ...
        'TotalIterations', a.Picard.TotalIterations + ...
            b.Picard.TotalIterations, ...
        'Degree', b.Picard.Degree, ...
        'Parallel', a.Picard.Parallel || b.Picard.Parallel);
end
% AN ADAPTIVE RUN'S STEP RECORD (D-200): the counts add, the extremes are
% the extremes of the two. A joined arc whose step count came from one half
% alone would understate the cost of exactly the runs this field exists to
% explain.
if isfield(a, 'Steps') && isfield(b, 'Steps')
    d.Steps = struct('Taken', a.Steps.Taken + b.Steps.Taken, ...
        'Rejected', a.Steps.Rejected + b.Steps.Rejected, ...
        'Min', min(a.Steps.Min, b.Steps.Min), ...
        'Max', max(a.Steps.Max, b.Steps.Max));
end
d.Warnings = [a.Warnings(:); b.Warnings(:)];
end

% =========================================================================
function line = iHeaderFor(form)
%IHEADERFOR The one place a formulation becomes a sentence.
%   ONE AUTHORITY (rule R1): a second integrator's name spelled in a second
%   place is how a report comes to describe the wrong method. An unknown
%   marker is NAMED rather than guessed at, because a solution written by a
%   newer version than this one is exactly the case where a guess would be
%   confidently wrong.
switch form
    case "summed"
        line = "Gauss-Jackson solution, doubly summed";
    case "ordinate"
        line = "Stormer-Cowell solution, ORDINATE form - NOT the " + ...
            "recommended kernel";
    case "collocation"
        line = "Gauss-Legendre collocation solution, SYMPLECTIC - a " + ...
            "cross-check, not the cheaper kernel";
    case "rkn"
        line = "Runge-Kutta-Nystrom 12(10) solution, ADAPTIVE STEP - a " + ...
            "one-step cross-check, reported on the plan's grid";
    case "picard"
        line = "Chebyshev-Picard solution, PARALLELISABLE OVER NODES - " + ...
            "expensive in serial, and the dense output is the expansion";
    otherwise
        line = "Solution of unrecognised formulation """ + form + """";
end
end

% =========================================================================
function label = iMethodOrder(obj)
%IMETHODORDER The order of the METHOD that ran, as report text.
%   Coefficients describes the INTERPOLANT (decision D-207), so it is the
%   right answer only for a formulation whose interpolant IS its own
%   stencil. A Picard run is described by its Chebyshev DEGREE, which is
%   not an order and is reported as a degree (decision D-318) - which keeps
%   the report line naming the method rather than the interpolant it
%   happens to be readable through.
if isstruct(obj.Sums) && isfield(obj.Sums, 'Degree')
    label = sprintf("degree %d", obj.Sums.Degree);
else
    label = sprintf("order %d", obj.Coefficients.Order);
end
end

% =========================================================================
function f = iFormulationOf(sums)
%IFORMULATIONOF The marker, or "summed" for a solution that predates it.
%   BACKWARD COMPATIBILITY IS THE WHOLE REASON THIS IS A FUNCTION. A
%   Solution saved before the marker existed has no field, and it was the
%   summed kernel that produced it - there was no other kernel. Defaulting
%   here, in one place, keeps that reading out of every caller.
if isstruct(sums) && isfield(sums, 'Formulation')
    f = string(sums.Formulation);
else
    f = "summed";
end
end

% =========================================================================
function why = iWhyNoContraction(form, correctorIters)
%IWHYNOCONTRACTION The parenthetical after "not measured", or none.
%   ONLY THE METHODS THAT HAVE A CORRECTOR MAY BE GIVEN A CORRECTOR'S
%   REASON. The first version of this text read opts.CorrectorIters
%   unconditionally, so gjToolbox.altRkn1210 - an explicit
%   Runge-Kutta-Nystrom pair that iterates nothing - and
%   gjToolbox.altMcpi - Picard, whose iteration is not a corrector -
%   both reported "not measured (one corrector iteration)". They set
%   Contraction to NaN because the quantity does not apply to them at
%   all, and CorrectorIters is simply its default for a field they never
%   read. A diagnostic is a claim (rule R3), and that one was false.
%
%   Formulations, and what NaN means for each:
%     summed, ordinate  a corrector governed by opts.CorrectorIters, so
%                       the iteration count is the reason.
%     collocation       an iterated collocation solve, NOT keyed to
%                       CorrectorIters; it converged below the floor.
%     rkn, picard       no corrector exists; the field is not applicable.
switch form
    case {"summed", "ordinate"}
        if correctorIters <= 1
            why = " (one corrector iteration)";
        else
            why = " (converged below roundoff)";
        end
    case "collocation"
        why = " (the collocation solve converged below roundoff)";
    case {"rkn", "picard"}
        why = " (this method has no corrector)";
    otherwise
        why = "";
end
end
