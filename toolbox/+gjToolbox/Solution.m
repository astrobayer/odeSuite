classdef Solution
%SOLUTION The immutable result of a propagation.
%   Returned by gjToolbox.propagate (and by every alternative integrator of
%   the toolbox, so that they are drop-in substitutes): the stored history,
%   the samples at the requested output times, the located events, the
%   closed-bucket sensitivity store, the final running sums (an EXACT
%   continuation), the diagnostics, and the plan every result was built
%   from (handover L6.2, decision D-51). Nothing here can be changed after
%   construction; every method that needs what an output policy did not
%   keep errors instead of failing on an index.
%
%   TIME. Every offset is an ARC offset in SI seconds, 0 at the start of
%   the arc, with Epoch the TAI instant of 0 (project decision Q5: never a
%   leap second, never a time-scale conversion). datetime(sol, t) gives the
%   TAI instant of an offset.
%
%   SYNTAX
%     sol = gjToolbox.propagate(...)
%     [r, v, a] = sol.eval(tq)
%     Phi = sol.stm(t1, t2)
%     S   = sol.sensitivity(t)
%     [c, drift] = sol.invariants(fcn)
%     sol.report()
%     sol2 = sol.append(next)
%     sol2 = sol.restart(tspan)
%     sol.plot()
%     sol.export(filename)
%     d = sol.datetime(t)
%
%   PROPERTIES
%     All read-only.
%     Epoch          datetime  [1 x 1]      TAI, unzoned: arc offset 0.
%     Direction      double    [1 x 1]      +1 forward, -1 backward.
%     Plans          cell      [1 x P]      The gjToolbox.Plan of each arc
%                                           (one, or more after append).
%     PlanOffsets    double    [1 x P]      Where each plan's own offset 0
%                                           sits on this solution's axis.
%     Nodes          double    [N x 1]      Global node index of each stored
%                                           row (NaN for a terminal event's
%                                           row).
%     T              double    [N x 1]      Arc offsets of the rows, s.
%     R, V, A        double    [N x n]      Trajectory column at the rows:
%                                           m, m/s, m/s^2.
%     Y              struct | []            Full state history .R .V .A
%                                           double [n x m x N] when the
%                                           output policy stored it; []
%                                           when reduced ("nodes").
%     Columns        struct    [1 x 1]      The ColumnMap of
%                                           gjToolbox.modelVariational.
%     ParameterSpec  struct    [1 x 1]      The prepared source's.
%     Samples        struct    [1 x 1]      .T [Q x 1] the OutputTimes as
%                                           arc offsets; .R .V .A [Q x n].
%     Events         struct    [1 x 1]      .T [E x 1], .Index, .Terminal,
%                                           .R .V [E x n].
%     Sensitivities  struct    [1 x W]      Closed windows: .Parameter,
%                                           .CloseOffset, .S [2n x 1],
%                                           .Phi [2n x 2n] at the close.
%     Sums           struct    [1 x 1]      The final kernel state (ring
%                                           buffer, compensated sums) with
%                                           .segment and .offset: what
%                                           restart continues from.
%     Terminated     logical   [1 x 1]      A terminal event ended the run.
%     Coefficients   struct    [1 x 1]      .order .M .source .version.
%     Options        gjToolbox.Options [1 x 1]
%     Dynamics       struct    [1 x 1]      A VALUE snapshot: .SourceClass,
%                                           .Source (the prepared source),
%                                           .Binding, .HasGradient,
%                                           .ForceEvals (the budget counts).
%     Diagnostics    struct    [1 x 1]      .forceEvals (by phase, .total),
%                                           .steps, .startupIters, .lteMax,
%                                           .lteMean, .ltePosition [1 x K],
%                                           .contraction, .reseeds and
%                                           .restarts (tables), .warnings
%                                           (string), .terminatedAt,
%                                           .stoppedByOutputFcn,
%                                           .discontinuitiesFlagged,
%                                           .suspectNodes, .wallTime.
%
%   METHODS
%     Solution     Constructor. INPUT s, a struct with one field per
%                  property (gjToolbox.propagate builds it).
%     eval         INPUT tq double [any shape] arc offsets, or datetime.
%                  OUTPUTS r, v, a double [Q x n] from the native
%                  interpolant over the stored nodes (consistent r, v).
%     stm          INPUTS t1, t2 double [1 x 1]. OUTPUT Phi [2n x 2n] =
%                  Phi(t2, t0) Phi(t1, t0)^-1 from the stored STM columns.
%     sensitivity  INPUT t double [1 x 1]. OUTPUT S [2n x W] for the
%                  windowed parameters in spec order: zero before a
%                  window, the carried column inside it, the reconstruction
%                  Phi(t, t0) Phi(tj, t0)^-1 S(tj) after its close.
%     invariants   INPUT fcn @(t, r, v) -> scalar. OUTPUTS c [N x 1] at the
%                  stored rows and drift = (c - c(1)) / max(|c(1)|, tiny)
%                  (D-57: the built-ins are L7.1's).
%     report       Print (no output) or return (one output, string) the
%                  numerical health report: order, steps, nodes, force
%                  evaluations, error estimate, contraction, reseeds,
%                  events, warnings, wall time.
%     append       INPUT next gjToolbox.Solution whose arc starts where
%                  this one ends (same epoch instant, same state, same
%                  order). OUTPUT one solution over both arcs.
%     restart      INPUT tspan double [1 x 2] arc offsets, tspan(1) the
%                  end of this arc. OUTPUT the continuation, integrated
%                  from Sums with no new startup (D-54): the same options
%                  but OutputTimes and Restarts cleared and Epoch moved.
%     plot         Position and velocity components and the error estimate
%                  against T, in a new figure (D-57: no ground track).
%     export       INPUT filename ending in .mat (every property, as a
%                  struct) or .csv (T, R, V columns with a header).
%     datetime     INPUT t double [any shape] arc offsets. OUTPUT datetime
%                  [same shape], TAI.
%
%   ERRORS
%     gjToolbox:solution:fields      The constructor struct lacks a
%                                    property or carries an unknown one.
%     gjToolbox:solution:reduced     The output policy did not keep what
%                                    the method needs (the history for
%                                    eval, the full state for stm and
%                                    sensitivity).
%     gjToolbox:solution:noStm       stm or sensitivity without
%                                    Variational columns.
%     gjToolbox:solution:outside     A query offset is outside the arc.
%     gjToolbox:solution:terminated  restart after a terminal event.
%     gjToolbox:solution:mismatch    append: the next arc does not start
%                                    where this one ends, or the orders
%                                    differ.
%     gjToolbox:solution:export      The filename extension is neither
%                                    .mat nor .csv.
%
%   ALGORITHM
%     eval and the other interpolations return a stored row itself when
%     the query lies on one (to 4 eps of the largest offset), else locate
%     the query on the plan of its arc (gjToolbox.corePlan.locate) and call
%     gjToolbox.coreInterpolant in its history form over that segment's
%     stored nodes, one call per segment. stm and sensitivity read the STM
%     columns of Y the same way.
%
%   EXAMPLE
%     dyn = gjToolbox.Dynamics(gjToolbox.referenceJ2());
%     opts = gjToolbox.Options(Step = 60, Variational = "stm");
%     sol = gjToolbox.propagate(dyn, [0 5400], [7e6; 0; 0], [0; 6.5e3; 3.8e3], opts);
%     Phi = sol.stm(0, 5400);
%     sol2 = sol.restart([5400 10800]);
%     both = sol.append(sol2);
%
%   See also GJTOOLBOX.PROPAGATE, GJTOOLBOX.PLAN, GJTOOLBOX.COREINTERPOLANT,
%   GJTOOLBOX.MODELVARIATIONAL.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 22:00 UTC by Claude Fable 5.1 (Anthropic).

    properties (SetAccess = immutable)
        Epoch
        Direction
        Plans
        PlanOffsets
        Nodes
        T
        R
        V
        A
        Y
        Columns
        ParameterSpec
        Samples
        Events
        Sensitivities
        Sums
        Terminated
        Coefficients
        Options
        Dynamics
        Diagnostics
    end

    methods
        function obj = Solution(s)
            %SOLUTION Freeze the driver's record.
            arguments
                s (1, 1) struct
            end
            names = properties('gjToolbox.Solution');
            have = fieldnames(s);
            missing = setdiff(names, have); extra = setdiff(have, names);
            if ~isempty(missing) || ~isempty(extra)
                error('gjToolbox:solution:fields', ...
                    'The solution struct is missing [%s] and carries unknown [%s].', ...
                    strjoin(missing, ', '), strjoin(extra, ', '));
            end
            for i = 1:numel(names)
                obj.(names{i}) = s.(names{i});
            end
        end

        function d = datetime(obj, t)
            %DATETIME The TAI instant of arc offsets.
            d = obj.Epoch + seconds(t);
        end

        function [r, v, a] = eval(obj, tq)
            %EVAL Position, velocity and acceleration at arc offsets.
            if isa(tq, 'datetime')
                tq = seconds(tq - obj.Epoch);
            end
            tq = double(tq);
            n = size(obj.R, 2);
            [Rq, Vq, Aq] = iInterpolate(obj, tq(:).', 1);
            r = permute(Rq(:, 1, :), [3 1 2]);
            v = permute(Vq(:, 1, :), [3 1 2]);
            a = permute(Aq(:, 1, :), [3 1 2]);
            r = reshape(r, [], n); v = reshape(v, [], n); a = reshape(a, [], n);
        end

        function Phi = stm(obj, t1, t2)
            %STM Phi(t2, t1) from the stored state transition columns.
            arguments
                obj
                t1 (1, 1) double
                t2 (1, 1) double
            end
            iNeedStm(obj);
            map = obj.Columns;
            [Rq, Vq] = iInterpolate(obj, [t1 t2], map.m);
            P1 = gjToolbox.VariationalSource.stmFromColumns(map, Rq(:, :, 1), Vq(:, ...
                :, 1));
            P2 = gjToolbox.VariationalSource.stmFromColumns(map, Rq(:, :, 2), Vq(:, ...
                :, 2));
            Phi = P2 / P1;
        end

        function S = sensitivity(obj, t)
            %SENSITIVITY d[r; v]/dp at t for every windowed parameter.
            arguments
                obj
                t (1, 1) double
            end
            iNeedStm(obj);
            map = obj.Columns;
            spec = obj.ParameterSpec;
            sched = obj.Plans{1}.ActivationSchedule;
            n = map.n;
            windowed = find(~gjToolbox.DynamicsSource.isGlobal(spec));
            S = zeros(2 * n, numel(windowed));
            [Rq, Vq] = iInterpolate(obj, t, map.m);
            PhiT = gjToolbox.VariationalSource.stmFromColumns(map, Rq, Vq);
            dir = obj.Direction;
            for w = 1:numel(windowed)
                j = windowed(w);
                row = sched(sched.Parameter == j, :);
                o = row.OpenOffset; c = row.CloseOffset;
                if dir * t < dir * o
                    continue                        % not yet open: zero
                elseif dir * t < dir * c
                    active = sched.OpenOffset <= t & t < sched.CloseOffset;
                    if dir < 0
                        active = sched.OpenOffset >= t & t > sched.CloseOffset;
                    end
                    slot = 1 + nnz(active & sched.Parameter < j);
                    S(:, w) = gjToolbox.VariationalSource.sensitivityFromColumns( ...
                        map, Rq, Vq, slot);
                else
                    k = find([obj.Sensitivities.Parameter] == j, 1);
                    if isempty(k)
                        continue
                    end
                    st = obj.Sensitivities(k);
                    S(:, w) = PhiT * (st.Phi \ st.S);
                end
            end
        end

        function [c, drift] = invariants(obj, fcn)
            %INVARIANTS A user quantity at the stored rows and its drift.
            arguments
                obj
                fcn (1, 1) function_handle
            end
            N = numel(obj.T);
            c = zeros(N, 1);
            for k = 1:N
                c(k) = fcn(obj.T(k), obj.R(k, :).', obj.V(k, :).');
            end
            drift = (c - c(1)) / max(abs(c(1)), realmin);
        end

        function txt = report(obj)
            %REPORT The numerical health report.
            d = obj.Diagnostics; f = d.forceEvals;
            W = numel(d.warnings);
            L = strings(12 + W, 1);
            fmt = 'gjToolbox.Solution: order %d, %d step(s), %d row(s), %s';
            L(1) = sprintf(fmt, obj.Coefficients.order, d.steps, numel(obj.T), ...
                iDir(obj.Direction));
            L(2) = sprintf('  epoch (TAI)   : %s', ...
                string(obj.Epoch, 'yyyy-MM-dd HH:mm:ss.SSS'));
            L(3) = sprintf('  arc           : [%g, %g] s over %d plan(s)', ...
                min(obj.T), max(obj.T), numel(obj.Plans));
            fmt = ['  force evals   : %d (startup %d, predictor %d, corrector %d, ' ...
                   'event %d, user %d)'];
            L(4) = sprintf(fmt, f.total, f.startup, f.predictor, f.corrector, ...
                f.event, f.user);
            L(5) = sprintf('  startup       : %d iteration(s)', d.startupIters);
            L(6) = sprintf('  error estimate: max %.3g m, mean %.3g m per step', ...
                d.lteMax, d.lteMean);
            L(7) = sprintf('  contraction   : %.3g', d.contraction);
            L(8) = sprintf('  reseeds       : %d planned, %d run-time restart(s)', ...
                height(d.reseeds), height(d.restarts));
            L(9) = sprintf('  events        : %d located%s', numel(obj.Events.T), ...
                iTerminated(obj));
            L(10) = sprintf('  smoothness    : %s', iFlagged(d.discontinuitiesFlagged));
            L(11) = sprintf('  warnings      : %d', W);
            for w = 1:W
                L(11 + w) = "    " + d.warnings(w);
            end
            L(12 + W) = sprintf('  wall time     : %.3f s', d.wallTime);
            out = strjoin(L, newline);
            if nargout == 0
                fprintf('%s\n', out);
            else
                txt = out;
            end
        end

        function sol = append(obj, next)
            %APPEND Concatenate a contiguous arc.
            arguments
                obj
                next (1, 1) gjToolbox.Solution
            end
            tEnd = obj.T(end);
            gap = seconds(next.Epoch - obj.datetime(tEnd));
            if abs(gap) > 1e-6 || next.Coefficients.order ~= obj.Coefficients.order ...
                    || next.Direction ~= obj.Direction
                error('gjToolbox:solution:mismatch', ...
                    ['The next arc must start where this one ends (gap %.3g s) ' ...
                     'with the same order and direction.'], gap);
            end
            jump = norm(next.R(1, :) - obj.R(end, :)) ...
                + norm(next.V(1, :) - obj.V(end, :));
            if jump > 1e-9 * (norm(obj.R(end, :)) + norm(obj.V(end, :)))
                error('gjToolbox:solution:mismatch', ...
                    'The state is discontinuous at the join (%.3g relative).', ...
                    jump / (norm(obj.R(end, :)) + norm(obj.V(end, :))));
            end
            s = iToStruct(obj);
            s.Plans = [obj.Plans, next.Plans];
            s.PlanOffsets = [obj.PlanOffsets, next.PlanOffsets + tEnd];
            s.Nodes = [obj.Nodes; next.Nodes(2:end) + obj.Nodes(end)];
            s.T = [obj.T; next.T(2:end) + tEnd];
            s.R = [obj.R; next.R(2:end, :)]; s.V = [obj.V; next.V(2:end, :)];
            s.A = [obj.A; next.A(2:end, :)];
            if ~isempty(obj.Y) && ~isempty(next.Y)
                s.Y = struct('R', cat(3, obj.Y.R, next.Y.R(:, :, 2:end)), ...
                    'V', cat(3, obj.Y.V, next.Y.V(:, :, 2:end)), ...
                    'A', cat(3, obj.Y.A, next.Y.A(:, :, 2:end)));
            else
                s.Y = [];
            end
            s.Samples = iCatSamples(obj.Samples, next.Samples, tEnd);
            s.Events = iCatEvents(obj.Events, next.Events, tEnd);
            sh = next.Sensitivities;
            for k = 1:numel(sh)
                sh(k).CloseOffset = sh(k).CloseOffset + tEnd;
            end
            s.Sensitivities = [obj.Sensitivities, sh];
            s.Sums = next.Sums;
            s.Sums.offset = next.Sums.offset + tEnd;
            s.Terminated = next.Terminated;
            s.Diagnostics = iCatDiagnostics(obj.Diagnostics, next.Diagnostics, tEnd);
            sol = gjToolbox.Solution(s);
        end

        function sol = restart(obj, tspan)
            %RESTART Continue from the stored sums: no new startup.
            arguments
                obj
                tspan (1, 2) double {gjToolbox.mustBeMonotonicTime}
            end
            if obj.Terminated
                error('gjToolbox:solution:terminated', ...
                    ['The run ended at a terminal event (%g s) and its sums were ' ...
                     'truncated there; propagate anew from the event state.'], ...
                    obj.Diagnostics.terminatedAt);
            end
            tEnd = obj.Sums.offset;
            if abs(tspan(1) - tEnd) > 4 * eps * max(1, abs(tEnd))
                error('gjToolbox:solution:mismatch', ...
                    'A restart starts at the end of the arc, %g s; got %g s.', ...
                    tEnd, tspan(1));
            end
            opts = gjToolbox.Options(obj.Options, Epoch = obj.datetime(tEnd), ...
                OutputTimes = zeros(1, 0), Restarts = zeros(1, 0), ...
                Startup = "seeded");
            dyn = gjToolbox.Dynamics(obj.Dynamics.Source, ...
                Binding = obj.Dynamics.Binding);
            r0 = obj.Sums.r(:, 1); v0 = obj.Sums.v(:, 1);
            sol = gjToolbox.propagate(dyn, [0, tspan(2) - tspan(1)], r0, v0, opts, ...
                InitialState = obj.Sums);
        end

        function plot(obj)
            %PLOT Components and the error estimate against time.
            figure('Name', 'gjToolbox.Solution');
            tiledlayout(3, 1);
            nexttile; plot(obj.T, obj.R); ylabel('r, m'); grid on
            title(sprintf('order %d, %d rows', obj.Coefficients.order, numel(obj.T)));
            nexttile; plot(obj.T, obj.V); ylabel('v, m/s'); grid on
            nexttile
            lte = obj.Diagnostics.ltePosition;
            if isempty(lte) || all(isnan(lte))
                text(0.5, 0.5, 'no error estimate', 'HorizontalAlignment', 'center');
            else
                semilogy(1:numel(lte), lte); ylabel('LTE estimate, m'); grid on
            end
            xlabel('step');
        end

        function export(obj, filename)
            %EXPORT Write the solution as .mat or a T, R, V .csv.
            arguments
                obj
                filename (1, 1) string
            end
            [~, ~, ext] = fileparts(filename);
            switch lower(ext)
                case ".mat"
                    solution = iToStruct(obj);                        %#ok<NASGU>
                    save(filename, 'solution');
                case ".csv"
                    n = size(obj.R, 2);
                    names = ["T", "R" + string(1:n), "V" + string(1:n)];
                    tbl = array2table([obj.T, obj.R, obj.V], 'VariableNames', names);
                    writetable(tbl, filename);
                otherwise
                    error('gjToolbox:solution:export', ...
                        'export writes .mat or .csv; got "%s".', ext);
            end
        end
    end
end

% =========================================================================
function [Rq, Vq, Aq] = iInterpolate(obj, tq, cols)
%IINTERPOLATE The native interpolant over the stored nodes, per segment.
if isempty(obj.Y) && cols > 1
    error('gjToolbox:solution:reduced', ...
        'The full state was not stored (OutputSelection = "%s").', ...
        gjToolbox.valueSummary(obj.Options.OutputSelection));
end
if numel(obj.T) < 2 || any(isnan(obj.Nodes(1:end - 1)))
    error('gjToolbox:solution:reduced', ...
        'eval needs the node history; OutputSelection = "%s" kept %d row(s).', ...
        gjToolbox.valueSummary(obj.Options.OutputSelection), numel(obj.T));
end
n = size(obj.R, 2);
Q = numel(tq);
Rq = zeros(n, cols, Q); Vq = Rq; Aq = Rq;
lo = min(obj.T); hi = max(obj.T);
if any(tq < lo - 1e-9 * max(1, abs(lo))) || any(tq > hi + 1e-9 * max(1, abs(hi)))
    error('gjToolbox:solution:outside', ...
        'A query lies outside the arc [%g, %g] s.', lo, hi);
end
% a query on a stored row is the row itself, exactly (not a reconstruction)
tolT = 4 * eps * max(1, max(abs(obj.T)));
[dist, row] = min(abs(tq(:) - obj.T.'), [], 2);
onRow = dist <= tolT & ~isnan(obj.Nodes(row));
for k = find(onRow).'
    if cols > 1
        Rq(:, :, k) = obj.Y.R(:, :, row(k)); Vq(:, :, k) = obj.Y.V(:, :, row(k));
        Aq(:, :, k) = obj.Y.A(:, :, row(k));
    else
        Rq(:, 1, k) = obj.R(row(k), :).'; Vq(:, 1, k) = obj.V(row(k), :).';
        Aq(:, 1, k) = obj.A(row(k), :).';
    end
end
C = gjToolbox.coeffTables(obj.Coefficients.order);
for p = 1:numel(obj.Plans)
    plan = obj.Plans{p};
    off = obj.PlanOffsets(p);
    local = tq - off;
    a = plan.Direction * local;
    inArc = a >= -1e-9 & a <= abs(plan.Span(2)) + 1e-9;
    if p < numel(obj.Plans)
        inArc = inArc & plan.Direction * local < abs(plan.Span(2));
    end
    inArc = inArc & ~onRow(:).';
    if ~any(inArc)
        continue
    end
    [seg, node, sigma] = gjToolbox.corePlan.locate(plan, local(inArc));
    idx = find(inArc);
    for s = unique(seg)
        pick = seg == s;
        rows = iRowsOfSegment(obj, p, s);
        if cols > 1
            hist = struct('nodes', rows.local, 'R', obj.Y.R(:, :, rows.idx), ...
                'V', obj.Y.V(:, :, rows.idx), 'A', obj.Y.A(:, :, rows.idx), ...
                'h', plan.Segments.Step(s));
        else
            hist = struct('nodes', rows.local, ...
                'R', reshape(obj.R(rows.idx, :).', n, 1, []), ...
                'V', reshape(obj.V(rows.idx, :).', n, 1, []), ...
                'A', reshape(obj.A(rows.idx, :).', n, 1, []), ...
                'h', plan.Segments.Step(s));
        end
        [r, v, a] = gjToolbox.coreInterpolant(hist, C, node(pick), sigma(pick));
        Rq(:, :, idx(pick)) = r; Vq(:, :, idx(pick)) = v; Aq(:, :, idx(pick)) = a;
    end
end
end

% -------------------------------------------------------------------------
function rows = iRowsOfSegment(obj, p, s)
%IROWSOFSEGMENT The stored rows of segment s of plan p, with local node numbers.
plan = obj.Plans{p};
seg = plan.Segments;
base = 0;
for k = 1:p - 1
    base = base + obj.Plans{k}.Segments.LastGlobalNode(end);
end
first = base + seg.FirstGlobalNode(s); last = base + seg.LastGlobalNode(s);
idx = find(obj.Nodes >= first & obj.Nodes <= last);
rows = struct('idx', idx, 'local', (obj.Nodes(idx) - first).');
end

% -------------------------------------------------------------------------
function iNeedStm(obj)
if obj.Columns.mode == "none"
    error('gjToolbox:solution:noStm', ...
        'The run was propagated without variational columns (Variational = "none").');
end
if isempty(obj.Y)
    error('gjToolbox:solution:reduced', ...
        'The STM columns were not stored (OutputSelection = "%s").', ...
        gjToolbox.valueSummary(obj.Options.OutputSelection));
end
end

% -------------------------------------------------------------------------
function s = iToStruct(obj)
names = properties('gjToolbox.Solution');
s = struct();
for i = 1:numel(names)
    s.(names{i}) = obj.(names{i});
end
end

function out = iCatSamples(a, b, shift)
out = struct('T', [a.T; b.T + shift], 'R', [a.R; b.R], 'V', [a.V; b.V], ...
    'A', [a.A; b.A]);
end

function out = iCatEvents(a, b, shift)
out = struct('T', [a.T; b.T + shift], 'Index', [a.Index; b.Index], ...
    'Terminal', [a.Terminal; b.Terminal], 'R', [a.R; b.R], 'V', [a.V; b.V]);
end

function d = iCatDiagnostics(a, b, shift)
d = a;
for f = fieldnames(a.forceEvals).'
    d.forceEvals.(f{1}) = a.forceEvals.(f{1}) + b.forceEvals.(f{1});
end
d.steps = a.steps + b.steps;
d.lteMax = max(a.lteMax, b.lteMax);
d.ltePosition = [a.ltePosition, b.ltePosition];
d.lteMean = mean(d.ltePosition, 'omitnan');
d.contraction = max(a.contraction, b.contraction);
rb = b.reseeds; rb.Offset = rb.Offset + shift;
d.reseeds = [a.reseeds; rb];
sb = b.restarts; sb.Offset = sb.Offset + shift;
d.restarts = [a.restarts; sb];
d.warnings = unique([a.warnings; b.warnings], 'stable');
d.terminatedAt = b.terminatedAt;
if ~isempty(d.terminatedAt)
    d.terminatedAt = d.terminatedAt + shift;
end
d.stoppedByOutputFcn = b.stoppedByOutputFcn;
d.discontinuitiesFlagged = a.discontinuitiesFlagged + b.discontinuitiesFlagged;
d.suspectNodes = [a.suspectNodes, b.suspectNodes];
d.wallTime = a.wallTime + b.wallTime;
end

function s = iDir(d)
if d > 0
    s = 'forward';
else
    s = 'backward';
end
end

function s = iTerminated(obj)
if obj.Terminated
    s = sprintf(', terminal at %g s', obj.Diagnostics.terminatedAt);
else
    s = '';
end
end

function s = iFlagged(k)
if isnan(k)
    s = 'not run (no node history kept)';
else
    s = sprintf('%d suspect node(s)', k);
end
end
