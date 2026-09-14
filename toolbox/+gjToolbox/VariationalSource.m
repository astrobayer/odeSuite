classdef VariationalSource < gjToolbox.DynamicsSource
%VARIATIONALSOURCE The extended second-order system behind gjToolbox.modelVariational.
%   Wraps a prepared gjToolbox.Dynamics whose source has a gradient and
%   turns it into the n-by-m system whose columns are the trajectory, the
%   state transition matrix and the parameter sensitivities (handover L3.3,
%   design rule R4). Build it through gjToolbox.modelVariational, which
%   documents the theory, the column layout and the windowed scheme.
%
%   With Gr = da/dr, Gv = da/dv and Gp = da/dp evaluated ONCE per call at
%   the trajectory column, accel(t, R, V) returns
%     column 1           a(t, R(:,1), V(:,1))
%     columns 2..2n+1    Gr R(:,j) + Gv V(:,j)              (Phi blocks)
%     columns 2n+2..m    Gr R(:,j) + Gv V(:,j) + Gp(:, j - 2n - 1)
%                        for the first pA slots, pA the windowed parameters
%                        ACTIVE at t in ParameterSpec order; the remaining
%                        slots get the homogeneous equation.
%   The wrapper is stateless: WHICH parameter a slot holds is the driver's
%   activation schedule (L5); the convention it must honour is that at any
%   t the active parameters occupy the first slots in spec order.
%
%   SYNTAX
%     src = gjToolbox.VariationalSource(inner, mode, pMax)
%     map = src.ColumnMap
%     [R0, V0] = gjToolbox.VariationalSource.initialColumns(map, r0, v0)
%     Phi = gjToolbox.VariationalSource.stmFromColumns(map, R, V)
%
%   PROPERTIES
%     Inner          gjToolbox.Dynamics [1 x 1]  The wrapped adapter; its
%                                    bound accel and its (counting) gradient
%                                    are what this source calls.
%     Mode           string  [1 x 1]  "stm" | "stm+params".
%     ColumnMap      struct  [1 x 1]  .n, .m, .mode, .trajectory (1),
%                                    .stmPosition (1 x n), .stmVelocity
%                                    (1 x n), .params (1 x pMax) column
%                                    indices, .pMax.
%     StateSize      double  [1 x 1]  n.
%     ParameterRule  any              The inner source's.
%
%   METHODS
%     VariationalSource  INPUTS inner (a gjToolbox.Dynamics), mode, pMax
%                        double (slots for parameter columns; 0 for "stm").
%     prepare            Prepares Inner with the context (MaxColumns 1 for
%                        the inner call) unless it is prepared already
%                        (D-53: the planner prepared it), copies its
%                        ParameterSpec and Breakpoints, sets the map.
%                        OUTPUT the copy.
%     accel              As above. INPUTS t, R, V [n x m] with m =
%                        map.m. OUTPUT A [n x m].
%     gradient           The inner gradient at the trajectory column.
%     hasGradient        true.
%     countsColumns      false: one force evaluation per call (D-40).
%     needsRestart       The inner source's, on the trajectory column.
%     release            Releases Inner.
%     initialColumns     (Static) INPUTS map, r0, v0 [n x 1]. OUTPUTS R0,
%                        V0 [n x m]: [r0, I, 0, 0], [v0, 0, I, 0].
%     stmFromColumns     (Static) INPUTS map, R, V [n x m]. OUTPUT Phi
%                        [2n x 2n] = [R(:, stmP) R(:, stmV); V(:, stmP)
%                        V(:, stmV)].
%     sensitivityFromColumns  (Static) INPUTS map, R, V, k. OUTPUT the
%                        [2n x 1] column of slot k.
%
%   ERRORS
%     gjToolbox:variational:columns    accel was given other than map.m
%                                      columns.
%     gjToolbox:variational:notPrepared  accel before prepare.
%
%   ALGORITHM
%     One inner Bound.accel, one inner gradient, two matrix products on the
%     n-by-(m-1) blocks, one addition of Gp into the active slots.
%
%   EXAMPLE
%     See gjToolbox.modelVariational.
%
%   See also GJTOOLBOX.MODELVARIATIONAL, GJTOOLBOX.DYNAMICS.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 11:00 UTC by Claude Fable 5.1 (Anthropic).

    properties (SetAccess = protected)
        StateSize = []
        ParameterRule = "none"
        Inner
        Mode (1, 1) string = "stm"
        ColumnMap = struct()
    end

    methods
        function obj = VariationalSource(inner, mode, pMax)
            %VARIATIONALSOURCE Wrap an adapter.
            arguments
                inner (1, 1) gjToolbox.Dynamics
                mode (1, 1) string
                pMax (1, 1) double {mustBeNonnegative, mustBeInteger}
            end
            obj.Inner = inner;
            obj.Mode = mode;
            obj.ParameterRule = inner.Source.ParameterRule;
            obj.StateSize = inner.Source.StateSize;
            obj.ColumnMap = iMap(obj.StateSize, pMax, mode);
        end

        function obj = prepare(obj, context)
            %PREPARE Prepare the inner adapter and take over its spec.
            ctx = context;
            ctx.MaxColumns = 1;
            ctx.WantGradient = true;
            if ~obj.Inner.IsPrepared                % D-53: exactly one prepare
                obj.Inner.prepare(ctx);
            end
            obj.StateSize = obj.Inner.StateSize;
            obj.ColumnMap = iMap(obj.StateSize, obj.ColumnMap.pMax, obj.Mode);
            obj.ParameterSpec = obj.Inner.ParameterSpec;
            obj.Breakpoints = obj.Inner.Breakpoints;
            obj.BreakpointKinds = obj.Inner.BreakpointKinds;
            obj.IsPrepared = true;
        end

        function A = accel(obj, t, R, V)
            %ACCEL Trajectory plus variational columns.
            map = obj.ColumnMap;
            if ~obj.IsPrepared
                error('gjToolbox:variational:notPrepared', ...
                    'accel before prepare: build through gjToolbox.modelVariational.');
            end
            if size(R, 2) ~= map.m
                error('gjToolbox:variational:columns', ...
                    'The variational system has %d columns; got %d.', ...
                    map.m, size(R, 2));
            end
            r = R(:, 1); v = V(:, 1);
            a = obj.Inner.Bound.accel(t, r, v);
            [Gr, Gv, Gp] = obj.Inner.gradient(t, r, v);
            A = [a, Gr * R(:, 2:end) + Gv * V(:, 2:end)];
            k = size(Gp, 2);
            if k > 0
                if k > map.pMax
                    error('gjToolbox:variational:columns', ...
                        ['%d parameters are active at t = %g but only %d ' ...
                         'slots exist.'], k, t, map.pMax);
                end
                idx = map.params(1:k);
                A(:, idx) = A(:, idx) + Gp;
            end
        end

        function [Gr, Gv, Gp] = gradient(obj, t, r, v)
            %GRADIENT The inner gradient at the trajectory column.
            [Gr, Gv, Gp] = obj.Inner.gradient(t, r, v);
        end

        function tf = hasGradient(~)
            %HASGRADIENT The wrapper exists only with one.
            tf = true;
        end

        function tf = countsColumns(~)
            %COUNTSCOLUMNS One force evaluation per call (D-40).
            tf = false;
        end

        function tf = needsRestart(obj, t, R, V)
            %NEEDSRESTART The inner source's, on the trajectory column.
            tf = obj.Inner.needsRestart(t, R(:, 1), V(:, 1));
        end

        function obj = release(obj)
            %RELEASE Release the inner adapter.
            obj.Inner.release();
            obj.IsPrepared = false;
        end
    end

    methods (Static)
        function [R0, V0] = initialColumns(map, r0, v0)
            %INITIALCOLUMNS [r0, I, 0, 0] and [v0, 0, I, 0].
            n = map.n;
            R0 = zeros(n, map.m); V0 = zeros(n, map.m);
            R0(:, 1) = r0; V0(:, 1) = v0;
            R0(:, map.stmPosition) = eye(n);
            V0(:, map.stmVelocity) = eye(n);
        end

        function Phi = stmFromColumns(map, R, V)
            %STMFROMCOLUMNS Phi = d[r; v] / d[r0; v0], 2n-by-2n.
            Phi = [R(:, map.stmPosition), R(:, map.stmVelocity); ...
                   V(:, map.stmPosition), V(:, map.stmVelocity)];
        end

        function s = sensitivityFromColumns(map, R, V, k)
            %SENSITIVITYFROMCOLUMNS d[r; v] / dp for slot k, 2n-by-1.
            s = [R(:, map.params(k)); V(:, map.params(k))];
        end
    end
end

% =========================================================================
function map = iMap(n, pMax, mode)
%IMAP The column layout: 1 + 2n + pMax.
if isempty(n)
    n = 0;
end
map = struct('n', n, 'mode', mode, 'trajectory', 1, ...
    'stmPosition', 1 + (1:n), 'stmVelocity', 1 + n + (1:n), ...
    'params', 1 + 2 * n + (1:pMax), 'pMax', pMax, 'm', 1 + 2 * n + pMax);
end
