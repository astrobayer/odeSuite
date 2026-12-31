classdef VariationalSource < gjToolbox.DynamicsSource
%VARIATIONALSOURCE Trajectory plus partials, as one second-order system.
%   Built by gjToolbox.modelVariational, which is the documented entry
%   point; this class is the machinery behind it and is public only because
%   the namespace is one flat level.
%
%   THE THEORY, IN THE FORM THE KERNEL NEEDS IT. With a = a(t, r, v, p),
%   write Phi = d[r;v]/d[r0;v0] and S = d[r;v]/dp. The POSITION blocks obey
%     Phi_r'' = Gr Phi_r + Gv Phi_r'
%     S_r''   = Gr S_r   + Gv S_r'   + Gp
%   which are SECOND ORDER IN THE SAME FORM as the trajectory. So they are
%   integrated by the same Gauss-Jackson kernel, on the same grid, as extra
%   columns of the n-by-m state matrix. No separate integrator, no
%   first-order stacking, no second error budget. That is design rule R4,
%   and it is the capability the predecessor toolbox lacked.
%
%   ONE GRADIENT PER CALL, APPLIED TO EVERY COLUMN. Gr, Gv and Gp are
%   evaluated once, at the TRAJECTORY column, and then applied to all the
%   others with one matrix multiply. Calling the gradient per column would
%   be both wrong (the variational equations are linearised about the
%   trajectory, not about each column) and m times too expensive.
%
%   THE COLUMNS ARE LINEAR IN THE STATE, which the corrector can exploit:
%   past the trajectory column there is nothing for it to iterate on. With
%   PECE that saves nothing; with CorrectorIters = "auto" it stops the
%   linear columns from driving extra sweeps.
%
%   SYNTAX
%     src = gjToolbox.VariationalSource(dyn, mode, columnMap)
%     src = gjToolbox.VariationalSource(dyn, mode, columnMap, windows)
%     [R, V] = gjToolbox.VariationalSource.initialState(columnMap, r0, v0)
%
%   PROPERTIES
%     StateSize      double  [1 x 1]  n, from the inner dynamics.
%     ParameterRule  any     [1 x 1]  Carried through from the inner source.
%     Inner          gjToolbox.Dynamics [1 x 1]  The base dynamics. It does
%                                     the counting, because it is what calls
%                                     the force model.
%     Mode           string  [1 x 1]  "stm" | "params" | "stm+params".
%     ColumnMap      struct  [1 x 1]  What each column is. Fields:
%                       .Columns      double [1x1]  m
%                       .StateSize    double [1x1]  n
%                       .Trajectory   double [1x1]  always 1
%                       .PhiR         double [1xn]  d/dr0 column indices
%                       .PhiV         double [1xn]  d/dv0 column indices
%                       .Parameter    double [1xq]  sensitivity columns
%                       .ParameterId  double [1xq]  which parameter each is
%                       .Mode         string [1x1]
%     Windows        double  [q x 2]  ActiveFrom and ActiveTo per carried
%                                     sensitivity column, s. Read only when
%                                     no Active assignment is set.
%     Active         double  [1 x q]  The parameter each carried column
%                                     serves in the SEGMENT being stepped,
%                                     0 for none; empty when unset. Set by
%                                     gjToolbox.propagate before every
%                                     segment (decision D-187).
%     Adapter        uint64  [1 x 1] | []  The native adapter's handle
%                                     (mex/gj_variational.h, D-238), built
%                                     at prepare when the inner dynamics is
%                                     bound natively, freed at release;
%                                     empty otherwise.
%
%   METHODS
%     VariationalSource  Constructor. INPUTS dyn gjToolbox.Dynamics; mode
%                   string [1x1]; columnMap struct [1x1]; windows double
%                   [q x 2], s (optional, default zeros(0, 2): every
%                   carried column always forced). OUTPUT src.
%     prepare       Prepare the inner dynamics. INPUT context struct [1x1].
%                   OUTPUT src.
%     accel         The extended right-hand side. INPUTS t double [1x1], R
%                   double [n x m], V double [n x m]. OUTPUT A double
%                   [n x m].
%     hasGradient   INPUTS none. OUTPUT tf logical [1x1]; always false - the
%                   extended system's own second derivative is not needed
%                   and is not supplied.
%     withInner     A copy wrapping a replacement inner dynamics, for a
%                   wrapper below that changes during a run. INPUT dyn
%                   gjToolbox.Dynamics [1x1]. OUTPUT src.
%     declaresKinkChange  The inner source's answer. INPUTS none. OUTPUT tf
%                   logical [1x1].
%     kinkChange    The inner source's change of the force formula at a
%                   "kink", for every carried column (D-334). INPUTS t
%                   double [1x1]; R, V double [n x m]; tKink double [1x1].
%                   OUTPUT dA double [n x m].
%     withActive    A copy whose carried columns serve the given parameters
%                   for the next segment. INPUT active double [1 x q],
%                   declared parameter indices, 0 for an unforced column.
%                   OUTPUT src.
%     initialState  (Static) The initial n-by-m R and V for a column map.
%                   INPUTS columnMap struct, r0 double [n x 1], v0 double
%                   [n x 1]. OUTPUTS R, V double [n x m].
%
%   ERRORS
%     gjToolbox:variational:noGradient  The inner dynamics has no gradient,
%                                       so there is nothing to linearise.
%     gjToolbox:variational:columns     R has a different column count from
%                                       the ColumnMap it was built for.
%     gjToolbox:variational:gpWidth     Gp has fewer columns than the
%                                       parameter a carried column must be
%                                       forced by. Gp is full width over
%                                       every declared parameter.
%     gjToolbox:variational:nativeGradient  The inner dynamics is bound
%                                       natively and its source published no
%                                       NativeGradient at prepare (D-238).
%
%   ALGORITHM
%     Column 1 is a(t, r, v). Every state-transition column j obeys
%     Gr R(:,j) + Gv V(:,j). Every sensitivity column adds Gp(:, k) while
%     its parameter's window is open and nothing once it has closed - after
%     which the column obeys the HOMOGENEOUS equation and is simply
%     transported by Phi, which is what makes the time-windowed scheme
%     possible.
%
%     WHICH PARAMETER A COLUMN SERVES IS DECIDED PER SEGMENT, NOT PER t, when
%     the driver sets Active. A bucket edge is a node both segments evaluate
%     at, and t alone cannot say which side an evaluation belongs to; the
%     segment can. So between two boundaries each column is forced by the
%     parameter the driver assigned, at every evaluation, or by nothing.
%     Without an assignment - an extended system used on its own - a column
%     is forced while t is inside its Windows row (decision D-187).
%
%   EXAMPLE
%     r0 = [6878e3; 0; 0];
%     v0 = [0; 7.613e3; 0];
%     dyn = gjToolbox.Dynamics(gjToolbox.referenceTwoBody());
%     vdyn = gjToolbox.modelVariational(dyn, "stm");
%     [R0, V0] = gjToolbox.VariationalSource.initialState( ...
%         vdyn.Source.ColumnMap, r0, v0);
%     disp(size(R0))      % 3 7: the trajectory and six Phi columns
%
%   REFERENCES
%     Montenbruck, O. and Gill, E. (2000). Satellite Orbits, section 7.1,
%     for the second-order variational equations.
%
%   See also GJTOOLBOX.MODELVARIATIONAL, GJTOOLBOX.DYNAMICS.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 14:10 UTC by Claude Opus 5 (Anthropic).

    properties (SetAccess = protected)
        StateSize
        ParameterRule
    end

    properties (SetAccess = private)
        Inner
        Mode (1, 1) string = "stm"
        ColumnMap
        Windows = zeros(0, 2)
        Active = zeros(1, 0)
        % The native adapter's handle (mex/gj_variational.h, D-238), or
        % empty: built at prepare when the inner dynamics is bound natively,
        % freed at release.
        Adapter = []
    end

    methods
        function obj = VariationalSource(dyn, mode, columnMap, windows)
            %VARIATIONALSOURCE Wrap a dynamics as its extended system.
            arguments
                dyn (1, 1) gjToolbox.Dynamics
                mode (1, 1) string
                columnMap (1, 1) struct
                windows double = zeros(0, 2)
            end
            if ~dyn.HasGradient
                error('gjToolbox:variational:noGradient', ...
                    ['%s has no gradient, so there is nothing to ' ...
                     'linearise about. Give the source an analytic ' ...
                     'gradient (the primary path, decision Q2), or leave ' ...
                     'FiniteDifferenceFallback on and accept about 1e-8 ' ...
                     'relative on the state transition matrix.'], ...
                    class(dyn.Source));
            end
            obj.Inner = dyn;
            obj.Mode = mode;
            obj.ColumnMap = columnMap;
            obj.Windows = windows;
            obj.StateSize = dyn.StateSize;
            obj.ParameterRule = dyn.Source.ParameterRule;
            % THE KINDS TRAVEL WITH THE TIMES (guide rule G2). Carrying one
            % without the other silently demotes every "interpolate" the
            % inner source declared back to a restart, which costs
            % evaluations and produces a trajectory rather than an error.
            obj.Breakpoints = dyn.Source.Breakpoints;
            obj.BreakpointKinds = dyn.Source.BreakpointKinds;
        end

        function obj = prepare(obj, context)
            %PREPARE Prepare the inner dynamics; carry its spec upward.
            arguments
                obj (1, 1) gjToolbox.VariationalSource
                context struct = struct()
            end
            obj.Inner = obj.Inner.prepare(context);
            obj.ParameterSpec = obj.Inner.Source.ParameterSpec;
            obj.Breakpoints = obj.Inner.Source.Breakpoints;
            obj.BreakpointKinds = obj.Inner.Source.BreakpointKinds;
            if obj.Inner.Binding == "native"
                obj = obj.nativeAdapter();
            end
            obj.IsPrepared = true;
        end

        function A = accel(obj, t, R, V)
            %ACCEL The extended right-hand side, one gradient for all of it.
            obj.requirePrepared();
            map = obj.ColumnMap;
            m = size(R, 2);
            if m ~= map.Columns
                error('gjToolbox:variational:columns', ...
                    ['The state has %d columns and the column map ' ...
                     'describes %d. The map is built once by the planner ' ...
                     'and is what every consumer slices the answer with, ' ...
                     'so a mismatch is a layout error rather than ' ...
                     'something to reshape around.'], m, map.Columns);
            end

            r = R(:, 1);
            v = V(:, 1);
            [a1, Gr, Gv, Gp] = obj.Inner.accelAndGradient(t, r, v);

            A = zeros(size(R));
            A(:, 1) = a1;
            linear = [map.PhiR, map.PhiV, map.Parameter];
            if ~isempty(linear)
                A(:, linear) = Gr * R(:, linear) + Gv * V(:, linear);
            end

            % THE INHOMOGENEOUS TERM, ONLY WHILE THE WINDOW IS OPEN. Outside
            % it the column obeys the homogeneous equation and is simply
            % transported by Phi - which is the whole basis of the
            % time-windowed scheme, and the reason a 288-parameter arc
            % carries about ten columns rather than 295.
            for k = 1:numel(map.Parameter)
                if isempty(obj.Active)
                    pid = map.ParameterId(k);
                    forced = obj.isOpen(k, t);
                else
                    pid = obj.Active(k);
                    forced = pid > 0;
                end
                if ~forced
                    continue
                end
                % FULL WIDTH, OR A REFUSAL. Skipping the column would
                % return a zero sensitivity that looks like an answer
                % (D-187).
                if pid > size(Gp, 2)
                    error('gjToolbox:variational:gpWidth', ...
                        ['%s returned Gp with %d column(s) and a carried ' ...
                         'column must be forced by declared parameter %d. ' ...
                         'Gp is full width over every declared parameter ' ...
                         '(ParameterSpec.Count), whatever the run carries.'], ...
                        class(obj.Inner.Source), size(Gp, 2), pid);
                end
                col = map.Parameter(k);
                A(:, col) = A(:, col) + Gp(:, pid);
            end
        end

        function tf = hasGradient(~)
            %HASGRADIENT The extended system supplies no second derivative.
            tf = false;
        end

        function tf = declaresKinkChange(obj)
            %DECLARESKINKCHANGE The inner source's answer.
            tf = obj.Inner.Source.declaresKinkChange();
        end

        function dA = kinkChange(obj, t, R, V, tKink)
            %KINKCHANGE The inner source's, for every carried column (D-334).
            %   The state transition columns are forced by nothing, and the
            %   change of the gradient's formula is left out (coreReseed).
            [a1, dGp] = obj.Inner.Source.kinkChange(t, R(:, 1), V(:, 1), tKink);
            dA = zeros(size(R));
            dA(:, 1) = a1;
            active = obj.Active;
            if isempty(active)
                active = obj.ColumnMap.ParameterId;
            end
            on = active > 0;
            dA(:, obj.ColumnMap.Parameter(on)) = dGp(:, active(on));
        end

        function obj = withInner(obj, dyn)
            %WITHINNER A copy wrapping a REPLACEMENT inner dynamics.
            %   The extended system holds the trajectory dynamics by value,
            %   so a wrapper below it that changes during a run -
            %   gjToolbox.EnckeSource re-osculating its conic - has to be
            %   written back through this rather than mutated in place.
            arguments
                obj (1, 1) gjToolbox.VariationalSource
                dyn (1, 1) gjToolbox.Dynamics
            end
            obj.Inner = dyn;
        end

        function obj = withActive(obj, active)
            %WITHACTIVE A copy whose carried columns serve ACTIVE next.
            %   Set by gjToolbox.propagate before each segment, because which
            %   parameter a reused column serves changes at a node that both
            %   segments evaluate at (decision D-187).
            arguments
                obj (1, 1) gjToolbox.VariationalSource
                active (1, :) double
            end
            obj.Active = active;
            if ~isempty(obj.Adapter)
                gjToolbox.nativeStepper("varActive", obj.Adapter, active);
            end
        end

        function obj = release(obj)
            %RELEASE Tear down the inner dynamics too, and the native adapter.
            obj = obj.freeAdapter();
            obj.Inner = obj.Inner.release();
            obj.IsPrepared = false;
        end
    end

    methods (Access = private)
        function obj = nativeAdapter(obj)
            %NATIVEADAPTER The variational block in C (D-238).
            src = obj.Inner.Source;
            g = src.NativeGradient;
            if isempty(g)
                error('gjToolbox:variational:nativeGradient', ...
                    ['The inner dynamics is bound natively and %s published ' ...
                     'no NativeGradient, so the variational columns cannot ' ...
                     'be advanced natively. Bind it "auto" to integrate ' ...
                     'them in MATLAB.'], class(src));
            end
            gjToolbox.DynamicsSource.checkNativeGradient(g, obj.StateSize);
            map = obj.ColumnMap;
            windows = obj.Windows;
            if isempty(windows)
                windows = repmat([-Inf Inf], numel(map.Parameter), 1);
            end
            obj = obj.freeAdapter();
            ad = gjToolbox.nativeStepper("varCreate", src.NativeEntry, g, ...
                map.Columns, double(map.PhiR), double(map.PhiV), ...
                double(map.Parameter), double(map.ParameterId), double(windows));
            obj.Adapter = ad.Handle;
            obj.NativeEntry = ad.Entry;
            if ~isempty(obj.Active)
                gjToolbox.nativeStepper("varActive", obj.Adapter, obj.Active);
            end
        end

        function obj = freeAdapter(obj)
            %FREEADAPTER Free the native adapter, once (release runs under onCleanup).
            if ~isempty(obj.Adapter)
                try
                    gjToolbox.nativeStepper("varFree", obj.Adapter);
                catch
                    % already freed by an earlier copy's release
                end
                obj.Adapter = [];
                obj.NativeEntry = [];
            end
        end

        function tf = isOpen(obj, k, t)
            %ISOPEN Is carried sensitivity column K forced at time T.
            if isempty(obj.Windows)
                tf = true;
                return
            end
            tf = t >= obj.Windows(k, 1) && t <= obj.Windows(k, 2);
        end
    end

    methods (Static)
        function [R, V] = initialState(map, r0, v0)
            %INITIALSTATE The n-by-m initial condition for a column map.
            %   Phi_r(t0) = [I, 0], Phi_r'(t0) = [0, I], S_r(t0) = 0,
            %   S_r'(t0) = 0. Written here rather than in the driver so
            %   that the layout and its initial condition cannot disagree.
            arguments
                map (1, 1) struct
                r0 (:, 1) double
                v0 (:, 1) double
            end
            n = numel(r0);
            R = zeros(n, map.Columns);
            V = zeros(n, map.Columns);
            R(:, 1) = r0;
            V(:, 1) = v0;
            if ~isempty(map.PhiR)
                R(:, map.PhiR) = eye(n);
            end
            if ~isempty(map.PhiV)
                V(:, map.PhiV) = eye(n);
            end
        end
    end
end
