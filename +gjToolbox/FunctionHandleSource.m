classdef FunctionHandleSource < gjToolbox.DynamicsSource
%FUNCTIONHANDLESOURCE Wrap a plain @(t,r,v) acceleration in the interface.
%   The zero-ceremony path (project decision Q1) and the reference example
%   for force-model authors: it is the shortest complete implementation of
%   gjToolbox.DynamicsSource, so read it before writing one.
%
%   It contains no physics. The handle supplies all of it; this class
%   supplies the lifecycle, the shape contract and the honest
%   hasGradient().
%
%   VECTORISED OR NOT, DECIDED ONCE. A handle that already accepts n-by-m
%   arrays is called once per evaluation; one that does not is called m
%   times in a loop. Which it is is settled at CONSTRUCTION by probing it,
%   not guessed per call and not branched on inside the stepping loop.
%   Vectorized = "auto" runs the probe; passing "on" or "off" skips it, for
%   a handle whose probe would be expensive or would have side effects.
%
%   SYNTAX
%     src = gjToolbox.FunctionHandleSource(fcn)
%     src = gjToolbox.FunctionHandleSource(fcn, StateSize = 3)
%     src = gjToolbox.FunctionHandleSource(fcn, Gradient = gfcn)
%     src = gjToolbox.FunctionHandleSource(fcn, Vectorized = "on")
%     src = gjToolbox.FunctionHandleSource(fcn, Breakpoints = bp)
%     src = gjToolbox.FunctionHandleSource(fcn, Breakpoints = bp, ...
%         BreakpointKinds = ["restart" "interpolate"])
%
%   PROPERTIES
%     StateSize      double  [1 x 1]  n. Unless given, probed by calling
%                                     the handle ONCE with a 3-by-1 zero
%                                     state and counting what comes back,
%                                     so an elementwise handle (-w^2 * r)
%                                     always reports 3: pass StateSize
%                                     for any other n.
%     ParameterRule  string  [1 x 1]  Always "none": a bare handle carries no
%                                     estimated parameters, because there is
%                                     no way for it to declare any.
%     AccelFcn       function_handle  The wrapped @(t, r, v). Named apart
%                                     from the method accel(); the old
%                                     name Accel stays readable as a
%                                     hidden alias (D-318).
%     Gradient       function_handle  The optional @(t, r, v) returning
%                                     [Gr, Gv], or [] if none was supplied.
%     Vectorized     logical [1 x 1]  Whether AccelFcn takes n-by-m
%                                     natively.
%     (inherited: ParameterSpec, Breakpoints, BreakpointKinds, IsPrepared)
%
%   METHODS
%     FunctionHandleSource  Constructor. INPUTS fcn function_handle taking
%                   (t, r, v); StateSize double [1x1] (optional, probed;
%                   see PROPERTIES);
%                   Gradient function_handle (optional); Vectorized
%                   ("auto" | "on" | "off", default "auto"); Breakpoints
%                   double [1xB] offsets in s (optional); BreakpointKinds
%                   string [1xB], "restart" or "interpolate" per
%                   breakpoint, not "kink", which needs a kinkChange()
%                   (optional; empty reads as "restart" throughout). OUTPUT src.
%     prepare       Bind to one run. INPUT context struct [1x1]. OUTPUT src.
%     accel         Acceleration. INPUTS t double [1x1], R double [n x m],
%                   V double [n x m]. OUTPUT A double [n x m].
%     hasGradient   INPUTS none. OUTPUT tf logical [1x1].
%     gradient      INPUTS t, r, v. OUTPUTS Gr, Gv double [n x n]; Gp
%                   double [n x 0], because a handle declares no parameters.
%
%   ERRORS
%     gjToolbox:dynamics:handle       FCN is not a function handle, or does
%                                     not accept three arguments.
%     gjToolbox:dynamics:stateSize    The StateSize probe returned an
%                                     empty acceleration. (A result of the
%                                     wrong LENGTH is refused later, by
%                                     gjToolbox.Dynamics, as
%                                     gjToolbox:dynamics:shapeChanged.)
%     gjToolbox:dynamics:notPrepared  accel() before prepare().
%     gjToolbox:dynamics:noGradient   gradient() with no Gradient supplied.
%     gjToolbox:dynamics:shapeChanged The handle returned columns of
%                                     differing height within one call. It
%                                     is raised here rather than left to
%                                     MATLAB's assignment error so that
%                                     the message names the rule and not a
%                                     line number inside this toolbox.
%
%   ALGORITHM
%     The vectorisation probe calls the handle once with an n-by-2 argument
%     whose two columns are IDENTICAL. A vectorised handle returns an n-by-2
%     with identical columns; a scalar-only one either errors or returns
%     something of the wrong size. Identical columns are what makes the
%     probe safe: any handle that survives it agrees with itself, so a
%     false positive would need a handle that is wrong in exactly the way
%     that is invisible.
%
%   EXAMPLE
%     mu = 3.986004418e14;
%     src = gjToolbox.FunctionHandleSource( ...
%         @(t, r, v) -mu .* r ./ vecnorm(r) .^ 3);
%     src = src.prepare(struct('MaxColumns', 1));
%     a = src.accel(0, [6878e3; 0; 0], [0; 7.6e3; 0]);
%
%   REFERENCES
%     (none) This class implements gjToolbox.DynamicsSource and adds no
%     algorithm of its own.
%
%   See also GJTOOLBOX.DYNAMICSSOURCE, GJTOOLBOX.DYNAMICS.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 14:10 UTC by Claude Opus 5 (Anthropic).

    properties (SetAccess = protected)
        StateSize
        ParameterRule = "none"
        AccelFcn
        Gradient = []
        Vectorized (1, 1) logical = false
    end

    methods
        function obj = FunctionHandleSource(fcn, varargin)
            %FUNCTIONHANDLESOURCE Wrap an acceleration handle.
            arguments
                fcn
            end
            arguments (Repeating)
                varargin
            end
            [opt, dataPairs] = gjToolbox.internal.optionsEntry( ...
                "FunctionHandleSource", ...
                ["Gradient"], varargin);
            data = dataArguments_FunctionHandleSource(dataPairs{:});
            if ~isa(fcn, 'function_handle') || nargin(fcn) ~= 3
                error('gjToolbox:dynamics:handle', ...
                    ['The acceleration must be a function handle of ' ...
                     'three arguments, @(t, r, v); got %s. Time comes ' ...
                     'first even for a time-independent model, so that ' ...
                     'one signature serves every source.'], ...
                    gjToolbox.valueSummary(fcn));
            end
            obj.AccelFcn = fcn;
            obj.Gradient = data.Gradient;
            obj.StateSize = opt.StateSize;
            obj.Breakpoints = opt.Breakpoints;
            obj.BreakpointKinds = opt.BreakpointKinds;
            if isempty(obj.StateSize)
                obj.StateSize = obj.probeStateSize();
            end
            obj.Vectorized = obj.resolveVectorized(opt.Vectorized);
        end

        function obj = prepare(obj, context)
            %PREPARE Bind to one run. A bare handle has nothing to build.
            arguments
                obj (1, 1) gjToolbox.FunctionHandleSource
                context struct = struct()                         %#ok<INUSA>
            end
            obj.ParameterSpec = gjToolbox.DynamicsSource.emptySpec();
            obj.IsPrepared = true;
        end

        function A = accel(obj, t, R, V)
            %ACCEL Acceleration for every column of R and V.
            obj.requirePrepared();
            if obj.Vectorized
                A = obj.AccelFcn(t, R, V);
            else
                % COLLECTED, NOT PRE-ALLOCATED TO size(R). Writing each
                % column into an array sized from the INPUT turns a handle
                % that returns the wrong number of rows into
                % MATLAB:subsassigndimmismatch, raised at a line inside
                % this toolbox - which tells the person who wrote the
                % handle nothing about the rule they broke. Stacked
                % instead, the result reaches gjToolbox.Dynamics's shape
                % check, which names both shapes and says why the kernel
                % needs them to agree.
                m = size(R, 2);
                cols = cell(1, m);
                for j = 1:m
                    cols{j} = obj.AccelFcn(t, R(:, j), V(:, j));
                end
                rows = cellfun(@(c) size(c, 1), cols);
                if any(rows ~= rows(1))
                    error('gjToolbox:dynamics:shapeChanged', ...
                        ['The acceleration handle returned columns of ' ...
                         'differing height at t = %.17g: %s. Every call ' ...
                         'must return the same n-by-1 column.'], ...
                        t, mat2str(rows));
                end
                A = [cols{:}];
            end
        end

        function tf = hasGradient(obj)
            %HASGRADIENT Honest, per rule 3 of the interface.
            tf = ~isempty(obj.Gradient);
        end

        function [Gr, Gv, Gp] = gradient(obj, t, r, v)
            %GRADIENT The supplied partials, or a refusal.
            if isempty(obj.Gradient)
                error('gjToolbox:dynamics:noGradient', ...
                    ['This source wraps a handle that was constructed ' ...
                     'without Gradient, so hasGradient() is false and ' ...
                     'gradient() has nothing to return. Supply ' ...
                     'Gradient = @(t, r, v) deal(Gr, Gv), or let ' ...
                     'gjToolbox.Dynamics use finite differences.']);
            end
            [Gr, Gv] = obj.Gradient(t, r, v);
            Gp = zeros(numel(r), 0);
        end
    end

    properties (Dependent, Hidden, SetAccess = private)
        % The old name of AccelFcn, readable for one release (D-318). It
        % differed from the method accel() only by case.
        Accel
    end

    methods
        function f = get.Accel(obj)
            f = obj.AccelFcn;
        end
    end

    methods (Access = private)

        function n = probeStateSize(obj)
            %PROBESTATESIZE Call the handle once and measure what came back.
            %   ONE CALL WITH A 3-BY-1 ZERO STATE, and n is what comes
            %   back. That finds n for a handle whose output length is
            %   fixed by the model; an elementwise handle returns the
            %   length it was given, 3, whatever it models - which is why
            %   the help says to pass StateSize for any other n.
            probe = zeros(3, 1);
            try
                a = obj.AccelFcn(0, probe, probe);
            catch err
                error('gjToolbox:dynamics:handle', ...
                    ['The acceleration handle could not be probed with a ' ...
                     '3-by-1 state: %s. Pass StateSize explicitly if the ' ...
                     'model is not three-dimensional.'], err.message);
            end
            n = numel(a);
            if n == 0
                error('gjToolbox:dynamics:stateSize', ...
                    'The acceleration handle returned an empty result.');
            end
        end

        function tf = resolveVectorized(obj, mode)
            %RESOLVEVECTORIZED Settle the calling convention ONCE.
            switch mode
                case "on"
                    tf = true;
                    return
                case "off"
                    tf = false;
                    return
            end
            n = obj.StateSize;
            r = ones(n, 1);
            v = 2 * ones(n, 1);
            % IDENTICAL COLUMNS, on purpose: a vectorised handle must return
            % identical columns too, so the probe can only pass for a handle
            % that agrees with itself.
            try
                A = obj.AccelFcn(0, [r r], [v v]);
            catch
                tf = false;
                return
            end
            tf = isequal(size(A), [n 2]) && isequal(A(:, 1), A(:, 2));
        end
    end
end

function data = dataArguments_FunctionHandleSource(data)
% The data this function takes by name: what is no option (options standard, section 2).
arguments
    data.Gradient = []
end
end
