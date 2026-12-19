function vdyn = modelVariational(dyn, varargin)
%MODELVARIATIONAL Extend a dynamics with its state transition matrix.
%   Turns a dynamics that has a gradient into the extended second-order
%   system whose extra columns are the state transition matrix and the
%   parameter sensitivities, integrated by the same Gauss-Jackson kernel on
%   the same grid (design rule R4).
%
%   THE MEMORY ARITHMETIC, because it decides whether reduced-dynamic POD is
%   usable at all. A one-day arc with 15-minute buckets and three components
%   declares 96*3 = 288 parameters, which naively is m = 1 + 6 + 288 = 295
%   columns. DO NOT CARRY THEM. Exploit the block-triangular structure in
%   time:
%
%     dr/dp_j is IDENTICALLY ZERO before bucket j opens, so it is not
%     propagated;
%     while bucket j is OPEN the column obeys the inhomogeneous equation
%     from zero initial conditions, forced by Gp - three or six active
%     columns, never more;
%     when bucket j CLOSES, Gp becomes zero, the column obeys the
%     HOMOGENEOUS equation, and it is simply transported by Phi. Store the
%     2n-vector at the closing time and store Phi(t_j, t0); reconstruct any
%     later value as Phi(t,t0) Phi(t_j,t0)^-1 d[r;v]/dp_j(t_j).
%
%   Net: about 1 + 2n + 3 = 10 carried columns instead of 295, and
%   B*2n + B*(2n)^2 stored doubles, which for 96 buckets and n = 3 is 3.5e4
%   doubles - nothing. The delicate step is the INVERSE over a long arc, so
%   gjToolbox.Solution reports cond(Phi) and a user can see it degrading
%   rather than infer it from a bad answer.
%
%   MODE "params" REQUIRES "stm", because the reconstruction above needs
%   Phi. Asking for "params" alone raises
%   gjToolbox:variational:paramsNeedStm rather than quietly turning the
%   state transition matrix on: a run that silently costs six more columns
%   than the caller asked for is a run whose memory estimate was wrong.
%
%   SYNTAX
%     vdyn = gjToolbox.modelVariational(dyn)
%     vdyn = gjToolbox.modelVariational(dyn, mode)
%     vdyn = gjToolbox.modelVariational(dyn, mode, ActiveParameters = idx)
%     vdyn = gjToolbox.modelVariational(dyn, mode, ActiveParameters = idx, ...
%                Windows = w)
%
%   INPUTS
%     dyn   gjToolbox.Dynamics [1 x 1]  The base dynamics. Must have a
%                                       gradient.
%     mode  string [1 x 1]  "none" | "stm" | "params" | "stm+params".
%                           Default "stm". "stm+params" needs DYN
%                           PREPARED: the parameters are declared by
%                           prepare(), and an unprepared source declares
%                           none (decision D-288).
%
%   OUTPUTS
%     vdyn  gjToolbox.Dynamics [1 x 1]  The extended system. Its
%           .Source.ColumnMap says what every column is, and
%           gjToolbox.Solution slices Phi back out with it. For mode
%           "none" the input is returned unchanged.
%
%   OPTIONS
%     ActiveParameters  double [1 x q]  Which declared parameters get a
%                           carried column. Default: all of them, which is
%                           correct for a small fixed parameter set and
%                           wrong for a bucketed one - the planner passes
%                           the windowed subset.
%     Windows  double [q x 2]  ActiveFrom and ActiveTo per carried column,
%                           s. Default [-Inf +Inf] for each, meaning always
%                           forced. Read only for an extended system used on
%                           its own: gjToolbox.propagate assigns each carried
%                           column its parameter per segment instead, through
%                           VariationalSource.withActive (decision D-187).
%
%   ERRORS
%     gjToolbox:variational:noGradient      DYN has no gradient and MODE is
%                                           not "none".
%     gjToolbox:variational:paramsNeedStm   MODE is "params" without "stm".
%     gjToolbox:variational:mode            MODE is not one of the four.
%     gjToolbox:variational:parameters      An ActiveParameters index is
%                                           outside the declared count.
%     gjToolbox:variational:notPrepared     MODE is "stm+params" and DYN
%                                           has not been prepared, so its
%                                           parameters are not declared
%                                           yet (decision D-288).
%
%   ALGORITHM
%     m = 1 + 2n (for "stm") + q (carried sensitivities). For n = 3 with a
%     bucketed model that is typically 10. The extended accel evaluates the
%     gradient ONCE at the trajectory column and applies it to all the
%     others with a single matrix multiply.
%
%     THE BUDGET IS NOT CHARGED FOR THE EXTRA COLUMNS. They are advanced by
%     Gr and Gv, which is a matrix multiply and not a force evaluation, so
%     the outer adapter is built with CountMode = "none" and the inner one
%     does the counting. Charging them would overstate a state-transition
%     run sevenfold and make the one machine-independent performance number
%     this toolbox reports meaningless.
%
%   EXAMPLE
%     r0 = [6878e3; 0; 0];
%     v0 = [0; 7.613e3; 0];
%     dyn = gjToolbox.Dynamics(gjToolbox.referenceTwoBody());
%     vdyn = gjToolbox.modelVariational(dyn, "stm");
%     map = vdyn.Source.ColumnMap;
%     [R0, V0] = gjToolbox.VariationalSource.initialState(map, r0, v0);
%     disp(size(R0))      % 3 7: the trajectory and six Phi columns
%
%   REFERENCES
%     Montenbruck, O. and Gill, E. (2000). Satellite Orbits, section 7.1.
%     Jaggi, A., Hugentobler, U. and Beutler, G. (2006). Pseudo-stochastic
%     orbit modeling techniques for low-Earth orbiters. J. Geod. 80, 47-60,
%     for the bucketed empirical accelerations the windowing serves.
%
%   See also GJTOOLBOX.VARIATIONALSOURCE, GJTOOLBOX.DYNAMICS,
%   GJTOOLBOX.SOLUTION.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 14:10 UTC by Claude Opus 5 (Anthropic).

arguments
    dyn (1, 1) gjToolbox.Dynamics
end
arguments (Repeating)
    varargin
end
[opt, ~, leading] = gjToolbox.internal.optionsEntry("modelVariational", ...
    string.empty, varargin, 1);
mode = leadingArguments(leading{:});
valid = ["none", "stm", "params", "stm+params"];
if ~ismember(mode, valid)
    error('gjToolbox:variational:mode', ...
        'MODE must be one of %s; got "%s".', strjoin(valid, ", "), mode);
end
if mode == "none"
    vdyn = dyn;
    return
end
if mode == "params"
    error('gjToolbox:variational:paramsNeedStm', ...
        ['MODE "params" needs "stm": the time-windowed sensitivity ' ...
         'scheme reconstructs a closed bucket as Phi(t,t0) ' ...
         'Phi(t_j,t0)^-1 s(t_j), which has no meaning without Phi. Ask ' ...
         'for "stm+params". This refuses rather than turning "stm" on ' ...
         'quietly, because a run that costs six more columns than the ' ...
         'caller planned for is a run whose memory estimate was wrong.']);
end
if ~dyn.HasGradient
    error('gjToolbox:variational:noGradient', ...
        ['MODE "%s" needs partial derivatives and %s has none. Give the ' ...
         'source an analytic gradient (the primary path, decision Q2), ' ...
         'or construct the dynamics with FiniteDifferenceFallback = true ' ...
         'and accept about 1e-8 relative on the state transition ' ...
         'matrix.'], mode, class(dyn.Source));
end

n = dyn.StateSize;
wantParams = contains(mode, "params");
[active, windows] = iCarriedColumns(dyn, mode, wantParams, opt);

map = iColumnMap(n, mode, active);
src = gjToolbox.VariationalSource(dyn, mode, map, windows);
% A NATIVE INNER DYNAMICS STAYS NATIVE (D-238): the adapter of
% mex/gj_variational.h forms the columns in C from its entry and its
% NativeGradient, built at prepare; any other binding is integrated in MATLAB.
binding = "vectorized";
if dyn.Binding == "native"
    binding = "native";
end
vdyn = gjToolbox.Dynamics(src, Binding = binding, ...
    Budget = dyn.Budget, CountMode = "none", ...
    ValidateGradient = false, FiniteDifferenceFallback = false, ...
    Phase = dyn.Phase);
end

% =========================================================================
function map = iColumnMap(n, mode, active)
%ICOLUMNMAP What every column of the extended state is.
%   ONE AUTHORITY. The driver builds the initial state from this, the
%   kernel carries it, and gjToolbox.Solution slices Phi back out with it.
%   Three places computing the same layout independently is how a partial
%   derivative ends up in the wrong column with nothing to say so.
map = struct();
map.StateSize = n;
map.Mode = mode;
map.Trajectory = 1;
next = 2;
if contains(mode, "stm")
    map.PhiR = next:(next + n - 1);
    next = next + n;
    map.PhiV = next:(next + n - 1);
    next = next + n;
else
    map.PhiR = zeros(1, 0);
    map.PhiV = zeros(1, 0);
end
q = numel(active);
map.Parameter = next:(next + q - 1);
map.ParameterId = active;
map.Columns = next + q - 1;
end

% =========================================================================
function [active, windows] = iCarriedColumns(dyn, mode, wantParams, opt)
%ICARRIEDCOLUMNS Which declared parameters get a column, and their windows.
%   INPUTS   dyn         gjToolbox.Dynamics [1x1]  the base dynamics
%            mode        string [1x1]              the validated MODE
%            wantParams  logical [1x1]             MODE carries "params"
%            opt         struct [1x1]              ActiveParameters, Windows
%   OUTPUTS  active      double [1 x q]            declared parameter indices
%            windows     double [q x 2]            ActiveFrom, ActiveTo, s

% THE PARAMETERS ARE DECLARED AT PREPARE (decision D-288). An unprepared
% source has ParameterSpec = [], which would read as "no parameters" and
% give the seven columns of "stm" for "stm+params" without a word, so it
% is refused. A PREPARED source with no parameters is a different case and
% is answered: it declares none, so there is no sensitivity to carry.
if wantParams && ~dyn.Source.IsPrepared
    error('gjToolbox:variational:notPrepared', ...
        ['MODE "%s" needs the parameters %s declares, and they are ' ...
         'declared by prepare(), which has not run. Prepare the dynamics ' ...
         'first - dyn = dyn.prepare(context) - or let gjToolbox.propagate ' ...
         'do it.'], mode, class(dyn.Source));
end
spec = dyn.Source.ParameterSpec;
declared = 0;
if wantParams && ~isempty(spec)
    declared = spec.Count;
end

active = opt.ActiveParameters;
if wantParams && isempty(active)
    active = 1:declared;
end
if any(active < 1 | active > declared | active ~= fix(active))
    error('gjToolbox:variational:parameters', ...
        ['ActiveParameters must be integer indices into the %d declared ' ...
         'parameters; got %s.'], declared, ...
        gjToolbox.valueSummary(active));
end

windows = opt.Windows;
if isempty(windows)
    windows = repmat([-Inf Inf], numel(active), 1);
end
if size(windows, 1) ~= numel(active) || size(windows, 2) ~= 2
    error('gjToolbox:variational:parameters', ...
        ['Windows must be %d-by-2, one [ActiveFrom ActiveTo] per carried ' ...
         'column; got %s.'], numel(active), mat2str(size(windows)));
end
end

function mode = leadingArguments(mode)
% The optional positional arguments, as the arguments block declared them.
arguments
    mode (1, 1) string = "stm"
end
end
