classdef Options
%OPTIONS The validated, immutable option set of a propagation.
%   The odeset analogue, as a VALUE CLASS with typed validation at the
%   boundary (design rule R8, project decision Q9, handover L6.1): tab
%   completion lists the options, other functions declare
%   `opts (1, 1) gjToolbox.Options` and get validation for free, and
%   SetAccess = immutable makes "an option set cannot change under a running
%   propagation" a language guarantee - gjToolbox.Solution stores the
%   options that produced it. Value semantics: a copy-with-modification
%   never touches the original.
%
%   ONLY SELF-CONTAINED RULES ARE CHECKED HERE. Anything that needs the
%   dynamics or the arc (a gradient for Variational, output times inside the
%   span, the step against the span, the budget) is the planner's,
%   gjToolbox.corePlan, which errors before any force evaluation.
%
%   SYNTAX
%     opts = gjToolbox.Options(Step = 5)
%     opts = gjToolbox.Options(Step = 5, Order = 10, Startup = "onesided")
%     opts = gjToolbox.Options(opts, Order = 12)          % copy-with-modification
%     opts.display()
%     tf = opts.isDefault("Order")
%
%   PROPERTIES
%     All read-only; each entry gives the default and the reason for it.
%     Order              double  8. Integer 2..14 (Q6): order 8 is Berry
%                        and Healy's, the sweet spot between truncation
%                        error and the stability bound at LEO step sizes.
%     Step               double  REQUIRED. A scalar step magnitude in s, or
%                        an [S x 2] table [h, segmentEnd] with strictly
%                        increasing ends measured from the arc start (the
%                        last end may be Inf: "to the end"). The sign comes
%                        from tspan, never from here. v1.8's segment syntax,
%                        kept because it was good.
%     Epoch              datetime | double  0. The TAI epoch that tspan,
%                        OutputTimes and Restarts are offsets from, in the
%                        grid's forms (D-36): an unzoned datetime read as
%                        TAI, a scalar MJD, or [mjdInt mjdFrac]. 0 is MJD 0,
%                        a bare seconds axis.
%     Startup            string  "centred". "centred" | "onesided" |
%                        "seeded". Centred is the accurate one on a smooth
%                        problem; onesided is what accelerometer data allow.
%     CorrectorIters     double | string  "auto". 1, 2, ... or "auto" (stop
%                        when the corrector change is below CorrectorTol):
%                        at LEO steps the contraction factor is ~1e-5, so
%                        "auto" settles on one pass and PECE costs 2
%                        evaluations per step, not v1.8's 3.
%     MaxCorrectorIters  double  4. The ceiling under "auto".
%     CorrectorTol       double  8*eps. Relative.
%     Variational        string  "none". "none" | "stm" | "stm+params".
%                        "params" alone is refused: the windowed
%                        reconstruction needs the STM (L3.3).
%     EstimateError      logical true. Run the Milne device (D-44c on its
%                        constants).
%     SmoothnessMonitor  logical true. Flag suspected discontinuities.
%     Events             function_handle | []  []. @(t, r, v) -> [g, term,
%                        dir], gjToolbox.coreEvents' signature.
%     OutputTimes        double  []. Offsets from Epoch at which the
%                        solution is interpolated; must lie in the span
%                        (planner).
%     OutputSelection    string | double  "all". "all" every node, full
%                        state; "nodes" every node, trajectory column only;
%                        "final" the last state only; or a vector of global
%                        node indices. The memory policy: a 30-day 5 s arc
%                        with m = 13 is 174 MB under "all".
%     OutputFcn          function_handle | []  []. Streaming callback per
%                        step, @(t, r, v, a) -> stop (logical).
%     MaxForceEvals      double  Inf. Checked against the planner's estimate
%                        before the run and by the Budget during it.
%     Restarts           double  []. Offsets from Epoch at which the table
%                        restarts (D-48: manoeuvres known a priori).
%     Parallel           string  "off". "off" | "batch": never inside one
%                        arc.
%     Verbose            logical false.
%
%   METHODS
%     Options     Constructor. INPUTS an optional base gjToolbox.Options
%                 followed by Name = Value pairs; every name is a property
%                 above. OUTPUT the option set.
%     display     Print the options that differ from their defaults, as a
%                 compact table; "(all defaults)" when none do.
%     isDefault   INPUT name string. OUTPUT logical: the value equals the
%                 default.
%     defaults    (Static) OUTPUT a struct of every default, the one
%                 authority display and isDefault read.
%
%   ERRORS
%     gjToolbox:options:invalid      A value violates its rule; the message
%                                    names the option and the rule.
%     gjToolbox:options:combination  Variational = "params" without the
%                                    STM; CorrectorIters numeric above
%                                    MaxCorrectorIters; Parallel = "batch"
%                                    with an OutputFcn (a callback cannot
%                                    stream from workers).
%     gjToolbox:options:step         Step was not given (it has no default:
%                                    a step is a claim about the problem).
%
%   ALGORITHM
%     A name-value arguments block over the class's own properties
%     (options.?gjToolbox.Options), so only the names given arrive; they
%     overlay the base (or the defaults) in a struct, text is normalised to
%     string and vectors to rows, every value is checked once by one local
%     rule table, and the struct is assigned to the immutable properties.
%     An unknown name is refused by the arguments block itself
%     (MATLAB:TooManyInputs, listing the valid names).
%
%   EXAMPLE
%     opts = gjToolbox.Options(Step = [5 3600; 30 Inf], Order = 10);
%     opts2 = gjToolbox.Options(opts, Startup = "onesided");
%     opts2.display()
%     opts.isDefault("Startup")      % true: opts is untouched
%
%   See also GJTOOLBOX.COREPLAN, GJTOOLBOX.PLAN, GJTOOLBOX.GRID.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 19:30 UTC by Claude Fable 5.1 (Anthropic).

    properties (SetAccess = immutable)
        Order = 8
        Step = []
        Epoch = 0
        Startup = "centred"
        CorrectorIters = "auto"
        MaxCorrectorIters = 4
        CorrectorTol = 8 * eps
        Variational = "none"
        EstimateError = true
        SmoothnessMonitor = true
        Events = []
        OutputTimes = zeros(1, 0)
        OutputSelection = "all"
        OutputFcn = []
        MaxForceEvals = Inf
        Restarts = zeros(1, 0)
        Parallel = "off"
        Verbose = false
    end

    methods
        function obj = Options(base, options)
            %OPTIONS Build from the defaults or from a base set, then validate.
            arguments
                base = []
                options.?gjToolbox.Options
            end
            % Immutable properties are assignable only in the constructor
            % body itself, so the values are assembled, normalised and
            % validated as a struct first and assigned once at the end.
            v = gjToolbox.Options.defaults();
            names = fieldnames(v);
            if ~isempty(base)
                if ~isa(base, 'gjToolbox.Options')
                    error('gjToolbox:options:invalid', ...
                        ['The positional argument must be a gjToolbox.Options to ' ...
                         'copy from; got %s.'], gjToolbox.valueSummary(base));
                end
                for i = 1:numel(names)
                    v.(names{i}) = base.(names{i});
                end
            end
            given = fieldnames(options);
            for i = 1:numel(given)
                v.(given{i}) = options.(given{i});
            end
            v = iNormalise(v);
            iValidate(v);
            for i = 1:numel(names)
                obj.(names{i}) = v.(names{i});
            end
        end

        function display(obj)                                  %#ok<DISPLAY>
            %DISPLAY The options that differ from their defaults.
            d = gjToolbox.Options.defaults();
            names = fieldnames(d);
            rows = strings(0, 1); vals = strings(0, 1);
            for i = 1:numel(names)
                if ~obj.isDefault(names{i})
                    rows(end + 1, 1) = string(names{i});                 %#ok<AGROW>
                    vals(end + 1, 1) = string(gjToolbox.valueSummary( ...
                        obj.(names{i})));                                %#ok<AGROW>
                end
            end
            fprintf('  gjToolbox.Options\n');
            if isempty(rows)
                fprintf('    (all defaults)\n');
                return
            end
            w = max(strlength(rows));
            for i = 1:numel(rows)
                fprintf('    %-*s : %s\n', w, rows(i), vals(i));
            end
        end

        function tf = isDefault(obj, name)
            %ISDEFAULT True when the named option equals its default.
            arguments
                obj
                name (1, 1) string
            end
            d = gjToolbox.Options.defaults();
            if ~isfield(d, name)
                error('gjToolbox:options:invalid', ...
                    '"%s" is not an option; see gjToolbox.Options.', name);
            end
            tf = isequaln(obj.(name), d.(name));
        end
    end

    methods (Static)
        function d = defaults()
            %DEFAULTS Every default, the authority display and isDefault read.
            d = struct('Order', 8, 'Step', [], 'Epoch', 0, 'Startup', "centred", ...
                'CorrectorIters', "auto", 'MaxCorrectorIters', 4, ...
                'CorrectorTol', 8 * eps, 'Variational', "none", ...
                'EstimateError', true, 'SmoothnessMonitor', true, 'Events', [], ...
                'OutputTimes', zeros(1, 0), 'OutputSelection', "all", ...
                'OutputFcn', [], 'MaxForceEvals', Inf, 'Restarts', zeros(1, 0), ...
                'Parallel', "off", 'Verbose', false);
        end
    end
end

% =========================================================================
function obj = iNormalise(obj)
%INORMALISE Canonical forms: strings for text, rows for vectors.
for name = ["Startup", "Variational", "Parallel"]
    v = obj.(name);
    if ischar(v) || (isstring(v) && isscalar(v))
        obj.(name) = string(v);
    end
end
if ischar(obj.CorrectorIters) || isstring(obj.CorrectorIters)
    obj.CorrectorIters = string(obj.CorrectorIters);
end
if ischar(obj.OutputSelection) || (isstring(obj.OutputSelection) ...
        && isscalar(obj.OutputSelection))
    obj.OutputSelection = string(obj.OutputSelection);
end
if isnumeric(obj.OutputTimes)
    obj.OutputTimes = reshape(obj.OutputTimes, 1, []);
end
if isnumeric(obj.Restarts)
    obj.Restarts = reshape(obj.Restarts, 1, []);
end
end

% -------------------------------------------------------------------------
function iValidate(obj)
%IVALIDATE One rule per option; one identifier, the message names both.
if isempty(obj.Step)
    error('gjToolbox:options:step', ...
        ['Step has no default: give a scalar step in s or an [S x 2] table ' ...
         '[h, segmentEnd].']);
end
iRule(isnumeric(obj.Order) && isscalar(obj.Order) && isfinite(obj.Order) ...
    && obj.Order == fix(obj.Order) && obj.Order >= 2 && obj.Order <= 14, ...
    "Order", "an integer in 2..14", obj.Order);
st = obj.Step;
okStep = isa(st, 'double') && isreal(st) && all(isfinite(st(:)) | isinf(st(:)));
if okStep && isscalar(st)
    okStep = isfinite(st) && st > 0;
elseif okStep
    okStep = ismatrix(st) && size(st, 2) == 2 && size(st, 1) >= 1 ...
        && all(isfinite(st(:, 1)) & st(:, 1) > 0) ...
        && all(st(:, 2) > 0) && all(diff(st(:, 2)) > 0) ...
        && all(isfinite(st(1:end - 1, 2)));
end
iRule(okStep, "Step", ['a positive scalar, or an [S x 2] table [h, segmentEnd] ' ...
    'with positive steps and strictly increasing positive ends (only the last ' ...
    'may be Inf)'], st);
ep = obj.Epoch;
okEpoch = (isa(ep, 'datetime') && isscalar(ep) && ~isnat(ep) ...
        && isempty(ep.TimeZone)) ...
    || (isa(ep, 'double') && isscalar(ep) && isfinite(ep)) ...
    || (isa(ep, 'double') && isequal(size(ep), [1 2]) && all(isfinite(ep)) ...
        && ep(1) == fix(ep(1)));
iRule(okEpoch, "Epoch", ...
    "an unzoned TAI datetime, a scalar MJD or [mjdInt mjdFrac]", ep);
iRule(isstring(obj.Startup) ...
    && any(obj.Startup == ["centred", "onesided", "seeded"]), ...
    "Startup", '"centred", "onesided" or "seeded"', obj.Startup);
ci = obj.CorrectorIters;
okCi = (isstring(ci) && isscalar(ci) && ci == "auto") ...
    || (isnumeric(ci) && isscalar(ci) && isfinite(ci) && ci == fix(ci) && ci >= 1);
iRule(okCi, "CorrectorIters", '"auto" or an integer >= 1', ci);
mc = obj.MaxCorrectorIters;
iRule(isnumeric(mc) && isscalar(mc) && isfinite(mc) && mc == fix(mc) && mc >= 1, ...
    "MaxCorrectorIters", "an integer >= 1", mc);
iRule(isnumeric(obj.CorrectorTol) && isscalar(obj.CorrectorTol) ...
    && isfinite(obj.CorrectorTol) && obj.CorrectorTol > 0, "CorrectorTol", ...
    "a positive finite scalar", obj.CorrectorTol);
iRule(isstring(obj.Variational) && any(obj.Variational == ...
    ["none", "stm", "params", "stm+params"]), "Variational", ...
    '"none", "stm" or "stm+params"', obj.Variational);
iRule(islogical(obj.EstimateError) && isscalar(obj.EstimateError), "EstimateError", ...
    "a logical scalar", obj.EstimateError);
iRule(islogical(obj.SmoothnessMonitor) && isscalar(obj.SmoothnessMonitor), ...
    "SmoothnessMonitor", "a logical scalar", obj.SmoothnessMonitor);
iRule(isempty(obj.Events) || isa(obj.Events, 'function_handle'), "Events", ...
    "[] or a function handle @(t, r, v)", obj.Events);
iRule(isa(obj.OutputTimes, 'double') && (isempty(obj.OutputTimes) ...
    || (isrow(obj.OutputTimes) && all(isfinite(obj.OutputTimes)))), "OutputTimes", ...
    "[] or a vector of finite offsets in s", obj.OutputTimes);
os = obj.OutputSelection;
okOs = (isstring(os) && isscalar(os) && any(os == ["all", "nodes", "final"])) ...
    || (isa(os, 'double') && ~isempty(os) && isvector(os) && all(isfinite(os)) ...
        && all(os == fix(os)) && all(os >= 0));
iRule(okOs, "OutputSelection", ...
    '"all", "nodes", "final" or a vector of nonnegative integer node indices', os);
iRule(isempty(obj.OutputFcn) || isa(obj.OutputFcn, 'function_handle'), "OutputFcn", ...
    "[] or a function handle @(t, r, v, a)", obj.OutputFcn);
iRule(isnumeric(obj.MaxForceEvals) && isscalar(obj.MaxForceEvals) ...
    && obj.MaxForceEvals > 0 && ~isnan(obj.MaxForceEvals), "MaxForceEvals", ...
    "a positive scalar (Inf for no limit)", obj.MaxForceEvals);
iRule(isa(obj.Restarts, 'double') && (isempty(obj.Restarts) ...
    || (isrow(obj.Restarts) && all(isfinite(obj.Restarts)))), "Restarts", ...
    "[] or a vector of finite offsets in s", obj.Restarts);
iRule(isstring(obj.Parallel) && any(obj.Parallel == ["off", "batch"]), "Parallel", ...
    '"off" or "batch"', obj.Parallel);
iRule(islogical(obj.Verbose) && isscalar(obj.Verbose), "Verbose", ...
    "a logical scalar", ...
    obj.Verbose);
% combinations that need nothing outside the option set
if obj.Variational == "params"
    error('gjToolbox:options:combination', ...
        ['Variational = "params" needs the state transition matrix for the ' ...
         'windowed reconstruction; ask for "stm+params".']);
end
if isnumeric(obj.CorrectorIters) && obj.CorrectorIters > obj.MaxCorrectorIters
    error('gjToolbox:options:combination', ...
        'CorrectorIters = %d exceeds MaxCorrectorIters = %d.', obj.CorrectorIters, ...
        obj.MaxCorrectorIters);
end
if obj.Parallel == "batch" && ~isempty(obj.OutputFcn)
    error('gjToolbox:options:combination', ...
        'Parallel = "batch" cannot stream through an OutputFcn from the workers.');
end
end

% -------------------------------------------------------------------------
function iRule(ok, name, rule, value)
%IRULE Raise the one identifier with the option, the rule and the value.
if ~ok
    error('gjToolbox:options:invalid', '%s must be %s; got %s.', name, rule, ...
        gjToolbox.valueSummary(value));
end
end
