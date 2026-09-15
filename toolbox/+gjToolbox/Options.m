classdef Options
%OPTIONS The validated, immutable option set. An odeset analogue, typed.
%   Project decision Q9: a VALUE CLASS, not a struct, and the reasons in
%   order of weight are
%     1 TYPED VALIDATION AT THE BOUNDARY. An arguments block gives
%       per-property validators and error identifiers for free; a struct
%       needs fifty lines of isfield and error, which is exactly the v1.8
%       pattern being removed.
%     2 TAB COMPLETION AND doc INTEGRATION. gjToolbox.Options( then Tab
%       lists the options with their types. A struct offers nothing.
%     3 ENFORCEABLE IMMUTABILITY. SetAccess = immutable makes "an option set
%       cannot change under a running propagation" a language guarantee
%       rather than a convention, which matters because gjToolbox.Solution
%       stores the options that produced it.
%     4 A REAL disp METHOD showing only non-defaults.
%     5 TYPE DISPATCH: another function can declare opts (1,1)
%       gjToolbox.Options in its own arguments block and get validation for
%       nothing.
%   The cost is a classdef file instead of a struct, paid once per run
%   rather than per step, so it is invisible in the force-evaluation budget.
%   NOT a handle class: options must copy by value, so that
%   opts2 = gjToolbox.Options(opts, Order = 12) cannot mutate opts.
%
%   WHAT IS VALIDATED HERE AND WHAT IS NOT. Only what is SELF-CONTAINED.
%   Whether Variational is compatible with the dynamics depends on the
%   dynamics, so it is checked in gjToolbox.corePlanLayout; whether the
%   output times lie in the span depends on the span, so likewise. Checking
%   them here would need this class to know about objects it must not.
%
%   SYNTAX
%     opt = gjToolbox.Options()
%     opt = gjToolbox.Options(Order = 10, Step = 5)
%     opt = gjToolbox.Options(existingOpt, Order = 12)
%
%   PROPERTIES
%     Order              double  (8)   2..14, even or odd (decision Q6).
%                                      NAMES THE DEGREE THE COEFFICIENTS ARE
%                                      EXACT FOR; the global convergence
%                                      order is Order+2. See
%                                      gjToolbox.coreStep.
%     Step               double  (60)  h in seconds, or an [S x 2] array of
%                                      [h, segmentEndTime]. May be negative.
%                                      Row i governs the steps after row
%                                      i-1's end time, up to and including
%                                      its own, on the axis tspan is written
%                                      on; only the last row may end at Inf.
%                                      A RUN IS ONE STEP SIZE: a schedule
%                                      whose step changes inside the span is
%                                      refused at planning (decision D-172).
%     Epoch              (NaT)         datetime (unzoned TAI), a scalar or
%                                      two-part TAI MJD, or NaT for an arc
%                                      with no absolute epoch.
%     Startup            string  ("centred")  "centred" | "onesided" |
%                                      "seeded". Onesided is the normal case
%                                      in real processing and costs about
%                                      one digit.
%     CorrectorIters     (1)           1 = PECE, 2 = PECEC, or "auto".
%                                      WITH ANALYTIC GRADIENTS THE
%                                      CONTRACTION CAN BE PREDICTED rather
%                                      than measured: theta ~ h^2 |gamma*|
%                                      rho(Gr), and for LEO rho(Gr) =
%                                      2 mu/r^3 = 2.45e-6 s^-2 at r = 6878
%                                      km, so theta is about 6e-6 at h = 5 s
%                                      and 1e-3 at h = 60 s - three orders
%                                      inside the contraction bound. PECE is
%                                      safe with enormous margin for LEO,
%                                      which is why 1 and not 3 is the
%                                      default.
%     MaxCorrectorIters  double  (4)
%     CorrectorTol       double  (8*eps)  Relative.
%     Variational        string  ("none")  "none" | "stm" | "params" |
%                                      "stm+params".
%     EstimateError      logical (true)  Run the Milne device.
%     SmoothnessMonitor  logical (true)
%     Events             ([])           Function handle, ODE convention.
%                                      Called once at every node of the
%                                      arc; a terminal event ends the run
%                                      at the node closing its step. See
%                                      gjToolbox.propagate.
%     OutputTimes        double  ([])   Evaluate the solution at these
%                                      offsets, s.
%     OutputSelection    ("all")        "all" | "final" | "nodes" | an index
%                                      vector. THE MEMORY POLICY: a 30-day
%                                      5 s arc with m = 13 is 174 MB if you
%                                      keep everything.
%     OutputFcn          ([])           stop = f(t, R, V, A), called per
%                                      step. Lets a precise-orbit-
%                                      determination run accumulate normal
%                                      equations without materialising the
%                                      trajectory.
%     MaxForceEvals      double  (Inf)
%     Parallel           string  ("off")  "off" | "batch". NEVER inside a
%                                      single arc: the running sums are
%                                      sequential by construction.
%     Verbose            logical (false)
%
%   METHODS
%     Options           Constructor. INPUTS an optional gjToolbox.Options to
%                       copy from, then name-value pairs. OUTPUT opt.
%     firstStep         The scalar h of the first segment. INPUTS none.
%                       OUTPUT h double [1x1].
%     segmentTable      The step schedule as an [S x 2] array. INPUTS none.
%                       OUTPUT t double [S x 2].
%     epochDatetime     The epoch as an unzoned TAI datetime. INPUTS none.
%                       OUTPUT dt datetime [1x1], NaT when there is none.
%     correctorEstimate The expected corrector evaluations per step, for the
%                       budget. INPUTS none. OUTPUT k double [1x1].
%     disp              Print only the non-defaults. INPUTS none.
%
%   ERRORS
%     gjToolbox:options:order      Order is outside 2..14 or not an integer.
%     gjToolbox:options:step       Step is zero, non-finite, or a badly
%                                  shaped segment table: steps of both
%                                  signs, or end times that are NaN, not
%                                  strictly ordered in the direction of the
%                                  step, or infinite before the last row.
%     gjToolbox:options:value      A string-valued option is not one of its
%                                  documented values.
%     gjToolbox:options:epoch      Epoch is neither a datetime, a TAI MJD,
%                                  nor NaT.
%     gjToolbox:options:handle     Events or OutputFcn is not a function
%                                  handle of the documented arity.
%
%   ALGORITHM
%     None. This class validates and stores.
%
%   EXAMPLE
%     opt = gjToolbox.Options(Order = 10, Step = 5, Variational = "stm");
%     tighter = gjToolbox.Options(opt, Step = 1);
%     disp(tighter)
%
%   REFERENCES
%     (none) This class implements no published algorithm.
%
%   See also GJTOOLBOX.PROPAGATE, GJTOOLBOX.COREPLAN, GJTOOLBOX.SOLUTION.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 19:30 UTC by Claude Opus 5 (Anthropic).

    properties (SetAccess = immutable)
        Order
        Step
        Epoch
        Startup
        CorrectorIters
        MaxCorrectorIters
        CorrectorTol
        Variational
        EstimateError
        SmoothnessMonitor
        Events
        OutputTimes
        OutputSelection
        OutputFcn
        MaxForceEvals
        Parallel
        Verbose
    end

    methods
        function obj = Options(varargin)
            %OPTIONS Build an option set, optionally copying an existing one.
            base = [];
            args = varargin;
            if ~isempty(args) && isa(args{1}, 'gjToolbox.Options')
                base = args{1};
                args = args(2:end);
            end
            given = iParse(args);
            defaults = gjToolbox.Options.defaults();
            names = string(fieldnames(defaults)).';
            for f = names
                if isfield(given, f)
                    obj.(f) = given.(f);
                elseif ~isempty(base)
                    obj.(f) = base.(f);
                else
                    obj.(f) = defaults.(f);
                end
            end
            obj.validate();
        end

        function h = firstStep(obj)
            %FIRSTSTEP The scalar step of the first segment.
            t = obj.segmentTable();
            h = t(1, 1);
        end

        function t = segmentTable(obj)
            %SEGMENTTABLE The step schedule, as [h, segmentEndTime] rows.
            if isscalar(obj.Step)
                t = [obj.Step, Inf];
            else
                t = obj.Step;
            end
        end

        function dt = epochDatetime(obj)
            %EPOCHDATETIME The epoch as an unzoned TAI datetime.
            e = obj.Epoch;
            if isa(e, 'datetime')
                dt = e;
                return
            end
            if isempty(e) || all(isnan(e))
                dt = NaT;
                return
            end
            if isscalar(e)
                e = [floor(e), e - floor(e)];
            end
            dt = datetime(1858, 11, 17) + days(e(1)) + seconds(e(2) * 86400);
        end

        function k = correctorEstimate(obj)
            %CORRECTORESTIMATE Expected corrector evaluations per step.
            %   For "auto" the prediction is ONE, because with analytic
            %   gradients the contraction factor for LEO is about 1e-3 at
            %   h = 60 s and "auto" settles on a single pass. Predicting
            %   the CAP instead would overstate every budget by a factor of
            %   four and make the estimate useless for planning.
            if isnumeric(obj.CorrectorIters)
                k = obj.CorrectorIters;
            else
                k = 1;
            end
        end

        function disp(obj)
            %DISP Print only what differs from the defaults.
            %   DISP AND NOT DISPLAY. Overloading display is the legacy
            %   mechanism and MATLAB discourages it; disp is what both
            %   disp(opt) and an unterminated statement end up calling
            %   through the default display path.
            defaults = gjToolbox.Options.defaults();
            names = string(fieldnames(defaults)).';
            shown = strings(0, 1);
            for f = names
                % ISEQUALN, NOT ISEQUAL. NaT is the documented default for
                % Epoch and isequal(NaT, NaT) is FALSE, exactly as it is
                % for NaN - so a default-constructed option set printed
                % "non-default: Epoch NaT" and could never report "all
                % defaults". isequaln is the comparison that means "the
                % same value, missing included".
                if ~isequaln(obj.(f), defaults.(f))
                    shown(end + 1) = sprintf("  %-18s %s", f, ...
                        gjToolbox.valueSummary(obj.(f)));         %#ok<AGROW>
                end
            end
            if isempty(shown)
                fprintf('  gjToolbox.Options: all defaults\n');
            else
                fprintf('  gjToolbox.Options, non-default:\n%s\n', ...
                    strjoin(shown, newline));
            end
        end
    end

    methods (Static)
        function d = defaults()
            %DEFAULTS Every option's default, in ONE place.
            %   One authority: the constructor, the display method and the
            %   tests all read this, so "the default" cannot be two things.
            d = struct( ...
                'Order', 8, ...
                'Step', 60, ...
                'Epoch', NaT, ...
                'Startup', "centred", ...
                'CorrectorIters', 1, ...
                'MaxCorrectorIters', 4, ...
                'CorrectorTol', 8 * eps, ...
                'Variational', "none", ...
                'EstimateError', true, ...
                'SmoothnessMonitor', true, ...
                'Events', [], ...
                'OutputTimes', [], ...
                'OutputSelection', "all", ...
                'OutputFcn', [], ...
                'MaxForceEvals', Inf, ...
                'Parallel', "off", ...
                'Verbose', false);
        end
    end

    methods (Access = private)
        function validate(obj)
            %VALIDATE Everything that is SELF-CONTAINED, and nothing else.
            [kMin, kMax] = gjToolbox.orderRange();
            if ~(isnumeric(obj.Order) && isscalar(obj.Order) && ...
                    isfinite(obj.Order) && obj.Order == fix(obj.Order) && ...
                    obj.Order >= kMin && obj.Order <= kMax)
                error('gjToolbox:options:order', ...
                    ['Order must be an integer in [%d, %d]; got %s. It ' ...
                     'names the DEGREE the coefficients are exact for, ' ...
                     'so the global convergence order is Order+2.'], ...
                    kMin, kMax, gjToolbox.valueSummary(obj.Order));
            end

            t = obj.segmentTable();
            if size(t, 2) ~= 2 || isempty(t) || ...
                    any(~isfinite(t(:, 1))) || any(t(:, 1) == 0)
                error('gjToolbox:options:step', ...
                    ['Step must be a nonzero finite scalar or an [S x 2] ' ...
                     'array of [h, segmentEndTime]; got %s.'], ...
                    gjToolbox.valueSummary(obj.Step));
            end
            iSchedule(t, obj.Step);

            iMember(obj.Startup, ["centred", "onesided", "seeded"], ...
                'Startup');
            iMember(obj.Variational, ["none", "stm", "params", ...
                "stm+params"], 'Variational');
            iMember(obj.Parallel, ["off", "batch"], 'Parallel');

            if ~(isnumeric(obj.CorrectorIters) && ...
                    isscalar(obj.CorrectorIters) && ...
                    obj.CorrectorIters >= 1 && ...
                    obj.CorrectorIters == fix(obj.CorrectorIters)) && ...
                    ~(isstring(obj.CorrectorIters) && ...
                    obj.CorrectorIters == "auto")
                error('gjToolbox:options:value', ...
                    ['CorrectorIters must be a positive integer or ' ...
                     '"auto"; got %s. 1 is PECE and 2 is PECEC.'], ...
                    gjToolbox.valueSummary(obj.CorrectorIters));
            end

            if ~isa(obj.Epoch, 'datetime') && ~isempty(obj.Epoch) && ...
                    ~(isnumeric(obj.Epoch) && ...
                    ismember(numel(obj.Epoch), [1 2]))
                error('gjToolbox:options:epoch', ...
                    ['Epoch must be an unzoned TAI datetime, a scalar or ' ...
                     'two-part TAI MJD, or NaT; got %s.'], ...
                    gjToolbox.valueSummary(obj.Epoch));
            end
            if isa(obj.Epoch, 'datetime') && ~isempty(obj.Epoch.TimeZone)
                error('gjToolbox:options:epoch', ...
                    ['Epoch carries TimeZone "%s". MATLAB has no TAI zone ' ...
                     '- TAI is a time SCALE - so the epoch is an UNZONED ' ...
                     'datetime understood as TAI (decision Q5). Use ' ...
                     'gjToolbox.Grid.utcToTai for a UTC instant.'], ...
                    string(obj.Epoch.TimeZone));
            end

            iHandle(obj.Events, 3, 'Events');
            iHandle(obj.OutputFcn, 4, 'OutputFcn');

            if ~(isstring(obj.OutputSelection) && ...
                    ismember(obj.OutputSelection, ["all", "final", ...
                    "nodes"])) && ~isnumeric(obj.OutputSelection)
                error('gjToolbox:options:value', ...
                    ['OutputSelection must be "all", "final", "nodes" or ' ...
                     'an index vector; got %s.'], ...
                    gjToolbox.valueSummary(obj.OutputSelection));
            end
        end
    end
end

% =========================================================================
function s = iParse(args)
%IPARSE Name-value pairs into a struct, with a readable refusal.
s = struct();
if mod(numel(args), 2) ~= 0
    error('gjToolbox:options:value', ...
        ['Options take name-value pairs; got %d arguments after the ' ...
         'optional template.'], numel(args));
end
known = string(fieldnames(gjToolbox.Options.defaults())).';
for k = 1:2:numel(args)
    name = string(args{k});
    if ~ismember(name, known)
        error('gjToolbox:options:value', ...
            'Unknown option "%s". Known options: %s.', name, ...
            strjoin(known, ", "));
    end
    s.(name) = args{k + 1};
end
end

% =========================================================================
function iSchedule(t, step)
%ISCHEDULE What a step schedule means on its own (decision D-172).
%   Row i governs the steps taken after row i-1's end time, up to and
%   including its own. That reading needs the steps to run one way and the
%   end times to be strictly ordered that way, and an infinite end time -
%   "the schedule does not end" - can only be said by the last row. Each
%   shape refused here used to be accepted and then ignored.
s = sign(t(1, 1));
ends = t(:, 2);
open = isinf(ends);
problem = "";
if any(sign(t(:, 1)) ~= s)
    problem = "its steps differ in sign";
elseif any(isnan(ends))
    problem = "an end time is NaN";
elseif any(open(1:end - 1))
    problem = "an end time before the last row is infinite";
elseif any(s * diff(ends(~open)) <= 0)
    problem = "its end times are not strictly ordered in the direction " + ...
        "of the step";
end
if problem ~= ""
    error('gjToolbox:options:step', ...
        ['Step is a schedule of [h, segmentEndTime] rows, and %s; got %s. ' ...
         'Row i governs the steps after row i-1''s end time, up to and ' ...
         'including its own, and only the last row may end at Inf.'], ...
        problem, mat2str(step));
end
end

% =========================================================================
function iMember(value, allowed, name)
%IMEMBER A string option must be one of its documented values.
if ~(isstring(value) || ischar(value)) || ~ismember(string(value), allowed)
    error('gjToolbox:options:value', ...
        '%s must be one of %s; got %s.', name, strjoin(allowed, ", "), ...
        gjToolbox.valueSummary(value));
end
end

% =========================================================================
function iHandle(value, arity, name)
%IHANDLE A callback must be a handle of the documented arity, or empty.
if isempty(value)
    return
end
if ~isa(value, 'function_handle') || ...
        (nargin(value) >= 0 && nargin(value) ~= arity)
    error('gjToolbox:options:handle', ...
        ['%s must be a function handle taking %d arguments, or empty; ' ...
         'got %s.'], name, arity, gjToolbox.valueSummary(value));
end
end
