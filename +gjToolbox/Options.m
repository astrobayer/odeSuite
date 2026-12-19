classdef Options
%OPTIONS The validated, immutable option set. An odeset analogue, typed.
%   Project decision Q9: a VALUE CLASS, not a struct, and the reasons in
%   order of weight are
%     1 VALIDATION AT THE BOUNDARY. Every option is checked once, when the
%       set is built, by one private method with documented identifiers;
%       a struct would be checked by whoever happened to read it.
%     2 TAB COMPLETION AND doc INTEGRATION. gjToolbox.Options( then Tab
%       lists the options, from resources/functionSignatures.json,
%       whose names tGjOptions compares with defaults() (decision D-247).
%       Since D-332 the options come through the common options engine of
%       the astrobayer toolboxes: names are EXACT (an unknown or misspelt
%       name is refused with the nearest name), and a struct from
%       gjToolbox.optionSet("Options") may be passed instead of pairs.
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
%   dynamics, so it is checked in gjToolbox.internal.corePlanLayout; whether the
%   output times lie in the span depends on the span, so likewise. Checking
%   them here would need this class to know about objects it must not.
%
%   SYNTAX
%     opt = gjToolbox.Options()
%     opt = gjToolbox.Options(Order = 10, Step = 5)
%     opt = gjToolbox.Options(existingOpt, Order = 12)
%     opt = gjToolbox.Options(gjToolbox.optionSet("Options", "Order", 10))
%
%   PROPERTIES
%     Order              double  (8)   2..14, even or odd (decision Q6).
%                                      THE GLOBAL CONVERGENCE ORDER IS
%                                      Order+2: Order is the Gauss-Jackson
%                                      order of the literature ("GJ8"), the
%                                      degree the coefficients are exact
%                                      for (decision D-248). See
%                                      gjToolbox.internal.coreStep.
%     Step               double  (60)  h in seconds, ONE real, finite,
%                                      nonzero number; negative for a
%                                      backward arc. A RUN IS ONE STEP SIZE
%                                      (decision D-175): a row, a column or
%                                      an [h, segmentEndTime] schedule is
%                                      refused. What the step IS depends on
%                                      the integrator that reads it:
%                                        gjToolbox.propagate,
%                                        gjToolbox.altStormerCowell,
%                                        gjToolbox.altIrkGauss
%                                          the integration step;
%                                        gjToolbox.altMcpi
%                                          the SEGMENT length, one
%                                          Chebyshev-Picard segment per
%                                          grid step;
%                                        gjToolbox.altRkn1210
%                                          the REPORTING step: the
%                                          integration step is adaptive.
%     Epoch              datetime or double [1x1] or [1x2]  (NaT)
%                                      datetime (unzoned TAI), a scalar or
%                                      two-part TAI MJD, or NaT for an arc
%                                      with no absolute epoch.
%     Startup            string  ("centred")  "centred" | "onesided" |
%                                      "seeded". "centered" is accepted and
%                                      stored as "centred". Onesided is the
%                                      normal case in real processing and
%                                      costs about one digit. "seeded" is
%                                      set by gjToolbox.Solution.restart
%                                      together with the stored sums it
%                                      resumes from; it is not for direct
%                                      use, and set by hand it is refused
%                                      at the startup
%                                      (gjToolbox:startup:seed).
%     CorrectorIters     double or string  (1)  1 = PECE, 2 = PECEC, or
%                                      "auto"; a real, finite double
%                                      (decision D-291).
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
%     MaxCorrectorIters  double  (4)   The cap on corrector passes under
%                                      CorrectorIters = "auto"; a numeric
%                                      CorrectorIters is the exact count and
%                                      this cap is not read. A finite
%                                      integer >= 1 (decision D-286).
%     CorrectorTol       double  (8*eps)  Relative; one positive, finite
%                                      number (decision D-286).
%     RelTol             double  (1e-10)  ADAPTIVE INTEGRATORS ONLY.
%     AbsTol             double  (1e-9)   Per-step error tolerance, relative
%                                      and absolute, for a method that
%                                      chooses its own step from an embedded
%                                      estimate - today gjToolbox.altRkn1210
%                                      alone. THE FIXED-STEP KERNEL DOES NOT
%                                      READ THEM and does not pretend to: it
%                                      steps opts.Step and reports its error
%                                      through the Milne device. Setting
%                                      them on a fixed-step run changes
%                                      nothing, which is why they are
%                                      documented here as belonging to the
%                                      integrator that reads them
%                                      (decision D-199).
%     Variational        string  ("none")  "none" | "stm" | "params" |
%                                      "stm+params".
%     EstimateError      logical (true)  Run the Milne device.
%     SmoothnessMonitor  logical (true)
%     Events             function_handle  ([])
%                                      [value, isterminal, direction] =
%                                      f(t, r, v), the outputs as in
%                                      MATLAB's ODE event functions but the
%                                      INPUTS are three: t double [1x1], s
%                                      on the tspan axis; r, v double
%                                      [n x 1], m and m/s, the trajectory
%                                      (column 1) as a total. A two-input
%                                      @(t, y) is refused. Called once at
%                                      every node of the arc; a terminal
%                                      event ends the run at the node
%                                      closing its step. See
%                                      gjToolbox.propagate. A crossing is
%                                      found by a SIGN CHANGE between two
%                                      nodes, so two crossings inside one
%                                      step are missed without a word, and
%                                      three are reported as one (decision
%                                      D-294, gjToolbox.internal.coreEvents).
%                                      DIRECTION is read in integration
%                                      order, as ode45 reads it: on a
%                                      BACKWARD arc +1 fires where the
%                                      value decreases in time and -1
%                                      where it increases, and events are
%                                      listed latest first (decision
%                                      D-307).
%     OutputTimes        double  ([])   Evaluate the solution at these
%                                      offsets, s, as the run passes them;
%                                      the answers are kept in sol.Output
%                                      whatever OutputSelection keeps, and
%                                      equal eval at those times (decision
%                                      D-190). Finite and real (decision
%                                      D-291).
%     OutputSelection    string or double [1xK]  ("all")
%                                      "all" | "final" | "nodes" | an index
%                                      vector. THE MEMORY POLICY: a 30-day
%                                      5 s arc with m = 13 is 174 MB if you
%                                      keep everything. "all" keeps every
%                                      node with its column history; "nodes"
%                                      every node without it; "final" the
%                                      last node; an index vector the grid
%                                      nodes it lists - non-negative
%                                      integers, strictly increasing - with
%                                      the column history (decision D-178).
%     OutputFcn          function_handle  ([])
%                                      stop = f(t, R, V, A), called once
%                                      per step with the node it closed:
%                                      t double [1x1], s on the tspan axis;
%                                      R, V, A double [n x m], m, m/s,
%                                      m/s^2, every state column (the
%                                      trajectory first), as totals;
%                                      stop logical [1x1], true ends the
%                                      run. Lets a precise-orbit-
%                                      determination run accumulate normal
%                                      equations without materialising the
%                                      trajectory.
%     MaxForceEvals      double  (Inf)  The ceiling on the PREDICTED force
%                                      evaluations: an integer >= 0, or Inf
%                                      for none. NaN is refused (decision
%                                      D-286). It is compared with the
%                                      plan's BudgetEstimate.Total before
%                                      any evaluation
%                                      (gjToolbox:plan:budget). The
%                                      evaluations actually SPENT are held
%                                      to the dynamics' own counter,
%                                      gjToolbox.Budget.MaxEvals
%                                      (gjToolbox:budget:exceeded).
%     Parallel           string  ("off")  "off" | "batch" | "nodes".
%                                      "batch" parallelises over ARCS, in
%                                      gjToolbox.propagateBatch. NEVER over
%                                      the steps of a summed arc: the
%                                      running sums are sequential by
%                                      construction. "nodes" is
%                                      gjToolbox.altMcpi's alone - Picard
%                                      iteration is the one formulation
%                                      here whose force evaluations within
%                                      an iteration are independent, which
%                                      is the whole reason that component
%                                      exists (decision D-204).
%                                      gjToolbox.propagate warns that it
%                                      cannot honour it on one arc
%                                      (gjToolbox:propagate:
%                                      parallelIgnored); the remaining
%                                      integrators do not read it.
%
%   An option set does not carry Verbose. Nothing that integrates one arc
%   prints, so the switch belongs to gjToolbox.propagateBatch, which takes
%   it as its own name-value argument (decision D-251).
%
%   METHODS
%     Options           Constructor. INPUTS an optional gjToolbox.Options to
%                       copy from, then name-value pairs. OUTPUT opt.
%     epochDatetime     The epoch as an unzoned TAI datetime. INPUTS none.
%                       OUTPUT dt datetime [1x1], NaT when there is none.
%     correctorEstimate The expected corrector evaluations per step, for the
%                       budget. INPUTS none. OUTPUT k double [1x1].
%     disp              Print only the non-defaults. INPUTS none.
%     defaults          (Static) Every option's default, in one place.
%                       INPUTS none. OUTPUT d struct [1x1], one field per
%                       property above.
%
%   ERRORS
%     gjToolbox:options:order      Order is not a real double integer in
%                                  2..14.
%     gjToolbox:options:step       Step is not one real, finite, nonzero
%                                  number: zero, NaN, Inf, empty, complex,
%                                  or more than one element.
%     gjToolbox:options:unknownName  An option name is unknown or misspelt
%                                  (names are exact since D-332; the message
%                                  names the nearest option).
%     gjToolbox:options:badType    A value of another class than its option's:
%                                  complex, text for a number, a number for
%                                  text (the common options engine). A
%                                  number of another class that converts
%                                  exactly is taken as the double.
%     gjToolbox:options:badCall    Pairs that are no pairs.
%     gjToolbox:options:value      A string-valued option is not one of its
%                                  documented values; or OutputSelection is
%                                  neither one of its names nor a vector of
%                                  strictly increasing non-negative integers;
%                                  MaxCorrectorIters is not a finite integer
%                                  >= 1; MaxForceEvals is not an integer
%                                  >= 0 or Inf; CorrectorIters is neither
%                                  "auto" nor a real, finite integer >= 1;
%                                  or OutputTimes holds a NaN, an Inf or a
%                                  complex time.
%     gjToolbox:options:tolerance  RelTol, AbsTol or CorrectorTol is not one
%                                  positive, finite real number.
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
%   See also GJTOOLBOX.PROPAGATE, GJTOOLBOX.INTERNAL.COREPLAN, GJTOOLBOX.SOLUTION.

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
        RelTol
        AbsTol
        Variational
        EstimateError
        SmoothnessMonitor
        Events
        OutputTimes
        OutputSelection
        OutputFcn
        MaxForceEvals
        Parallel
    end

    methods
        function obj = Options(varargin)
            %OPTIONS Build an option set, optionally copying an existing one.
            %   The options come through the common options engine (the
            %   options standard, D-332): pairs, a struct, or both, checked
            %   against the target "Options" of gjToolbox.optionSet; Events and
            %   OutputFcn are data (function handles). A template object's
            %   values fill what the call does not give.
            base = [];
            args = varargin;
            if ~isempty(args) && isa(args{1}, 'gjToolbox.Options')
                base = args{1};
                args = args(2:end);
            end
            [o, dataPairs] = gjToolbox.internal.optionsEntry("Options", ...
                ["Events" "OutputFcn"], args);
            data = dataArguments(dataPairs{:});
            chosen = string(fieldnames(rmfield(o, "meta")))';
            given = [setdiff(chosen, o.meta.assumed), string(dataPairs(1:2:end))];
            for f = string(fieldnames(gjToolbox.Options.defaults()))'
                if any(f == given)
                    if isfield(data, f)
                        obj.(f) = data.(f);
                    else
                        obj.(f) = o.(f);
                    end
                elseif ~isempty(base)
                    obj.(f) = base.(f);
                elseif isfield(data, f)
                    obj.(f) = data.(f);
                else
                    obj.(f) = o.(f);
                end
            end
            % ONE SPELLING IS STORED, so that every reader compares against
            % "centred" alone; the American spelling is accepted as input.
            if (isstring(obj.Startup) || ischar(obj.Startup)) && ...
                    strcmpi(obj.Startup, "centered")
                obj.Startup = "centred";
            end
            obj.validate();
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
            %   The one authority is the schema of the target "Options"
            %   (gjToolbox.optionSet, D-332); this reads it, and adds the data
            %   Events and OutputFcn (empty), so that the constructor, the
            %   display method and the tests agree with the engine.
            o = gjToolbox.optionSet("Options");
            o = rmfield(o, "meta");
            d = struct();
            for f = ["Order" "Step" "Epoch" "Startup" "CorrectorIters" ...
                    "MaxCorrectorIters" "CorrectorTol" "RelTol" "AbsTol" ...
                    "Variational" "EstimateError" "SmoothnessMonitor"]
                d.(f) = o.(f);
            end
            d.Events = [];
            d.OutputTimes = o.OutputTimes;
            d.OutputSelection = o.OutputSelection;
            d.OutputFcn = [];
            d.MaxForceEvals = o.MaxForceEvals;
            d.Parallel = o.Parallel;
        end
    end

    methods (Access = private)
        function validate(obj)
            %VALIDATE Everything that is SELF-CONTAINED, and nothing else.
            %   One check per option, in this order, each a local function
            %   below; the first that fails raises.
            iOrder(obj.Order);
            iStep(obj.Step);

            % THE ADAPTIVE TOLERANCES (decision D-199). Validated here even
            % though only gjToolbox.altRkn1210 reads them: an option set is
            % built once and handed to whichever integrator runs, so a
            % nonsense tolerance must be refused where it is written, not
            % where it happens to be read.
            iTolerance(obj.RelTol, 'RelTol');
            iTolerance(obj.AbsTol, 'AbsTol');

            % THE CORRECTOR AND BUDGET OPTIONS (decision D-286). Every
            % integrator reads them, so a value outside the documented domain
            % is refused here: CorrectorTol = Inf or 1 stopped Newton after
            % one pass (57.5 m off after an hour, silently), 0 or NaN ended
            % in a refusal telling the caller to halve the step, a
            % MaxCorrectorIters of 0.5 ran no corrector at all, and a
            % MaxForceEvals of NaN made every budget comparison false.
            iCorrectorTol(obj.CorrectorTol);
            iCount(obj.MaxCorrectorIters, 'MaxCorrectorIters', 1, false, ...
                'It caps the corrector passes under CorrectorIters = "auto".');
            iCount(obj.MaxForceEvals, 'MaxForceEvals', 0, true, ...
                'Inf, the default, is no ceiling.');

            iMember(obj.Startup, ["centred", "onesided", "seeded"], ...
                'Startup');
            iMember(obj.Variational, ["none", "stm", "params", ...
                "stm+params"], 'Variational');
            iMember(obj.Parallel, ["off", "batch", "nodes"], 'Parallel');

            iCorrectorIters(obj.CorrectorIters);
            iEpoch(obj.Epoch);
            iOutputTimes(obj.OutputTimes);

            iHandle(obj.Events, 3, 'Events');
            iHandle(obj.OutputFcn, 4, 'OutputFcn');

            iOutputSelection(obj.OutputSelection);
        end
    end
end

% =========================================================================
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
function iTolerance(value, name)
%ITOLERANCE A step-control tolerance: one positive, finite real number.
%   ZERO IS REFUSED RATHER THAN TREATED AS "as tight as possible". A step
%   controller dividing by a zero tolerance asks for an infinitely small
%   step and meets gjToolbox.altRkn1210's step floor instead, which would
%   report a refusal naming the arc when the fault is in the option set.
if ~(isnumeric(value) && isscalar(value) && isreal(value) && ...
        isfinite(value) && value > 0)
    error('gjToolbox:options:tolerance', ...
        ['%s must be one positive, finite real tolerance; got %s. It is ' ...
         'read by adaptive integrators only.'], name, ...
        gjToolbox.valueSummary(value));
end
end

% =========================================================================
function iCorrectorTol(value)
%ICORRECTORTOL The corrector tolerance: one positive, finite real number.
%   Inf or a tolerance near one accepts the first pass whatever it
%   achieved; zero or NaN can never be met and ends in a refusal that
%   blames the step (decision D-286).
if ~(isnumeric(value) && isscalar(value) && isreal(value) && ...
        isfinite(value) && value > 0)
    error('gjToolbox:options:tolerance', ...
        ['CorrectorTol must be one positive, finite real tolerance; got ' ...
         '%s. It is the relative size of a corrector update below which ' ...
         'the iteration stops.'], gjToolbox.valueSummary(value));
end
end

% =========================================================================
function iCount(value, name, least, infOk, purpose)
%ICOUNT A count option: one real integer >= least, or Inf where allowed.
%   NaN IS REFUSED BY NAME: every comparison against NaN is false, so a NaN
%   cap is no cap and a NaN count runs no pass (decision D-286).
whole = isnumeric(value) && isscalar(value) && isreal(value) && ...
    ~isnan(value) && value >= least && ...
    ((isfinite(value) && value == fix(value)) || (infOk && value == Inf));
if ~whole
    if infOk
        what = sprintf('an integer >= %d, or Inf', least);
    else
        what = sprintf('a finite integer >= %d', least);
    end
    error('gjToolbox:options:value', '%s must be %s; got %s. %s', ...
        name, what, gjToolbox.valueSummary(value), purpose);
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

% =========================================================================
function iOrder(order)
%IORDER Order: a real double integer inside gjToolbox.orderRange.
%   A REAL DOUBLE (decision D-291): 8+1i passed the comparisons on its real
%   part and int8(8) met MATLAB:mixedClasses later.
[kMin, kMax] = gjToolbox.orderRange();
if ~(isa(order, 'double') && isscalar(order) && ...
        isreal(order) && isfinite(order) && ...
        order == fix(order) && ...
        order >= kMin && order <= kMax)
    error('gjToolbox:options:order', ...
        ['Order must be an integer in [%d, %d]; got %s. It ' ...
         'names the DEGREE the coefficients are exact for, ' ...
         'so the global convergence order is Order+2.'], ...
        kMin, kMax, gjToolbox.valueSummary(order));
end
end

% =========================================================================
function iStep(step)
%ISTEP Step: ONE real, finite, nonzero number (decision D-175).
%   A schedule of steps is refused, not read for its first entry.
if ~(isnumeric(step) && isscalar(step) && ...
        isreal(step) && isfinite(step) && step ~= 0)
    error('gjToolbox:options:step', ...
        ['Step must be one real, finite, nonzero step size in ' ...
         'seconds, negative for a backward arc; got %s. A run is ' ...
         'one step size: a row, a column or a schedule of ' ...
         'several is not accepted.'], ...
        gjToolbox.valueSummary(step));
end
end

% =========================================================================
function iCorrectorIters(iters)
%ICORRECTORITERS A real, finite integer >= 1, or "auto" (decision D-291).
%   Inf and 2+1i were accepted and failed inside the stepper.
if ~(isa(iters, 'double') && ...
        isscalar(iters) && ...
        isreal(iters) && ...
        isfinite(iters) && ...
        iters >= 1 && ...
        iters == fix(iters)) && ...
        ~(isstring(iters) && ...
        iters == "auto")
    error('gjToolbox:options:value', ...
        ['CorrectorIters must be a positive integer or ' ...
         '"auto"; got %s. 1 is PECE and 2 is PECEC.'], ...
        gjToolbox.valueSummary(iters));
end
end

% =========================================================================
function iEpoch(epoch)
%IEPOCH An unzoned datetime (TAI), a one- or two-part MJD, or empty/NaT.
if ~isa(epoch, 'datetime') && ~isempty(epoch) && ...
        ~(isnumeric(epoch) && ...
        ismember(numel(epoch), [1 2]))
    error('gjToolbox:options:epoch', ...
        ['Epoch must be an unzoned TAI datetime, a scalar or ' ...
         'two-part TAI MJD, or NaT; got %s.'], ...
        gjToolbox.valueSummary(epoch));
end
if isa(epoch, 'datetime') && ~isempty(epoch.TimeZone)
    error('gjToolbox:options:epoch', ...
        ['Epoch carries TimeZone "%s". MATLAB has no TAI zone ' ...
         '- TAI is a time SCALE - so the epoch is an UNZONED ' ...
         'datetime understood as TAI (decision Q5). Use ' ...
         'gjToolbox.Grid.utcToTai for a UTC instant.'], ...
        string(epoch.TimeZone));
end
end

% =========================================================================
function iOutputTimes(ot)
%IOUTPUTTIMES Empty or a vector of finite real times (decision D-291).
%   NaN or Inf used to reach the run and come back as an all-NaN row.
%   Whether they lie in the span depends on the span, so
%   gjToolbox.internal.corePlanLayout checks that.
if ~(isnumeric(ot) && isreal(ot) && all(isfinite(ot(:))) && ...
        (isempty(ot) || isvector(ot)))
    error('gjToolbox:options:value', ...
        ['OutputTimes must be empty or a vector of finite real ' ...
         'times, s; got %s.'], gjToolbox.valueSummary(ot));
end
end

% =========================================================================
function iOutputSelection(sel)
%IOUTPUTSELECTION A policy name, or grid node indices (decision D-178).
%   An index vector lists non-negative integers, strictly increasing, at
%   least one. Whether the nodes exist depends on the span, so
%   gjToolbox.internal.corePlanLayout checks that.
named = isstring(sel) && isscalar(sel) && ...
    ismember(sel, ["all", "final", "nodes"]);
indices = isnumeric(sel) && isvector(sel) && ~isempty(sel) && ...
    isreal(sel) && all(isfinite(sel)) && all(sel == fix(sel)) && ...
    all(sel >= 0) && all(diff(sel) > 0);
if ~(named || indices)
    error('gjToolbox:options:value', ...
        ['OutputSelection must be "all", "final", "nodes" or a ' ...
         'vector of grid node indices - non-negative integers, ' ...
         'strictly increasing; got %s.'], ...
        gjToolbox.valueSummary(sel));
end
end

function data = dataArguments(data)
% The data of an option set: the two function handles (options standard, section 2).
arguments
    data.Events = []
    data.OutputFcn = []
end
end
