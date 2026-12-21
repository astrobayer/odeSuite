classdef Budget < handle
%BUDGET Count and limit force-model evaluations.
%   Design rule R6: EVERY force-model evaluation in the toolbox passes through
%   a Budget. Force evaluations are the currency of this project - they are
%   the cost function the integrator exists to minimise, and they are the only
%   machine-independent performance metric, so they are counted exactly rather
%   than timed. The limit is also the guard against a runaway iteration: an
%   iteration that keeps evaluating without converging meets MaxEvals and is
%   refused instead of going unnoticed.
%
%   A Budget is a HANDLE object so that the kernel, the planner and the
%   diagnostics all see the same counter without passing it back out of every
%   call. Thread safety is neither provided nor needed: each parfor worker
%   constructs its own Budget (gjToolbox.propagateBatch, level L6).
%
%   COUNTING COST. count() is a handle-method call; in interpreted MATLAB that
%   costs of order 1 microsecond, which is small next to a 30 microsecond
%   force model but NOT free. Two idioms keep it small: resolve the phase to
%   an integer index once before a loop (see gjToolbox.Phase), and count m
%   columns of one vectorised evaluation with a single call, count(idx, m).
%
%   SYNTAX
%     b = gjToolbox.Budget()
%     b = gjToolbox.Budget(maxEvals)
%     b.count(phase)
%     b.count(phase, k)
%     n = b.total
%     s = b.byPhase
%     b.reset()
%     b.summary()
%     t = b.summary()
%
%   PROPERTIES
%     MaxEvals  double  [1 x 1]  Evaluation ceiling, dimensionless. Immutable
%                                after construction. Default Inf. It holds
%                                the evaluations actually SPENT; the
%                                planner's ceiling on the PREDICTED count
%                                is gjToolbox.Options.MaxForceEvals.
%     Counts    double  [1 x 6]  Per-phase counts, indexed by gjToolbox.Phase.
%                                Read-only from outside the class.
%     total     double  [1 x 1]  Dependent. Total evaluations counted.
%     byPhase   struct  [1 x 1]  Dependent. Fields startup, predictor,
%                                corrector, event, interpolant, user, each
%                                double [1x1] - the lowercase names of
%                                gjToolbox.Phase.names. A reseed's
%                                evaluations count under startup, which is
%                                where Plan.BudgetEstimate.Restart is
%                                found after a run.
%
%   METHODS
%     Budget    Constructor. INPUT maxEvals double [1x1], nonnegative, may be
%               Inf; default Inf. OUTPUT b gjToolbox.Budget [1x1].
%     count     Increment a phase. INPUTS phase (string | char |
%               gjToolbox.Phase | double [1x1] index), k double [1x1]
%               increment, a finite non-negative integer, default 1.
%               OUTPUT none.
%     reset     Zero all counters. INPUTS none. OUTPUT none.
%     summary   Report. INPUTS none. OUTPUT t table [7 x 3] with variables
%               Phase (string), Evaluations (double), Percent (double); the
%               last row is the total. With no output argument it prints a
%               formatted block instead.
%     indexOf   (Static) Resolve a phase to its counter index. INPUT phase
%               (string | char | gjToolbox.Phase | double). OUTPUT idx double
%               [1x1] in 1..6.
%
%   ERRORS
%     gjToolbox:budget:exceeded  The count passed MaxEvals. The message
%                                carries the full per-phase breakdown,
%                                because the useful question after a
%                                budget blow-up is always "which phase
%                                ate it".
%     gjToolbox:budget:phase     An unknown phase name, or a numeric index
%                                outside 1..gjToolbox.Phase.numPhases().
%     gjToolbox:budget:count     The increment K is not a finite
%                                non-negative integer (decision D-290).
%
%   ALGORITHM
%     A fixed 1-by-6 double vector plus a running total. No dynamic fields, no
%     map, no growth, no allocation per call. The limit test is one comparison
%     against the cached running total.
%
%   EXAMPLE
%     b = gjToolbox.Budget(1000);
%     iPred = double(gjToolbox.Phase.Predictor);
%     b.count(iPred, 7);           % one vectorised call over 7 columns
%     b.count("corrector");
%     b.summary();
%
%   REFERENCES
%     Berry, M. M. and Healy, L. M. (2004). Implementation of Gauss-Jackson
%     integration for orbit propagation. J. Astronaut. Sci. 52(3), 331-357.
%
%   See also GJTOOLBOX.PHASE, GJTOOLBOX.PROPAGATE.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-07-31 21:05 UTC by Claude Opus 5 (Anthropic).

    properties (SetAccess = immutable)
        MaxEvals = Inf
    end

    properties (SetAccess = private)
        % No size/class validators here on purpose: MATLAB re-validates a
        % property on every indexed assignment, and this one is assigned
        % inside the stepping loop. The constructor establishes the invariant.
        Counts = zeros(1, 6)
    end

    properties (Access = private)
        TotalCount = 0      % cached sum(Counts); avoids a sum() per count()
    end

    properties (Dependent, SetAccess = private)
        total
        byPhase
    end

    methods
        function obj = Budget(maxEvals)
            %BUDGET Construct a force-evaluation budget.
            arguments
                maxEvals (1, 1) double {mustBeNonNan, mustBeNonnegative} = Inf
                % ORDER MATTERS and the first MATLAB run proved it.
                % Validators fire in the order listed, and NaN fails
                % mustBeNonnegative too (NaN >= 0 is false), so with
                % the old order a NaN ceiling was rejected with the
                % message "Value must be nonnegative" - true, useless.
                % NaN is now diagnosed as NaN.
            end
            obj.MaxEvals = maxEvals;
            obj.Counts = zeros(1, gjToolbox.Phase.numPhases());
            obj.TotalCount = 0;
        end

        function count(obj, phase, k)
            %COUNT Increment the counter for one phase.
            %   Hot path: no arguments block (it would cost more than the work
            %   it validates), no allocation, and no string handling at all
            %   when the caller passes an integer index.
            if nargin < 3
                k = 1;
            end

            if isnumeric(phase)
                idx = phase;
                % The literal 6 is deliberate on this line and only this
                % line: calling numPhases() per evaluation would cost more
                % than the counting. tBudget asserts the two agree, so the
                % duplication cannot drift silently.
                if idx < 1 || idx > 6 || idx ~= fix(idx)
                    error('gjToolbox:budget:phase', ...
                        'Phase index must be an integer in 1..%d; got %s.', ...
                        gjToolbox.Phase.numPhases(), gjToolbox.valueSummary(phase));
                end
            else
                idx = gjToolbox.Budget.indexOf(phase);
            end

            % A COUNT IS A FINITE NON-NEGATIVE INTEGER (decision D-290). A NaN
            % made the total NaN, and "t > MaxEvals" is false for NaN, so
            % the ceiling never tripped again; a negative count refunded
            % evaluations. Three scalar comparisons, checked BEFORE the
            % counters change, so a refused call leaves them as they were.
            if ~(k >= 0 && k < Inf && k == fix(k))
                error('gjToolbox:budget:count', ...
                    ['The increment must be a finite non-negative integer ' ...
                     'number of evaluations; got %s.'], ...
                    gjToolbox.valueSummary(k));
            end
            obj.Counts(idx) = obj.Counts(idx) + k;
            t = obj.TotalCount + k;
            obj.TotalCount = t;

            if t > obj.MaxEvals
                obj.throwExceeded();
            end
        end

        function reset(obj)
            %RESET Zero every counter. The ceiling is unaffected.
            obj.Counts(:) = 0;
            obj.TotalCount = 0;
        end

        function varargout = summary(obj, varargin)
            %SUMMARY Per-phase report as a table, or printed when nargout = 0.
            %   obj.summary(FileID = fid, ShowOnScreen = false) prints through
            %   gjToolbox.internal.logbook (ci-admin R8): FileID, a file
            %   identifier from fopen the report also goes to (-1, default:
            %   none); ShowOnScreen, print it on screen (default true).
            options = gjToolbox.internal.optionsEntry("Budget_summary", ...
                string.empty, varargin);
            say = @(varargin) gjToolbox.internal.logbook(sprintf(varargin{:}), ...
                options.FileID, options.ShowOnScreen);                 % R8
            nm  = gjToolbox.Phase.names();
            c   = obj.Counts(:);
            tot = obj.TotalCount;
            den = tot;
            if den == 0
                den = 1;    % avoid 0/0 in an empty report
            end

            pctCol = 100 * c / den;
            t = table([nm; "TOTAL"], [c; tot], [pctCol; 100 * (tot > 0)], ...
                'VariableNames', {'Phase', 'Evaluations', 'Percent'});
            t.Properties.Description = sprintf( ...
                'Force-evaluation budget: %g of %g used', tot, obj.MaxEvals);

            if nargout == 0
                say('\n  Force-evaluation budget\n');
                say('  -----------------------\n');
                for i = 1:numel(nm)
                    say('  %-12s %12g  %6.1f %%\n', nm(i), c(i), pctCol(i));
                end
                say('  %-12s %12g\n', 'TOTAL', tot);
                if isfinite(obj.MaxEvals)
                    say('  %-12s %12g  (%.1f %% of budget)\n', ...
                        'LIMIT', obj.MaxEvals, 100 * tot / obj.MaxEvals);
                else
                    say('  %-12s %12s\n', 'LIMIT', 'none');
                end
                say('\n');
            else
                varargout{1} = t;
            end
        end

        function n = get.total(obj)
            n = obj.TotalCount;
        end

        function s = get.byPhase(obj)
            nm = gjToolbox.Phase.names();
            s = struct();
            for i = 1:numel(nm)
                % CHAR(): a dynamic field name is specified as a
                % character vector, and this is not a hot path.
                s.(char(nm(i))) = obj.Counts(i);
            end
        end
    end

    methods (Static)
        function idx = indexOf(phase)
            %INDEXOF Resolve a phase specifier to its counter index.
            if isa(phase, 'gjToolbox.Phase')
                idx = double(phase);
                return
            end
            if isnumeric(phase)
                idx = iIndexFromNumber(phase);
                return
            end
            if ~(ischar(phase) || isstring(phase)) || ~isscalar(string(phase))
                error('gjToolbox:budget:phase', ...
                    ['Phase must be a name, a gjToolbox.Phase, or an index; ' ...
                     'got %s. Valid names: %s.'], ...
                    gjToolbox.valueSummary(phase), ...
                    strjoin(gjToolbox.Phase.names(), ', '));
            end

            switch lower(string(phase))
                case "startup",     idx = 1;
                case "predictor",   idx = 2;
                case "corrector",   idx = 3;
                case "event",       idx = 4;
                case "interpolant", idx = 5;
                case "user",        idx = 6;
                otherwise
                    error('gjToolbox:budget:phase', ...
                        'Unknown phase "%s". Valid names: %s.', ...
                        string(phase), strjoin(gjToolbox.Phase.names(), ', '));
            end
        end
    end

    methods (Access = private)
        function throwExceeded(obj)
            %THROWEXCEEDED Raise gjToolbox:budget:exceeded with the phase breakdown.
            c = obj.Counts;
            error('gjToolbox:budget:exceeded', ...
                ['Force-evaluation budget exceeded: %g evaluations used, ' ...
                 'limit %g. Breakdown - startup %g, predictor %g, ' ...
                 'corrector %g, event %g, interpolant %g, user %g. ' ...
                 'Raise MaxEvals, enlarge the step, or reduce the corrector ' ...
                 'iteration count.'], ...
                obj.TotalCount, obj.MaxEvals, ...
                c(1), c(2), c(3), c(4), c(5), c(6));
        end
    end
end

% =========================================================================
function idx = iIndexFromNumber(phase)
%IINDEXFROMNUMBER A numeric phase: an integer in 1..numPhases, as a double.
idx = double(phase);
if ~isscalar(idx) || idx < 1 || ...
        idx > gjToolbox.Phase.numPhases() || idx ~= fix(idx)
    error('gjToolbox:budget:phase', ...
        'Phase index must be an integer in 1..%d; got %s.', ...
        gjToolbox.Phase.numPhases(), gjToolbox.valueSummary(phase));
end
end
