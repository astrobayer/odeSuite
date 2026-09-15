function [grid, context] = corePlanGrid(tspan, opts, stateSize)
%COREPLANGRID Stage 1 of planning: the grid, and the context prepare() gets.
%   The force model is not involved and is not evaluated. Everything here
%   depends on the span and the options alone, which is what lets it run
%   before the model has been prepared - and the model cannot be prepared
%   until this has run, because the context it needs is built here.
%
%   STENCILSPAN IS THE FIELD THAT MATTERS. It is the set of times a force
%   evaluation may ACTUALLY occur, which for a centred startup reaches
%   (order/2) steps BEFORE the arc begins. In real GRACE processing that is
%   exactly where accelerometer and attitude data do not exist, so a model
%   that cannot serve it must be able to say so at preparation time rather
%   than return NaN on the first step. It is computed here because it
%   depends on the startup mode and the order, neither of which the model
%   knows.
%
%   SYNTAX
%     [grid, context] = gjToolbox.corePlanGrid(tspan, opts, stateSize)
%
%   INPUTS
%     tspan      double [1 x 2]  Offsets in seconds from the epoch.
%     opts       gjToolbox.Options [1 x 1]  The validated option set.
%     stateSize  double [1 x 1]  n, for the workspace estimate.
%
%   OUTPUTS
%     grid     gjToolbox.Grid [1 x 1]  The time base.
%     context  struct [1 x 1]  What prepare() receives. Fields:
%       .Grid              gjToolbox.Grid  the authoritative time base
%       .Epoch             datetime        the arc's epoch, unzoned TAI
%       .Span              double [1x2]    offsets, s
%       .StencilSpan       double [1x2]    where evaluations may occur, s
%       .MaxColumns        double [1x1]    m, for workspace allocation
%       .WantGradient      logical [1x1]   false lets a term skip its
%                                          second-derivative tables
%       .WantParamPartials logical [1x1]
%       .CorrectorIters    double [1x1]    expected evaluations per step
%
%   ERRORS
%     gjToolbox:grid:incommensurate  The span is not a whole number of
%                                    steps. The message names two step sizes
%                                    that would work.
%     gjToolbox:grid:step            The step is zero or non-finite.
%     gjToolbox:plan:stepSchedule    The step schedule changes the step
%                                    inside the span, or ends before the span
%                                    does. The message names the change, or
%                                    the two ends. Raised before the model is
%                                    prepared.
%
%   ALGORITHM
%     The step may be a scalar or an [h, segmentEndTime] schedule, in which
%     row i governs the steps taken after row i-1's end time, up to and
%     including its own. ONE GRID IS ONE STEP SIZE AND A RUN IS ONE GRID:
%     prepare() is shown one, and the Solution and the native kernel each
%     hold one. So the rows that govern the span must give it a single step,
%     and the grid is built with that step; a schedule that changes the step
%     inside the span, or ends before it, is refused (decision D-172). This
%     function used to read the first row alone, and a whole schedule ran at
%     its first step without a word.
%
%   EXAMPLE
%     opts = gjToolbox.Options(Order = 8, Step = 60);
%     [g, ctx] = gjToolbox.corePlanGrid([0 86400], opts, 3);
%     ctx.StencilSpan
%
%   REFERENCES
%     (none) This function implements no published algorithm.
%
%   See also GJTOOLBOX.COREPLAN, GJTOOLBOX.COREPLANLAYOUT, GJTOOLBOX.GRID.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 19:30 UTC by Claude Opus 5 (Anthropic).

arguments
    tspan (1, 2) double
    opts (1, 1) gjToolbox.Options
    stateSize (1, 1) double = 3
end

h = iStepOverSpan(opts.segmentTable(), tspan);
epoch = opts.epochDatetime();
grid = gjToolbox.Grid.fromSpan(epoch, h, tspan);

half = floor(opts.Order / 2);
switch opts.Startup
    case "centred"
        stencilLo = tspan(1) - half * abs(h);
        stencilHi = tspan(2) + half * abs(h);
    otherwise
        % Onesided and seeded never reach before the arc, which is the
        % whole reason they exist.
        stencilLo = min(tspan);
        stencilHi = max(tspan);
end
if h < 0
    [stencilLo, stencilHi] = deal(min(stencilLo, stencilHi), ...
        max(stencilLo, stencilHi));
end

wantGradient = opts.Variational ~= "none";
context = struct( ...
    'Grid', grid, ...
    'Epoch', epoch, ...
    'Span', tspan, ...
    'StencilSpan', [min(stencilLo, stencilHi), max(stencilLo, stencilHi)], ...
    'MaxColumns', 1 + wantGradient * 2 * stateSize, ...
    'WantGradient', wantGradient, ...
    'WantParamPartials', contains(opts.Variational, "params"), ...
    'CorrectorIters', opts.correctorEstimate());
end

% =========================================================================
function h = iStepOverSpan(schedule, tspan)
%ISTEPOVERSPAN The one step the schedule gives the span, or refuse (D-172).
%   gjToolbox.Options has already checked that the steps share a sign and
%   the end times are strictly ordered that way, with Inf only last.
s = sign(schedule(1, 1));
h = schedule(1, 1);
width = tspan(2) - tspan(1);
if ~(isfinite(width) && sign(width) == s)
    % A span with no width, or one running against the step, is
    % Grid.fromSpan's to refuse, and its message names the step it is given.
    return
end
% EXACT COMPARISONS. The end times and the span are times the caller wrote
% on one axis, with no arithmetic between them, and a tolerance would move a
% boundary the caller placed.
ends = reshape(schedule(:, 2), 1, []);
ends(isinf(ends)) = s * Inf;
if s * ends(end) < s * tspan(2)
    error('gjToolbox:plan:stepSchedule', ...
        ['The step schedule ends at %.17g s and the span at %.17g s, so ' ...
         'the steps after %.17g s have no size. Extend the last row''s end ' ...
         'time, or set it to Inf.'], ends(end), tspan(2), ends(end));
end
starts = [-s * Inf, ends(1:end - 1)];
governs = s * ends > s * tspan(1) & s * starts < s * tspan(2);
steps = reshape(schedule(governs, 1), 1, []);
changes = starts(governs);
k = find(steps ~= steps(1), 1);
if ~isempty(k)
    error('gjToolbox:plan:stepSchedule', ...
        ['The step schedule changes the step from %.17g s to %.17g s at ' ...
         '%.17g s, inside the span [%.17g %.17g]. A run is ONE step size ' ...
         '(decision D-172). Integrate [%.17g %.17g] and [%.17g %.17g] as ' ...
         'two arcs, starting the second from the first''s final state.'], ...
        steps(k - 1), steps(k), changes(k), tspan(1), tspan(2), ...
        tspan(1), changes(k), changes(k), tspan(2));
end
h = steps(1);
end
