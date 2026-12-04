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
%     [grid, context] = gjToolbox.internal.corePlanGrid(tspan, opts)
%     [grid, context] = gjToolbox.internal.corePlanGrid(tspan, opts, stateSize)
%
%   INPUTS
%     tspan      double [1 x 2]  Offsets in seconds from the epoch.
%     opts       gjToolbox.Options [1 x 1]  The validated option set.
%     stateSize  double [1 x 1]  n, for the workspace estimate. Optional,
%                                default 3.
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
%       .CorrectorIters    double [1x1]    expected corrector passes per
%                                          step (1 for "auto"); the
%                                          evaluations per step are one
%                                          more
%
%   ERRORS
%     gjToolbox:grid:incommensurate  The span is not a whole number of
%                                    steps. The message names two step sizes
%                                    that would work.
%     gjToolbox:grid:step            The step is zero or non-finite.
%
%   ALGORITHM
%     ONE GRID IS ONE STEP SIZE AND A RUN IS ONE GRID: prepare() is shown
%     one, and the Solution and the native kernel each hold one. The grid is
%     built with opts.Step, which gjToolbox.Options accepts only as a single
%     number (decision D-175).
%
%   EXAMPLE
%     opts = gjToolbox.Options(Order = 8, Step = 60);
%     [g, ctx] = gjToolbox.internal.corePlanGrid([0 86400], opts, 3);
%     ctx.StencilSpan
%
%   REFERENCES
%     (none) This function implements no published algorithm.
%
%   See also GJTOOLBOX.PLAN.CONTEXT, GJTOOLBOX.INTERNAL.COREPLAN,
%   GJTOOLBOX.INTERNAL.COREPLANLAYOUT, GJTOOLBOX.GRID.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 19:30 UTC by Claude Opus 5 (Anthropic).

arguments
    tspan (1, 2) double
    opts (1, 1) gjToolbox.Options
    stateSize (1, 1) double = 3
end

h = opts.Step;
epoch = opts.epochDatetime();
grid = gjToolbox.Grid.fromSpan(epoch, h, tspan);

% THE SPAN IS WIDENED AT BOTH ENDS OF THE INTERVAL, NOT OF THE ARC. Widening
% tspan(1) down and tspan(2) up is right only for a forward arc; on a
% backward one it moved both ends inward, so [5400 0] at h = -60 s declared
% [240 5160] while the startup evaluated up to 5640 (decision D-280).
half = floor(opts.Order / 2);
switch opts.Startup
    case "centred"
        stencilLo = min(tspan) - half * abs(h);
        stencilHi = max(tspan) + half * abs(h);
    otherwise
        % Onesided and seeded never reach before the arc, which is the
        % whole reason they exist.
        stencilLo = min(tspan);
        stencilHi = max(tspan);
end

wantGradient = opts.Variational ~= "none";
context = struct( ...
    'Grid', grid, ...
    'Epoch', epoch, ...
    'Span', tspan, ...
    'StencilSpan', [stencilLo, stencilHi], ...
    'MaxColumns', 1 + wantGradient * 2 * stateSize, ...
    'WantGradient', wantGradient, ...
    'WantParamPartials', contains(opts.Variational, "params"), ...
    'CorrectorIters', opts.correctorEstimate());
end
