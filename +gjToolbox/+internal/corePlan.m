function [plan, dyn] = corePlan(dyn, tspan, opts)
%COREPLAN Decide everything that must be settled before the first force call.
%   PURE. Neither stage evaluates the force model. That is not a style
%   preference: it is what makes "an invalid run errors before anything is
%   paid for" a testable property rather than an aspiration, and
%   tPlan asserts it with a mock that counts calls.
%
%   TWO STAGES, WITH THE MODEL'S prepare() BETWEEN THEM, because there is a
%   genuine circularity:
%       the layout needs ParameterSpec, to size columns and the schedule;
%       ParameterSpec needs the grid, because a 15-minute-bucket empirical
%         model is 288 parameters over a day and 8640 over 30;
%       the grid needs only tspan and the options.
%   So the grid is built first, the model is prepared against it, and only
%   then is the layout decided. gjToolbox.internal.corePlanGrid and
%   gjToolbox.internal.corePlanLayout are the two stages and are callable separately,
%   because gjToolbox.propagateBatch prepares once per worker against a
%   shared grid.
%
%   WHY THREE FUNCTIONS AND NOT ONE WITH TWO METHODS (decision D-51). P-46
%   writes them as gjToolbox.corePlan.grid and .layout. MATLAB has no such
%   thing: a name with static methods is a classdef, and corePlan(dyn,
%   tspan, opts) would then be a CONSTRUCTOR returning a corePlan rather
%   than a Plan. Three functions in gjToolbox.internal is the closest
%   honest rendering, and it matches the project's one-function-one-job
%   rule.
%
%   SYNTAX
%     plan = gjToolbox.internal.corePlan(dyn, tspan, opts)
%     [plan, dyn] = gjToolbox.internal.corePlan(dyn, tspan, opts)
%
%   INPUTS
%     dyn    gjToolbox.Dynamics [1 x 1]  UNPREPARED. This function prepares
%                                        it, because the context prepare()
%                                        needs - including the stencil span
%                                        - is computed here.
%     tspan  double [1 x 2]  Offsets in seconds from the epoch.
%     opts   gjToolbox.Options [1 x 1]  The validated option set.
%
%   OUTPUTS
%     plan  gjToolbox.Plan [1 x 1]      The decisions.
%     dyn   gjToolbox.Dynamics [1 x 1]  The PREPARED dynamics. Returned
%                                       because prepare() returns a copy and
%                                       the caller must use that copy, not
%                                       the one it passed in.
%
%   ERRORS
%     Every identifier of its two stages, corePlanGrid and corePlanLayout:
%     gjToolbox:grid:incommensurate     The span is not a whole number of
%                                       steps. Raised here, before any force
%                                       evaluation - v1.8 silently truncated
%                                       the arc and then threw from the
%                                       dense-output routine after the whole
%                                       integration had been paid for.
%     gjToolbox:grid:step               The step is zero or not finite.
%     gjToolbox:plan:sourceNotPrepared  Stage 2 was called with an
%                                       unprepared source. That single check
%                                       makes the lifecycle unskippable
%                                       rather than merely documented.
%     gjToolbox:plan:breakpointOffNode  A prepared source returned a
%                                       breakpoint that is not on a node.
%                                       It was shown the grid, so this is a
%                                       defect in the source rather than
%                                       something to snap.
%     gjToolbox:plan:breakpointKind     A source's BreakpointKinds do not
%                                       describe its Breakpoints.
%     gjToolbox:plan:native             The dynamics is bound natively and
%                                       the run asks for something the C
%                                       arc cannot honour.
%     gjToolbox:plan:gradient           Variational is not "none" and the
%                                       dynamics has no gradient.
%     gjToolbox:plan:outputTimes        An output time lies outside the span,
%                                       or is not finite.
%     gjToolbox:plan:windowEdge         A carried sensitivity's window edge
%                                       is at or before the startup's last
%                                       node, or inside a restart's stencil.
%     gjToolbox:plan:restartSpacing     A restart's stencil does not fit
%                                       before the next boundary or the
%                                       arc's last node (decision D-281).
%     gjToolbox:plan:restartInStartup   A declared restart lies inside the
%                                       startup's reach (decision D-299).
%     gjToolbox:plan:outputSelection    An OutputSelection index vector
%                                       names a node beyond the arc's last.
%     gjToolbox:plan:budget             The predicted force-evaluation count
%                                       exceeds opts.MaxForceEvals. The
%                                       message carries the breakdown by
%                                       phase, because the useful question
%                                       after a budget blow-up is always
%                                       which phase ate it.
%
%   ALGORITHM
%     Stage 1 builds the grid and the context. StencilSpan is computed here
%     and not guessed by the model: it depends on the startup mode and the
%     order, which the model does not know. A centred startup evaluates at
%     t0 - (order/2)h, BEFORE the arc begins - exactly where accelerometer
%     and attitude data do not exist in real processing - so handing the
%     model that span lets it fail at preparation time with a message
%     pointing at Startup = "onesided", instead of returning NaN on the
%     first step.
%
%     Stage 2 merges breakpoints from three sources, keeps each one's
%     origin, chooses a reseed mode per boundary, lays out the columns and
%     the activation schedule, resolves the output policy and predicts the
%     budget.
%
%     THE COLUMN LAYOUT IS WHERE 288 DECLARED PARAMETERS BECOME ABOUT THREE
%     CARRIED ONES. A sensitivity column is zero before its bucket opens and
%     is transported by the state transition matrix after it closes, so only
%     the OPEN ones need carrying. The schedule records which, and when each
%     closes, so gjToolbox.Solution can reconstruct the rest.
%
%   EXAMPLE
%     opts = gjToolbox.Options(Order = 8, Step = 60);
%     dyn = gjToolbox.Dynamics(gjToolbox.referenceTwoBody());
%     [plan, dyn] = gjToolbox.internal.corePlan(dyn, [0 86400], opts);
%     plan.summary();
%
%   REFERENCES
%     Jaggi, A., Hugentobler, U. and Beutler, G. (2006). Pseudo-stochastic
%     orbit modeling techniques for low-Earth orbiters. J. Geod. 80, 47-60.
%
%   See also GJTOOLBOX.INTERNAL.COREPLANGRID, GJTOOLBOX.INTERNAL.COREPLANLAYOUT,
%   GJTOOLBOX.PLAN, GJTOOLBOX.PROPAGATE.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 19:30 UTC by Claude Opus 5 (Anthropic).

arguments
    dyn (1, 1) gjToolbox.Dynamics
    tspan (1, 2) double
    opts (1, 1) gjToolbox.Options
end

[grid, context] = gjToolbox.internal.corePlanGrid(tspan, opts, dyn.StateSize);
dyn = dyn.prepare(context);
plan = gjToolbox.internal.corePlanLayout(dyn, grid, opts);
end
