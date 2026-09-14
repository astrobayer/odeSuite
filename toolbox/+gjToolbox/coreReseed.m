function [state, out] = coreReseed(state, gridNew, dyn, C, mode, options)
%CORERESEED Restart the difference table at a boundary without a full startup.
%   Replaces v1.8's full startup at every segment (about 400 uncounted force
%   evaluations per boundary, and foreign error injected by a different
%   integrator). Three modes, CHOSEN BY THE DRIVER from the planner's
%   breakpoint metadata (handover L4.7, L5); this function never guesses.
%
%   MODES
%     "interpolate"  A STEP-SIZE CHANGE with a continuous force model. The
%                    new stencil (M nodes ending at the current node, at
%                    the new step) is read off the OLD solution's own
%                    interpolant, the accelerations are evaluated there
%                    and the sums are seeded (gjToolbox.coreStartup
%                    "seeded"). Cost: exactly M = order + 1 force
%                    evaluations. Accuracy: that of the interpolant, the
%                    same order as the integration. Coarsening needs the
%                    stored history (option History), because the new
%                    stencil reaches further back than one window.
%     "restart"      A GENUINE DISCONTINUITY (manoeuvre, accelerometer gap,
%                    empirical-acceleration bucket boundary, Encke
%                    rectification): the old accelerations are on the wrong
%                    side of it and must not enter the new table. A
%                    one-sided startup from the boundary state forward. The
%                    workhorse of reduced-dynamic POD (decision Q3): ~100-250
%                    per day-long arc.
%     "carry"        Same step across a segment label: nothing changes but
%                    the grid, no work at all.
%
%   VARIATIONAL COLUMNS restart with the table too: Phi does NOT reset to
%   the identity (it is continuous across a force discontinuity), the
%   difference table backing it does. All columns are carried through the
%   boundary state unchanged; the driver stores closed-bucket sensitivities
%   and the boundary Phi BEFORE calling this function (L3.3 hand-off).
%
%   SYNTAX
%     [state, out] = gjToolbox.coreReseed(state, gridNew, dyn, C, mode)
%     [state, out] = gjToolbox.coreReseed(..., History = hist, Startup = opts)
%
%   INPUTS
%     state    struct  [1 x 1]  The kernel state at the boundary node (the
%                               newest node of the old table).
%     gridNew  gjToolbox.Grid [1 x 1]  The grid to continue on; its Step is
%                               the new h, and the boundary must be one of
%                               its nodes (StartNode below).
%     dyn      gjToolbox.Dynamics [1 x 1]  Prepared.
%     C        struct  [1 x 1]  gjToolbox.coeffTables(order) - the SAME
%                               order (a change of order is a new run).
%     mode     string  [1 x 1]  "interpolate" | "restart" | "carry".
%
%   OPTIONS
%     StartNode  double  [1 x 1]  Grid index of the boundary on gridNew.
%                                 Default state.node (the same index).
%     History    struct  [1 x 1]  For "interpolate": .nodes .R .V .A .h as
%                                 gjToolbox.coreInterpolant's history form;
%                                 needed when |hNew| > |hOld|. Default []:
%                                 the state's own window (refinement only).
%     Startup    struct  [1 x 1]  Extra options for the "restart" startup
%                                 (MaxIter, Tol, Guess). Default struct().
%
%   OUTPUTS
%     state  struct  [1 x 1]  The new kernel state; for "interpolate" and
%                             "restart" its newest node is StartNode +
%                             (order for restart, 0 for interpolate), see
%                             out.node; for "carry" it is the old state
%                             with .h re-read from gridNew.
%     out    struct  [1 x 1]  .mode, .evals (force evaluations spent, phase
%                             startup), .node (the newest node), .sums
%                             ("recomputed" or "preserved": the compensated
%                             sums are preserved only by "carry"; every
%                             other mode recomputes them from the new
%                             stencil, because a sum defined against one
%                             step or one table is not valid against
%                             another), .stencil (the nodes seeded).
%
%   ERRORS
%     gjToolbox:reseed:modeRequired   mode is not one of the three.
%     gjToolbox:reseed:order          C.order differs from state.order.
%     gjToolbox:reseed:coarsening     "interpolate" to a larger step
%                                     without a History.
%     gjToolbox:reseed:carry          "carry" with a different step.
%
%   ALGORITHM
%     interpolate: new stencil nodes k_j = StartNode - j, j = order..0, at
%     offsets t_boundary - j hNew; expressed in the old grid's fractional
%     index and served by gjToolbox.coreInterpolant (state form when the
%     span lies within the old window, history form otherwise); then
%     coreStartup "seeded" with those states, which evaluates the M
%     accelerations and seeds the sums. restart: coreStartup "onesided"
%     from (state.r, state.v) at StartNode on gridNew. carry: copy.
%
%   EXAMPLE
%     % continue at half the step, refined from the old window
%     g2 = gjToolbox.Grid(g.Epoch, g.Step / 2, 2 * g.N);
%     [state, out] = gjToolbox.coreReseed(state, g2, dyn, C, "interpolate", ...
%         StartNode = 2 * state.node);
%     out.evals            % order + 1
%
%   See also GJTOOLBOX.CORESTARTUP, GJTOOLBOX.COREINTERPOLANT, GJTOOLBOX.CORESTEP.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 17:30 UTC by Claude Fable 5.1 (Anthropic).

arguments
    state (1, 1) struct
    gridNew (1, 1) gjToolbox.Grid
    dyn (1, 1) gjToolbox.Dynamics
    C (1, 1) struct
    mode (1, 1) string
    options.StartNode double = []
    options.History = []
    options.Startup (1, 1) struct = struct()
end

if ~any(mode == ["interpolate", "restart", "carry"])
    error('gjToolbox:reseed:modeRequired', ...
        ['The reseed mode must be "interpolate", "restart" or "carry", chosen by ' ...
         'the driver from the breakpoint metadata; got "%s".'], mode);
end
if C.order ~= state.order
    error('gjToolbox:reseed:order', ...
        'The tables are for order %d; the state is order %d.', C.order, state.order);
end
hOld = state.h;
hNew = gridNew.Step;
k0 = options.StartNode;
if isempty(k0)
    k0 = state.node;
end
M = state.M;
order = state.order;
n = state.n; m = state.m;

switch mode
    case "carry"
        if hNew ~= hOld
            error('gjToolbox:reseed:carry', ...
                '"carry" needs the same step; the grid changes %g to %g s.', hOld, ...
                    hNew);
        end
        state.node = k0;
        out = struct('mode', mode, 'evals', 0, 'node', k0, 'sums', "preserved", ...
            'stencil', k0 - (order:-1:0));

    case "restart"
        su = options.Startup;
        su.Mode = "onesided";
        su.StartNode = k0;
        [state, so] = gjToolbox.coreStartup(dyn, gridNew, state.r, state.v, C, su);
        out = struct('mode', mode, 'evals', so.evals, 'node', state.node, ...
            'sums', "recomputed", 'stencil', state.stencil.nodes);

    otherwise                                       % "interpolate"
        % new stencil: nodes k0 - order .. k0 on gridNew, at old-grid
        % fractional indices node - j * hNew/hOld
        j = order:-1:0;
        kOld = state.node - j * (hNew / hOld);      % fractional old index
        if abs(hNew) > abs(hOld) && isempty(options.History)
            error('gjToolbox:reseed:coarsening', ...
                ['"interpolate" to a larger step (%g -> %g s) reaches beyond the ' ...
                 'window; pass the stored history (History option).'], hOld, hNew);
        end
        R = zeros(n, m, M); V = zeros(n, m, M);
        if isempty(options.History)
            % state form: sigma relative to the last old step [node-1, node]
            sig = kOld - (state.node - 1);
            [Rq, Vq] = gjToolbox.coreInterpolant(state, C, sig, ...
                Extrapolation = order + 1);
        else
            kInt = floor(kOld); frac = kOld - kInt;
            [Rq, Vq] = gjToolbox.coreInterpolant(options.History, C, kInt, frac);
        end
        R(:, :, :) = Rq; V(:, :, :) = Vq;
        R(:, :, M) = state.r; V(:, :, M) = state.v;     % the boundary itself, exact
        su = struct('Mode', "seeded", 'Seed', struct('R', R, 'V', V), ...
            'StartNode', k0 - order);
        [state, so] = gjToolbox.coreStartup(dyn, gridNew, R(:, :, 1), V(:, :, 1), ...
            C, su);
        out = struct('mode', mode, 'evals', so.evals, 'node', state.node, ...
            'sums', "recomputed", 'stencil', state.stencil.nodes);
end
end
