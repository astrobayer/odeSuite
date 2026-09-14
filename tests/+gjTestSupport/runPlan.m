function [state, log] = runPlan(dyn, plan, r0, v0)
%RUNPLAN Test double: execute a gjToolbox.Plan with the L4 kernels.
%   The minimal driver the L5 tests need before gjToolbox.propagate (L6)
%   exists: stretch by stretch, the first started as the plan says, every
%   later one entered through gjToolbox.coreReseed with the boundary's mode,
%   stepping to the stretch's last node. Stores every node (the history a
%   coarsening reseed needs) and returns the final kernel state and a log
%   of the reseeds. No events, no variational columns, no output policy.
%
%   [state, log] = gjTestSupport.runPlan(dyn, plan, r0, v0)
%     log.reseeds  table Offset, Mode, Evals
%
%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 19:30 UTC by Claude Fable 5.1 (Anthropic).

C = gjToolbox.coeffTables(plan.Order);
st = plan.Stretches;
Q = height(st);
modes = strings(0, 1); offs = zeros(0, 1); evals = zeros(0, 1);
state = [];
histNodes = zeros(1, 0); histR = zeros(3, 1, 0); histV = histR; histA = histR;
for q = 1:Q
    s = st.Segment(q);
    g = plan.Grids{s};
    if q == 1
        [state, ~] = gjToolbox.coreStartup(dyn, g, r0, v0, C, ...
            struct('Mode', st.StartMode(q), 'StartNode', st.FromNode(q)));
        stn = state.stencil;
        histNodes = stn.nodes; histR = stn.R; histV = stn.V; histA = stn.A;
    else
        b = plan.Breakpoints(q - 1, :);
        args = {};
        if b.HistoryNodes > 0
            keep = histNodes >= max(histNodes) - b.HistoryNodes;
            hist = struct('nodes', histNodes(keep), 'R', histR(:, :, keep), ...
                'V', histV(:, :, keep), 'A', histA(:, :, keep), 'h', state.h);
            % the history form is indexed in the OLD grid; the new grid's
            % node 0 is the old node the boundary sits on
            args = {'History', hist};
        end
        [state, out] = gjToolbox.coreReseed(state, g, dyn, C, b.ReseedMode, ...
            'StartNode', st.FromNode(q), args{:});
        modes(end + 1, 1) = b.ReseedMode;                                    %#ok<AGROW>
        offs(end + 1, 1) = b.Offset;                                         %#ok<AGROW>
        evals(end + 1, 1) = out.evals;                                       %#ok<AGROW>
        if b.ReseedMode ~= "carry"
            stn = state.stencil;
            histNodes = stn.nodes; histR = stn.R; histV = stn.V; histA = stn.A;
        else
            % same grid spacing, new grid: renumber the history to it
            shift = st.FromNode(q) - b.Node;
            histNodes = histNodes + shift;
        end
    end
    if state.node < st.ToNode(q)
        [state, out] = gjToolbox.coreStep(dyn, g, state, C, ...
            struct('StopNode', st.ToNode(q), 'CorrectorIters', ...
                   plan.Options.CorrectorIters, ...
                   'MaxCorrectorIters', plan.Options.MaxCorrectorIters, ...
                   'CorrectorTol', plan.Options.CorrectorTol));
        histNodes = [histNodes, out.nodes];                                  %#ok<AGROW>
        histR = cat(3, histR, out.R); histV = cat(3, histV, out.V);
        histA = cat(3, histA, out.A);
    end
end
log = struct('reseeds', table(offs, modes, evals, 'VariableNames', ...
    {'Offset', 'Mode', 'Evals'}));
end
