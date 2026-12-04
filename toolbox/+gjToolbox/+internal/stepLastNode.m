function lastNode = stepLastNode(lastNode, node, nodeCount)
%STEPLASTNODE Resolve and check the node a stepper call stops at.
%   The one copy of the check both steppers make before they move:
%   gjToolbox.internal.coreStep and gjToolbox.internal.coreStepNative call
%   it with their LastNode option, so a node either of them accepts the
%   other accepts too (decision D-323). It returns the node; it does no
%   arithmetic on any state.
%
%   SYNTAX
%     lastNode = gjToolbox.internal.stepLastNode(lastNode, node, nodeCount)
%
%   INPUTS
%     lastNode   double [] or [1 x 1]  The requested stop node; empty means
%                                      the grid's last node.
%     node       double [1 x 1]        The node the stepper is at,
%                                      state.Node.
%     nodeCount  double [1 x 1]        The grid's last node index, grid.N.
%
%   OUTPUTS
%     lastNode   double [1 x 1]        The node to stop at, 0 to nodeCount.
%
%   ERRORS
%     gjToolbox:step:node  LASTNODE is behind NODE, beyond NODECOUNT, or not
%                          a whole node. A backward arc is a grid with a
%                          negative step, never a decreasing node index.
%
%   ALGORITHM
%     Empty becomes nodeCount. Then two refusals, in this order: a node
%     behind the current one, and anything that is not a whole node of the
%     grid (decision D-285; for the C arc, which is handed a step COUNT,
%     also decision D-301).
%
%   EXAMPLE
%     last = gjToolbox.internal.stepLastNode([], 0, 1440)      % 1440
%     last = gjToolbox.internal.stepLastNode(100, 0, 1440)     % 100
%
%   REFERENCES
%     (none) This function implements no published algorithm.
%
%   See also GJTOOLBOX.INTERNAL.CORESTEP, GJTOOLBOX.INTERNAL.CORESTEPNATIVE,
%   GJTOOLBOX.INTERNAL.STEPREPORT.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-12-04 14:00 UTC by Claude Opus 5.5 (Anthropic).

if isempty(lastNode)
    lastNode = nodeCount;
end
if lastNode < node
    error('gjToolbox:step:node', ...
        ['The stepper is at node %d and was asked to stop at node %d. A ' ...
         'backward arc is a grid with a NEGATIVE STEP, not a decreasing ' ...
         'node index.'], node, lastNode);
end
% THE GRID'S OWN NODES, AND WHOLE ONES. Node 1000 of a 100-step grid was
% stepped to, silently past the span the grid describes (decision D-285),
% and the C arc, handed a step COUNT, truncated a fractional one (D-301).
if ~(isscalar(lastNode) && lastNode == fix(lastNode) && lastNode <= nodeCount)
    error('gjToolbox:step:node', ...
        ['LastNode must be a whole node of the grid, 0 to %d; got %s. ' ...
         'The stepper does not integrate past the span it was given.'], ...
        nodeCount, gjToolbox.valueSummary(lastNode));
end
end
