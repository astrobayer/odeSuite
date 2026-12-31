% Gauss-Jackson Toolbox - internal kernels
%
% The kernels gjToolbox.propagate and the alternative integrators are built
% from. CALLABLE AND TESTED, WITHOUT A COMPATIBILITY PROMISE: a name, a
% signature or a field here may change in any release, and only the public
% namespace ("help gjToolbox") is the interface (decision D-257). They live
% here and not in private/ because the test suite calls them directly, and
% a private/ folder is reachable only from its parent folder.
%
% What a caller outside this toolbox needs from them has a public form:
%   the plan of a run before it is paid for   gjToolbox.Plan.preview
%   the context prepare() receives            gjToolbox.Plan.context
%   whether the native stepper is there       gjToolbox.nativeStepper
%
% IT IS CHECKED, NOT MAINTAINED BY HAND. tContents asserts that every
% function in this folder appears here exactly once with its own H1 line.
%
% Kernels
%   coreEvents       Locate events on the integrator's OWN interpolant.
%   coreInterpolant  Dense output from the integrator's OWN polynomial.
%   coreLte          Local truncation error by the Milne device. Estimate, never adapt.
%   corePlan         Decide everything that must be settled before the first force call.
%   corePlanGrid     Stage 1 of planning: the grid, and the context prepare() gets.
%   corePlanLayout   Stage 2 of planning: columns, breakpoints, output, budget.
%   coreReseed       Restart the difference table at a boundary, cheaply and correctly.
%   coreSmoothness   Watch the highest difference for an undeclared discontinuity.
%   coreStartup      Seed the difference table and the running sums, self-consistently.
%   coreStep         The summed Gauss-Jackson stepping loop. THE HOT PATH.
%   coreStepNative   The summed Gauss-Jackson stepping loop, taken in C.
%
% Helpers
%   earthConstants   Earth's gravity constants, the one copy every default reads.
%   logbook          Show a message on screen and write it to a file: the one way a
%   optionsEntry     The one entry line of every function that takes options.
%   stencilContract  sum_j row(j) * A(:,:,j), as one matrix-vector product.
%   stencilSums      The two running sums at every stencil node.
%   stepLastNode     Resolve and check the node a stepper call stops at.
%   stepReport       Assemble a stepper call's output struct and warn on weak
%   ternary          Choose between two values by a logical scalar, for message text.
%
% See also GJTOOLBOX.PROPAGATE, GJTOOLBOX.PLAN.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-12-02 09:00 UTC by Claude (Anthropic).
