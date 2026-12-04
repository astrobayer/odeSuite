function mustBeStateMatrix(Y)
%MUSTBESTATEMATRIX Validate the n-by-m integrated state matrix.
%   Design rule R4: the integrated quantity is an n-by-m matrix Y whose first
%   column is the trajectory and whose further columns are state-transition
%   matrix columns, parameter sensitivities or ensemble members. The kernel is
%   column-agnostic, so the only structural requirement is 2-D, nonempty, real
%   and finite. No relation between n and m is imposed here.
%
%   WHO IT IS FOR. No toolbox entry point calls it; the kernels receive
%   states the planner built. It is offered for callers and force-model
%   authors who take an n-by-m state in their own arguments blocks.
%
%   SYNTAX
%     gjToolbox.mustBeStateMatrix(Y)
%     arguments, Y double {gjToolbox.mustBeStateMatrix}, end
%
%   INPUTS
%     Y   double  [n x m]    Integrated state, n >= 1 rows, m >= 1 columns,
%                            SI units (m, m/s or their sensitivities).
%
%   OUTPUTS
%     (none) Returns silently if Y is valid, throws otherwise.
%
%   ERRORS
%     gjToolbox:validator:stateMatrix   Y is not a real, finite, nonempty 2-D
%                                numeric matrix.
%
%   ALGORITHM
%     ISMATRIX rejects N-D arrays: an n-by-m-by-N history must be sliced by
%     the caller before it reaches a kernel.
%
%   EXAMPLE
%     gjToolbox.mustBeStateMatrix(zeros(6, 7));   % state + 6 STM columns
%
%   See also GJTOOLBOX.MUSTBESTATEVECTOR.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-07-31 21:05 UTC by Claude Opus 5 (Anthropic).

if ~(isnumeric(Y) && isreal(Y) && ismatrix(Y) && ~isempty(Y) && allfinite(Y))
    error('gjToolbox:validator:stateMatrix', ...
        ['Integrated state must be a real, finite, nonempty n-by-m numeric ' ...
         'matrix (n >= 1, m >= 1); got %s.'], gjToolbox.valueSummary(Y));
end
end
