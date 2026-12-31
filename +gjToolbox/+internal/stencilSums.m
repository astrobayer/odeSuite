function [s, S] = stencilSums(A, R0, V0, C, offsets, idx0, h)
%STENCILSUMS The two running sums at every stencil node.
%   THE EXACT RELATIONS: the state at one node fixes both sums there; the
%   trapezoidal recurrences carry them to the others. Both are linear in (A, R0,
%   V0), which is why the correction of a table is summed like a table (decision
%   D-334).
%
%   SYNTAX
%     [s, S] = gjToolbox.internal.stencilSums(A, R0, V0, C, offsets, idx0, h)
%
%   INPUTS
%     A        double [n x m x M]  Accelerations at the stencil nodes, m/s^2.
%     R0       double [n x m]      Position at stencil node IDX0, m.
%     V0       double [n x m]      Velocity at stencil node IDX0, m/s.
%     C        struct [1 x 1]      Coefficient tables of gjToolbox.coeffTables.
%     offsets  double [1 x M]      The stencil's node numbers, contiguous.
%     idx0     double [1 x 1]      Which stencil node R0 and V0 belong to.
%     h        double [1 x 1]      The step, s.
%
%   OUTPUTS
%     s        double [n x m x M]  First sums, m/s^2: v = h (s + b.A).
%     S        double [n x m x M]  Second sums, m/s^2: r = h^2 (S + a.A).
%
%   ERRORS
%     gjToolbox:startup:size  The stencil is not contiguous.
%
%   ALGORITHM
%     s_0 = v_0/h - b(0).A,  S_0 = r_0/h^2 - a(0).A, then
%     s_(j+1) = s_j + (a_j + a_(j+1))/2,  S_(j+1) = S_j + s_j + a_j/2.
%
%   EXAMPLE
%     C = gjToolbox.coeffTables(8);
%     A = zeros(3, 1, C.M);                                   % a free particle
%     [s, S] = gjToolbox.internal.stencilSums(A, zeros(3, 1), ...
%         [1; 0; 0], C, 0:C.M - 1, 1, 60);
%
%   See also GJTOOLBOX.INTERNAL.CORESTARTUP, GJTOOLBOX.INTERNAL.CORERESEED,
%   GJTOOLBOX.INTERNAL.STENCILCONTRACT.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-12-31 02:00 UTC by Claude Opus 5.6 (Anthropic), moved out of
%   coreStartup unchanged.

[n, m, M] = size(A);
s = zeros(n, m, M);
S = zeros(n, m, M);
s(:, :, idx0) = V0 / h - gjToolbox.internal.stencilContract(A, C.bSummed(idx0, :));
S(:, :, idx0) = R0 / h ^ 2 - gjToolbox.internal.stencilContract(A, C.aSummed(idx0, :));

for j = (idx0 + 1):M
    s(:, :, j) = s(:, :, j - 1) + (A(:, :, j - 1) + A(:, :, j)) / 2;
    S(:, :, j) = S(:, :, j - 1) + s(:, :, j - 1) + A(:, :, j - 1) / 2;
end
for j = (idx0 - 1):-1:1
    s(:, :, j) = s(:, :, j + 1) - (A(:, :, j) + A(:, :, j + 1)) / 2;
    S(:, :, j) = S(:, :, j + 1) - s(:, :, j) - A(:, :, j) / 2;
end
% OFFSETS IS READ ONLY BY THE CHECK BELOW, and that is the point: the
% recurrences step from one stencil slot to the next, and the slots are
% contiguous by construction. Reading the node number in the recurrences
% instead would let a non-contiguous stencil pass silently.
assert(all(diff(offsets) == 1), ...
    'gjToolbox:startup:size', 'the stencil is not contiguous');
end
