function out = stencilContract(A, row)
%STENCILCONTRACT sum_j row(j) * A(:,:,j), as one matrix-vector product.
%   THE TRAJECTORY'S ROWS ARE CONTRACTED ON THEIR OWN when other columns ride
%   with it, by the same n-row product a single-column run makes, so that
%   the BLAS kernel chosen for n*m rows cannot round column 1 differently
%   (decision D-326, as coreStep's iContractWindow). At m = 1 this is the
%   one product it always was.
%
%   SYNTAX
%     out = gjToolbox.internal.stencilContract(A, row)
%
%   INPUTS
%     A    double [n x m x M]  One n-by-m page per stencil node.
%     row  double [1 x M]      One row of a coefficient table.
%
%   OUTPUTS
%     out  double [n x m]      The weighted sum of the pages.
%
%   ERRORS
%     (none) MATLAB's own size rules apply.
%
%   ALGORITHM
%     One matrix-vector product over reshape(A, n*m, M).
%
%   EXAMPLE
%     out = gjToolbox.internal.stencilContract(ones(3, 2, 4), [1 2 3 4]) % 10
%
%   See also GJTOOLBOX.INTERNAL.STENCILSUMS.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-12-31 02:00 UTC by Claude Opus 5.6 (Anthropic), moved out of
%   coreStartup unchanged.

[n, m, M] = size(A);
Aw = reshape(A, n * m, M);
out = Aw * row(:);
if m > 1
    out(1:n) = Aw(1:n, :) * row(:);
end
out = reshape(out, n, m);
end
