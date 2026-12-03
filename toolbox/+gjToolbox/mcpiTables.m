function T = mcpiTables(N)
%MCPITABLES The Chebyshev-Picard operators for N+1 nodes, built not stored.
%   The constant matrices gjToolbox.altMcpi iterates with: the
%   Chebyshev-Gauss-Lobatto nodes of [-1, 1], the transform from nodal values
%   to Chebyshev coefficients, and the operator P that takes the nodal values
%   of a function to the nodal values of its integral from -1.
%
%   WHY THIS IS BUILT AND NOT SHIPPED, unlike gjToolbox.coeffData and
%   gjToolbox.irkData. Design rule R2 ships those as constants because v1.8
%   solved the monomial system on every call at condition numbers reaching
%   2.2e12, and a run-time solve of an ill-conditioned system is what the
%   rule exists to stop. NOTHING IS SOLVED HERE. P is the product of three
%   closed forms - a cosine table, the bidiagonal Chebyshev integration
%   recurrence, and the discrete transform whose inverse the CGL points give
%   in closed form - so there is no system, no inverse and no conditioning to
%   lose. P ITSELF IS SINGULAR, by construction: its first row is the
%   integral from -1 to -1, zero to roundoff (5.8e-19 at N = 96), so cond(P)
%   reads 2e17 to 7e18 and says nothing. The number that does is the
%   condition of P(2:end, 2:end), the map from the values after the first
%   node to the integral at those nodes: 7.2e1 at N = 8, 9.2e3 at N = 96 and
%   1.6e4 at N = 128 (decision D-277), eight orders better than the thing
%   R2 was written about; and P integrates every monomial of degree below N
%   to 3e-16 (decision D-204).
%
%   SYNTAX
%     T = gjToolbox.mcpiTables(N)
%
%   INPUTS
%     N  double  [1 x 1]  Chebyshev degree, an integer in [8, 128]. The
%                         segment carries N+1 nodes and the expansion is
%                         exact for polynomial motion of degree N.
%
%   OUTPUTS
%     T  struct  [1 x 1]  Fields:
%       .N       double  [1 x 1]        the degree
%       .nodes   double  [(N+1) x 1]    the CGL nodes of [-1, 1], ASCENDING,
%                                       so nodes(1) = -1 and nodes(end) = 1
%       .P       double  [(N+1)x(N+1)]  nodal values -> nodal values of the
%                                       integral from -1
%       .Ca      double  [(N+1)x(N+1)]  nodal values -> Chebyshev
%                                       coefficients, for the dense output
%       .Source  string  [1 x 1]        "gjToolbox.mcpiTables, closed form"
%
%   ERRORS
%     gjToolbox:mcpiTables:degree  N is not an integer in [8, 128]. Below 8
%                                  the expansion cannot resolve an orbit
%                                  segment; above 128 the node spacing at
%                                  the ends falls below what the time
%                                  argument resolves.
%
%   ACCURACY
%     P IS EXACT ON POLYNOMIALS TO ROUNDOFF, which is the only accuracy
%     statement it can carry: it integrates the interpolant, so on a
%     polynomial of degree below N it is the exact integral. Measured worst
%     residual over every monomial of degree 0 .. N-1: 4.4e-16 at N = 8,
%     3.9e-16 at N = 32, 6.7e-16 at N = 96.
%
%   ALGORITHM
%     The nodes are tau_j = -cos(j pi / N), ascending.
%
%     Ca is the discrete Chebyshev transform on those points,
%       Ca(i,j) = (2 / N) w_i w_j T_i(tau_j),   w = 1/2 at both ends, 1 else,
%     which is an inverse in closed form rather than a solve - that is the
%     property of the Lobatto points this method is built on.
%
%     S integrates a Chebyshev series from -1,
%       int T_0 = T_1,  int T_1 = (T_2 + T_0)/4,
%       int T_n = T_(n+1) / (2(n+1)) - T_(n-1) / (2(n-1)),   n >= 2,
%     and its constant term is then set so the result vanishes at tau = -1,
%     which is what makes P an integral FROM -1 rather than an
%     antiderivative.
%
%     P = Tx S Ca, with Tx(j,i) = T_i(tau_j).
%
%   EXAMPLE
%     T = gjToolbox.mcpiTables(16);
%     f = T.nodes .^ 3;                       % integrate tau^3 from -1
%     max(abs(T.P * f - (T.nodes .^ 4 - 1) / 4))
%
%   LIMITATIONS
%     The operators are for ONE segment mapped to [-1, 1]. The chain rule
%     factor T/2 belongs to the caller, because only the caller knows the
%     segment length.
%
%   REFERENCES
%     Bai, X. and Junkins, J. L. (2011). Modified Chebyshev-Picard iteration
%     methods for orbit propagation. J. Astronaut. Sci. 58(4), 583-613.
%     Clenshaw, C. W. and Curtis, A. R. (1960). A method for numerical
%     integration on an automatic computer. Numer. Math. 2, 197-205, for the
%     transform the Lobatto points admit.
%
%   See also GJTOOLBOX.ALTMCPI, GJTOOLBOX.IRKTABLES, GJTOOLBOX.COEFFTABLES.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-16 05:40 UTC by Claude (Anthropic).

arguments
    N (1, 1) double
end

if ~(isfinite(N) && N == fix(N) && N >= 8 && N <= 128)
    error('gjToolbox:mcpiTables:degree', ...
        ['N must be an integer in [8, 128]; got %s. Below 8 the expansion ' ...
         'cannot resolve an orbit segment, and above 128 the node spacing ' ...
         'at the ends falls below what the time argument resolves.'], ...
        gjToolbox.valueSummary(N));
end

k = (0:N).';
nodes = -cos(pi * k / N);
% THE END NODES ARE SET EXACTLY. cos(pi) is -1 to the last bit but cos of a
% rounded pi*k/N is not exactly +-1 for every N, and the caller's segment
% boundaries have to BE the boundaries.
nodes(1) = -1;
nodes(end) = 1;

% Tx(j,i) = T_i(tau_j), by the cosine form rather than the recurrence: the
% recurrence loses digits at the ends and this costs one acos.
theta = acos(min(max(nodes, -1), 1));
Tx = cos(theta * k.');

w = ones(N + 1, 1);
w(1) = 0.5;
w(end) = 0.5;
Ca = (2 / N) * (w .* Tx.' .* w.');

% S: integrate a Chebyshev series from -1, then fix the constant.
S = zeros(N + 2, N + 1);
S(2, 1) = 1;
S(3, 2) = 0.25;
S(1, 2) = 0.25;
for n = 2:N
    S(n + 2, n + 1) = 1 / (2 * (n + 1));
    S(n, n + 1) = S(n, n + 1) - 1 / (2 * (n - 1));
end
S = S(1:N + 1, :);
% T_i(-1) = (-1)^i, so this is the value of the integrated series at -1.
atMinusOne = (-1) .^ k.';
S(1, :) = S(1, :) - atMinusOne * S;

T = struct('N', N, 'nodes', nodes, 'P', Tx * S * Ca, 'Ca', Ca, ...
    'Source', "gjToolbox.mcpiTables, closed form");
end
