function [R, V, A] = coreInterpolant(state, C, sigma, opt)
%COREINTERPOLANT Dense output from the integrator's OWN polynomial.
%   Design decision D-08, and the fix for two defects at once.
%
%   WHAT v1.8 DID, AND WHAT IT COST. It fitted a separate 16-point
%   barycentric Lagrange polynomial through the stored r, v and a histories
%   INDEPENDENTLY. Three consequences: the interpolated velocity was not the
%   derivative of the interpolated position, so any observable built from
%   both - range-rate, KBR - was inconsistent; the Hermite information
%   already in hand was thrown away; and at the first and last intervals the
%   window was clipped one-sided, where its Lebesgue constant reaches 374
%   against 1.72 in the interior, a 200x accuracy loss exactly at the arc
%   boundaries where precise orbit determination stitches arcs together.
%
%   WHAT THIS DOES INSTEAD. Within the window, P(u) is the polynomial
%   through the last order+1 accelerations, and
%       v(j+s) = v(j) + h   int_j^(j+s) P
%       r(j+s) = r(j) + h s v(j) + h^2 int int P
%   so v is EXACTLY dr/dt by construction rather than by agreement. With
%   P = sum_k a_k L_k over the Lagrange basis L_k of the window, both
%   integrals are weighted sums of the window's accelerations:
%       int_j^(j+s) L_k        = s   int_0^1 L_k(j + s t) dt
%       int_j^(j+s) (j+s-u) L_k = s^2 int_0^1 (1-t) L_k(j + s t) dt
%   and the integrands are polynomials of degree at most M, which
%   ceil((M+1)/2)-point Gauss-Legendre quadrature integrates EXACTLY. So
%   an evaluation is the basis at a few points and one contraction.
%
%   NOT THE MONOMIAL TABLES, AND THAT IS THE ROUNDOFF (decision D-264).
%   gjToolbox.coeffTables carries both integrals as polynomials in the raw
%   stencil index, and this function evaluated them by Horner and
%   differenced two evaluations to move the base. In powers of up to x^16
%   that cancels: on polynomials the method is exact for, it lost up to 656
%   eps in r and 1540 eps in v at orders 11 to 14. The basis in product
%   form is accurate to a few ulps anywhere in the window and the Gauss
%   weights are positive, so the same probe now measures at most 2.5 eps in
%   r and 3.9 eps in v at every order from 2 to 14. The tables remain the
%   exact-rational record the quadrature reproduces (tInterpolant).
%
%   MEASURED, on the Python mirror, order 8, h = 60 s, two-body:
%     node reproduction at s = 0 is EXACT, to the bit, with no snapping;
%     accuracy against Kepler truth is 6.7e-13 relative in the window's
%     central interval and 8.7e-13 in its last - a ratio of 1.29 between
%     two POSITIONS OF ONE WINDOW, against v1.8's 200;
%     the same arc at epoch 0 and epoch 7.5e8 s gives BIT-IDENTICAL
%     interpolated values, which is the direct regression for defect F-01.
%
%   P-15 AT THE ARC'S ENDS IS THE CALLER'S BASE, NOT THIS FUNCTION'S WINDOW.
%   In an arc's first M - 1 intervals no window can end at the node after
%   the query; integrating from the window's end anyway measured 5.8x the
%   interior error at order 4, 12x at order 8 and 20x at order 12.
%   gjToolbox.Solution.interpolateRows therefore passes Base = the node
%   after the query, whose stored state it hands in, and the first interval
%   measures 0.72, 0.65 and 0.56 of the interior, the last 1.00 to 1.05 (decision
%   D-263; oscillator, exact node data, h = 60, 60 and 180 s).
%
%   SYNTAX
%     [R, V, A] = gjToolbox.internal.coreInterpolant(state, C, sigma)
%     [R, V, A] = gjToolbox.internal.coreInterpolant(state, C, sigma, Base = j)
%
%   INPUTS
%     state  struct [1 x 1]  A kernel state from gjToolbox.internal.coreStartup or
%                            gjToolbox.internal.coreStep.
%     C      struct [1 x 1]  Coefficient tables from gjToolbox.coeffTables.
%     sigma  double [1 x K]  Query offsets in STEPS from the base node.
%                            Negative reaches back into the window; 0 is
%                            the base node itself.
%     Base   double [1 x 1]  Stencil index of the node whose r and v are in
%                            the state. Default C.nodes(end), the newest.
%
%   OUTPUTS
%     R  double [n x m x K]  Position at each query, m.
%     V  double [n x m x K]  Velocity, m/s. Computed only if requested.
%     A  double [n x m x K]  Acceleration, m/s^2. Likewise.
%
%   ERRORS
%     gjToolbox:interpolant:range  A query lies more than one step outside
%                                  the window. Extrapolation up to one step
%                                  is allowed for event refinement; beyond
%                                  that the polynomial is being used where
%                                  it says nothing.
%
%   WARNINGS
%     gjToolbox:interpolant:extrapolating  A query lies outside the window
%                                          but within the one step that is
%                                          allowed.
%
%   ALGORITHM
%     Queries are evaluated together: the basis is evaluated at every
%     query's Gauss points at once, and the two weighted sums are
%     contracted against the whole window once per output, so K queries
%     cost one contraction and not K. The quadrature and the contraction
%     are summed in a fixed order rather than handed to BLAS, whose kernel
%     and summation order depend on K and on the CPU, so a batched call
%     equals K single calls bitwise on every machine (decision D-244).
%
%     NO TOLERANCE IS SCALED BY ABSOLUTE TIME ANYWHERE IN THIS FUNCTION.
%     The range check is in STEPS, which is dimensionless. That is defect
%     F-01: v1.8 scaled a snapping tolerance by abs(t0) and, at a real
%     epoch, silently moved any query within 75 ms of a node onto that
%     node - up to 375 m.
%
%   EXAMPLE
%     C = gjToolbox.coeffTables(8);
%     g = gjToolbox.Grid.fromSeconds(60, 100);
%     dyn = gjToolbox.Dynamics(gjToolbox.referenceTwoBody());
%     dyn = dyn.prepare(struct());
%     s0 = gjToolbox.internal.coreStartup(dyn, g, [6878e3; 0; 0], ...
%         [0; 7613; 0], C);
%     state = gjToolbox.internal.coreStep(dyn, g, s0, C, LastNode = 20);
%     [R, V] = gjToolbox.internal.coreInterpolant(state, C, -0.5); % mid-step
%     [R, V] = gjToolbox.internal.coreInterpolant(state, C, [0 -0.25 -0.5 -1]);
%     size(R)                                                  % [3 1 4]
%
%   REFERENCES
%     Hairer, E., Norsett, S. P. and Wanner, G. (1993). Solving Ordinary
%     Differential Equations I, 2nd ed., III.6, for dense output of
%     multistep methods.
%
%   See also GJTOOLBOX.INTERNAL.CORESTEP, GJTOOLBOX.COEFFTABLES,
%   GJTOOLBOX.INTERNAL.COREEVENTS.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 17:20 UTC by Claude Opus 5 (Anthropic).

arguments
    state (1, 1) struct
    C (1, 1) struct
    sigma (1, :) double
    opt.Base double = []
end

j = opt.Base;
if isempty(j)
    j = C.nodes(end);
end

x = j + sigma;
lo = C.nodes(1);
hi = C.nodes(end);
% THE ROUNDOFF ALLOWANCE ON A STENCIL INDEX, in steps, used by both tests
% below: a query meant to sit on an edge is neither refused nor warned
% about for a rounding below it.
indexTol = 1e-12;
beyondOneStep = x < lo - 1 - indexTol | x > hi + 1 + indexTol;
if any(beyondOneStep)
    error('gjToolbox:interpolant:range', ...
        ['A query at stencil index %.6g lies more than one step outside ' ...
         'the window [%d, %d]. One step of extrapolation is allowed, for ' ...
         'event refinement; beyond that the polynomial is being read ' ...
         'where it says nothing.'], ...
        x(find(beyondOneStep, 1)), lo, hi);
end
outsideWindow = x < lo - indexTol | x > hi + indexTol;
if any(outsideWindow)
    warning('gjToolbox:interpolant:extrapolating', ...
        ['A query at stencil index %.6g is outside the window [%d, %d] ' ...
         'and is being extrapolated. That is supported for event ' ...
         'refinement and is worth knowing about anywhere else.'], ...
        x(find(outsideWindow, 1)), lo, hi);
end

n = state.n;
m = state.m;
M = state.M;
h = state.h;
K = numel(sigma);

% The window, oldest first, as (n*m)-by-M.
readOrder = mod(state.Slot + (0:M - 1), M) + 1;
W = state.Aw(:, readOrder);

% THE TWO INTEGRALS OF EVERY BASIS POLYNOMIAL, FROM THE BASE TO EACH QUERY,
% BY GAUSS-LEGENDRE QUADRATURE OF THE BASIS ITSELF (decision D-264):
%   dP_k = int_j^x L_k       = sigma   int_0^1 L_k(j + sigma t) dt
%   dQ_k = int_j^x (x-u) L_k = sigma^2 int_0^1 (1-t) L_k(j + sigma t) dt
% G = ceil((M+1)/2) points integrate the degree-M integrand exactly, and L_k
% in product form is accurate to a few ulps anywhere in the window, so the
% roundoff is that of the basis's own size and not of a monomial expansion.
% The tables' monomial form in the raw stencil index reached x^16 at order
% 14 and lost up to 656 eps in r and 1540 eps in v on exact polynomials.
[tg, wg] = iGaussLegendre(ceil((M + 1) / 2));
G = numel(tg);
sig = reshape(sigma, 1, K);
L = iLagrangeProducts(C.nodes, reshape(j + sig(:) .* tg, 1, K * G));
SP = zeros(M, K);
SQ = zeros(M, K);
for g = 1:G
    Lg = L(:, (g - 1) * K + (1:K));
    SP = SP + wg(g) * Lg;
    SQ = SQ + (wg(g) * (1 - tg(g))) * Lg;
end

rBase = state.R;
vBase = state.V;

% ONE CONTRACTION PER OUTPUT, not one per query, and NOT A MATRIX MULTIPLY.
dP = SP .* sig;                                   % M-by-K
dQ = SQ .* (sig .* sig);                          % M-by-K
Rflat = rBase(:) + h * sigma .* vBase(:) + h ^ 2 * iContract(W, dQ);
R = reshape(Rflat, n, m, K);

if nargout >= 2
    Vflat = vBase(:) + h * iContract(W, dP);
    V = reshape(Vflat, n, m, K);
end
if nargout >= 3
    L = iLagrangeRows(C.nodes, x);
    A = reshape(iContract(W, L), n, m, K);
end
end

% =========================================================================
function Y = iContract(W, X)
%ICONTRACT W * X, summed over the window in one fixed order for every K.
%   W * X would be a BLAS gemv for one query and a gemm for several, and
%   MKL picks the kernel - and with it the summation order - by CPU. On a
%   machine where the two kernels round differently a batched call stopped
%   equalling K single calls (tInterpolant/tManyQueriesAtOnce, measured
%   1 ulp on a second Windows host). Elementwise operations are correctly
%   rounded per element, so column k here depends on column k alone,
%   whatever K is. The loop runs over the window, a handful of nodes.
Y = zeros(size(W, 1), size(X, 2));
for i = 1:size(W, 2)
    Y = Y + W(:, i) .* X(i, :);
end
end

% =========================================================================
function L = iLagrangeProducts(nodes, x)
%ILAGRANGEPRODUCTS The Lagrange basis on NODES at every X, M-by-K, by products.
%   L_k(x) = prod_(i~=k) (x - x_i) / prod_(i~=k) (x_k - x_i), the numerator
%   as a prefix product times a suffix product so that no factor is divided
%   out again and a query ON a node needs no special case. Every operation
%   is elementwise in a fixed order, so column k depends on X(k) alone and a
%   batched call equals K single calls bitwise (decision D-244). The
%   denominators are products of small integers and exact.
M = numel(nodes);
K = numel(x);
D = reshape(x, 1, K) - reshape(nodes, M, 1);
pre = ones(M, K);
suf = ones(M, K);
for i = 2:M
    pre(i, :) = pre(i - 1, :) .* D(i - 1, :);
end
for i = M - 1:-1:1
    suf(i, :) = suf(i + 1, :) .* D(i + 1, :);
end
den = ones(M, 1);
for k = 1:M
    for i = [1:k - 1, k + 1:M]
        den(k) = den(k) * (nodes(k) - nodes(i));
    end
end
L = (pre .* suf) ./ den;
end

% =========================================================================
function [t, w] = iGaussLegendre(G)
%IGAUSSLEGENDRE G-point Gauss-Legendre nodes and weights on [0, 1], rows.
%   LITERALS, NOT eig. Golub-Welsch would compute them through LAPACK, whose
%   last bit is the CPU's, and the interpolant is bitwise across machines
%   (decision D-244). Each literal is the double nearest the value computed
%   to 80 digits by Newton's method on the Legendre recurrence, and checked
%   there to integrate t^d exactly for d <= 2G-1 (decision D-264).
switch G
    case 2
        t = [0.2113248654051871 0.7886751345948129];
        w = [0.5 0.5];
    case 3
        t = [0.11270166537925831 0.5 0.8872983346207417];
        w = [0.2777777777777778 0.4444444444444444 0.2777777777777778];
    case 4
        t = [0.06943184420297371 0.33000947820757187 ...
            0.6699905217924281 0.9305681557970263];
        w = [0.17392742256872692 0.32607257743127305 ...
            0.32607257743127305 0.17392742256872692];
    case 5
        t = [0.046910077030668004 0.23076534494715845 0.5 ...
            0.7692346550528415 0.953089922969332];
        w = [0.11846344252809454 0.23931433524968324 ...
            0.28444444444444444 0.23931433524968324 0.11846344252809454];
    case 6
        t = [0.03376524289842399 0.16939530676686773 ...
            0.38069040695840156 0.6193095930415985 ...
            0.8306046932331322 0.966234757101576];
        w = [0.08566224618958518 0.1803807865240693 ...
            0.23395696728634552 0.23395696728634552 ...
            0.1803807865240693 0.08566224618958518];
    case 7
        t = [0.025446043828620736 0.12923440720030277 ...
            0.2970774243113014 0.5 0.7029225756886985 ...
            0.8707655927996972 0.9745539561713793];
        w = [0.06474248308443485 0.13985269574463832 ...
            0.19091502525255946 0.2089795918367347 ...
            0.19091502525255946 0.13985269574463832 0.06474248308443485];
    otherwise
        t = [0.019855071751231884 0.10166676129318664 ...
            0.2372337950418355 0.4082826787521751 ...
            0.591717321247825 0.7627662049581645 ...
            0.8983332387068134 0.9801449282487681];
        w = [0.05061426814518813 0.11119051722668724 ...
            0.15685332293894363 0.181341891689181 ...
            0.181341891689181 0.15685332293894363 ...
            0.11119051722668724 0.05061426814518813];
end
% G = 8 IS THE CEILING: order 14, the highest gjToolbox.coeffTables builds,
% needs ceil((15 + 1) / 2) = 8 points.
end

% =========================================================================
function L = iLagrangeRows(nodes, x)
%ILAGRANGEROWS The Lagrange basis on NODES, at every X. M-by-K.
%   Used only for the acceleration output; the position and velocity
%   integrate the basis from iLagrangeProducts by quadrature (D-264).
M = numel(nodes);
K = numel(x);
L = ones(M, K);
xr = reshape(x, 1, K);
for k = 1:M
    for j = 1:M
        if j ~= k
            L(k, :) = L(k, :) .* (xr - nodes(j)) ./ (nodes(k) - nodes(j));
        end
    end
end
end
