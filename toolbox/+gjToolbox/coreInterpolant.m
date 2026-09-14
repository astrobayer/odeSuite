function [R, V, A] = coreInterpolant(source, C, query, sigma, options)
%COREINTERPOLANT Dense output from the integrator's own interpolating polynomial.
%   Between the nodes the trajectory is given by the polynomial P through
%   the M accelerations of a window, integrated once for the velocity and
%   twice for the position from an anchor node j of that window (handover
%   L4.4, decision D-08):
%     v(u) = v_j + h   [F(u) - F(j)] . a
%     r(u) = r_j + h (u - j) v_j + h^2 [G(u) - G(j) - (u - j) F(j)] . a
%   with F_k(u) = int_0^u L_k, G_k(u) = int_0^u F_k the exact polynomials of
%   C.interp (local index u from the window's node 0, D-35), L_k the
%   Lagrange basis on the window nodes, and A(u) = P(u) = L(u) . a. The
%   result is CONSISTENT (v is exactly dr/dt and a exactly dv/dt), of the
%   same order as the integration, O(1) per query and needs no force
%   evaluation. Exact reproduction at the nodes needs no snapping: at u = j
%   the brackets vanish identically.
%
%   TWO FORMS
%     From a KERNEL STATE (gjToolbox.coreStartup / coreStep): the window is
%     the state's ring buffer, the anchor its newest node, and the query
%     is sigma in the LAST step, node (n-1) + sigma. Extrapolation up to
%     one step beyond either end of the window is allowed for event
%     refinement; further out is a warning, never an error.
%     From a HISTORY (the .nodes .R .V .A of coreStep's out, plus .h): the
%     query is TWO-PART, an integer node k and a fraction sigma, never an
%     absolute time (rule R3: a query at 7.5e8 s held in one double has a
%     resolution of 1.2e-7 s, 0.8 mm along track; the driver converts a
%     two-part time through gjToolbox.Grid.indexOf). Each interval [k, k+1]
%     is served by the window ending at k + top, i.e. centred on the
%     interval, where the Lebesgue constant of the M-node polynomial is
%     smallest; the first and last intervals of the history, where no such
%     window exists, use the nearest available one (the regression against
%     v1.8's defect F-02 is measured in tInterpolant).
%
%   SYNTAX
%     [R, V, A] = gjToolbox.coreInterpolant(state, C, sigma)
%     [R, V, A] = gjToolbox.coreInterpolant(hist, C, k, sigma)
%     [R, V, A] = gjToolbox.coreInterpolant(..., Extrapolation = steps)
%
%   INPUTS
%     source  struct  [1 x 1]  A kernel state (fields .A .head .r .v .node
%                              .h .M .nodes) or a history (fields .nodes
%                              [1 x K] grid indices, .R .V .A [n x m x K],
%                              .h). Which one is decided by the presence
%                              of .head.
%     C       struct  [1 x 1]  gjToolbox.coeffTables(order), matching.
%     query   double  [1 x Q]  State form: sigma, fractional position in
%                              the last step (0 = node n-1, 1 = node n).
%                              History form: k, the integer grid index of
%                              each query's node.
%     sigma   double  [1 x Q]  History form only: the fraction of the step
%                              after node k, 0 <= sigma < 1 normally
%                              (values outside are served as extrapolation
%                              of that node's window, see Extrapolation).
%
%   OPTIONS
%     Extrapolation  double  [1 x 1]  Steps beyond the window's span that
%                                     are served without a warning.
%                                     Default 1.
%
%   OUTPUTS
%     R, V, A  double  [n x m x Q]  Position, velocity, acceleration at the
%                                   queries, m, m/s, m/s^2. V and A are
%                                   computed only when requested.
%
%   ERRORS
%     gjToolbox:interpolant:order     C.M does not match the source's window.
%     gjToolbox:interpolant:history   The history has fewer than M nodes,
%                                     k is not integer or sigma missing, or
%                                     a query lies outside the history by
%                                     more than Extrapolation steps.
%   Warnings:
%     gjToolbox:interpolant:extrapolation   A state-form query lies more
%                                           than Extrapolation steps beyond
%                                           the window (rule: the
%                                           polynomial is still evaluated).
%
%   ALGORITHM
%     One Horner evaluation of the M polynomials F and G at every u
%     (matrix form, all queries at once), then one product with the
%     (n*m)-by-M window per group of queries sharing a window. History
%     queries are grouped by their bracketing interval; each group uses one
%     window and one anchor.
%
%   EXAMPLE
%     [state, out] = gjToolbox.coreStep(dyn, g, state, C, struct());
%     [R, V] = gjToolbox.coreInterpolant(state, C, [0.25 0.5 0.75]);
%     hist = struct('nodes', out.nodes, 'R', out.R, 'V', out.V, 'A', out.A, ...
%         'h', g.Step);
%     k = g.indexOf([100 250 333.3]);              % fractional grid indices
%     [R, V] = gjToolbox.coreInterpolant(hist, C, floor(k), k - floor(k));
%
%   REFERENCES
%     Berry, M. M. and Healy, L. M. (2004). Implementation of Gauss-Jackson
%     integration for orbit propagation. J. Astronaut. Sci. 52(3), 331-357.
%
%   See also GJTOOLBOX.CORESTEP, GJTOOLBOX.COEFFTABLES, GJTOOLBOX.COREEVENTS.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 15:00 UTC by Claude Fable 5.1 (Anthropic).

arguments
    source (1, 1) struct
    C (1, 1) struct
    query (1, :) double {mustBeFinite}
    sigma double {mustBeFinite} = []
    options.Extrapolation (1, 1) double {mustBeNonnegative} = 1
end

M = C.M;
nodes = C.nodes;
top = nodes(end);
Q = numel(query);
wantV = nargout > 1;
wantA = nargout > 2;

if isfield(source, 'head')
    % ---- kernel state: one window, anchor at the newest node -------------------
    if source.M ~= M
        error('gjToolbox:interpolant:order', ...
            'The state has a %d-node window; C is for %d nodes.', source.M, M);
    end
    n = source.n; m = source.m; h = source.h;
    pos = mod((1:M) - source.head - 1, M) + 1;        % slot -> window position
    win = zeros(n * m, M);
    win(:, pos) = source.A;
    u = top - 1 + query;                              % local coordinate
    far = u < nodes(1) - options.Extrapolation | u > top + options.Extrapolation;
    if any(far)
        warning('gjToolbox:interpolant:extrapolation', ...
            '%d of %d queries lie more than %g steps beyond the window.', ...
            nnz(far), Q, options.Extrapolation);
    end
    [R, V, A] = iEvaluate(win, source.r(:), source.v(:), top, u, h, C, n, m, ...
        wantV, wantA);
    return
end

% ---- history: one window per bracketing interval ---------------------------------
req = {'nodes', 'R', 'V', 'A', 'h'};
if ~all(isfield(source, req))
    error('gjToolbox:interpolant:history', ...
        'A history needs the fields nodes, R, V, A and h.');
end
K = numel(source.nodes);
if K < M
    error('gjToolbox:interpolant:history', ...
        'The history holds %d nodes; a window needs %d.', K, M);
end
h = source.h;
[n, m, ~] = size(source.A);
if isempty(sigma) || numel(sigma) ~= Q || any(query ~= fix(query))
    error('gjToolbox:interpolant:history', ...
        ['The history form takes integer nodes k [1 x Q] and fractions sigma ' ...
         '[1 x Q] (rule R3: no absolute time here).']);
end
sigma = reshape(sigma, 1, Q);
first = source.nodes(1); last = source.nodes(K);
kq = query + sigma;                                   % only for the range check
if any(kq < first - options.Extrapolation) || any(kq > last + options.Extrapolation)
    error('gjToolbox:interpolant:history', ...
        ['A query lies outside the history [node %g, node %g] by more than ' ...
         '%g steps.'], ...
        first, last, options.Extrapolation);
end
% the window ending at node e serves the interval whose left node is e - top;
% clamp to the windows the history can form
e = query + top;
e = min(max(e, first + M - 1), last);
u = (query - (e - top)) + sigma;            % local coordinate, exact integer part
% every window is anchored at its newest node, local u = top
[Fu, Gu, Lu, Fj, Gj] = iTables(C, u, top, wantA);
du = u - top;
Wr = Gu - Gj - Fj * du;                               % M x Q
if wantV
    Wv = Fu - Fj;
end
% one pass over the queries sorted by window: O(Q log Q), not O(Q x groups)
[eS, order] = sort(e);
bounds = [1, find(diff(eS)) + 1, Q + 1];
nm = n * m;
Rf = zeros(nm, Q); Vf = zeros(nm, Q); Af = zeros(nm, Q);
Aflat = reshape(source.A, nm, K);
Rflat = reshape(source.R, nm, K); Vflat = reshape(source.V, nm, K);
for b = 1:numel(bounds) - 1
    sel = order(bounds(b):bounds(b + 1) - 1);
    iEnd = eS(bounds(b)) - first + 1;                 % index into the history
    win = Aflat(:, iEnd - M + 1:iEnd);
    r0 = Rflat(:, iEnd); v0 = Vflat(:, iEnd);
    Rf(:, sel) = r0 + h * (v0 * du(sel)) + h * h * (win * Wr(:, sel));
    if wantV
        Vf(:, sel) = v0 + h * (win * Wv(:, sel));
    end
    if wantA
        Af(:, sel) = win * Lu(:, sel);
    end
end
R = reshape(Rf, n, m, Q);
V = []; A = [];
if wantV
    V = reshape(Vf, n, m, Q);
end
if wantA
    A = reshape(Af, n, m, Q);
end
end

% =========================================================================
function [R, V, A] = iEvaluate(win, r0, v0, j, u, h, C, n, m, wantV, wantA)
%IEVALUATE The three quantities at local coordinates u, anchored at node j.
%   win is (n*m)-by-M in node order; r0, v0 are the anchor's columns.
Q = numel(u);
[Fu, Gu, Lu, Fj, Gj] = iTables(C, u, j, wantA);
du = u - j;                                           % 1 x Q
Wr = Gu - Gj - Fj * du;                               % M x Q
R = reshape(r0 + h * (v0 * du) + h * h * (win * Wr), n, m, Q);
V = []; A = [];
if wantV
    V = reshape(v0 + h * (win * (Fu - Fj)), n, m, Q);
end
if wantA
    A = reshape(win * Lu, n, m, Q);
end
end

% -------------------------------------------------------------------------
function [Fu, Gu, Lu, Fj, Gj] = iTables(C, u, j, wantA)
%ITABLES F, G (and L = dF/du) at the queries u and at the anchor j.
Fb = C.interp.b;                                      % M x (M+1), ascending
Ga = C.interp.a;                                      % M x (M+2)
Fu = iHorner(Fb, u);  Fj = iHorner(Fb, j);            % M x Q, M x 1
Gu = iHorner(Ga, u);  Gj = iHorner(Ga, j);
Lu = [];
if wantA
    % L_k(u) = dF_k/du: differentiate the ascending coefficients
    p = size(Fb, 2);
    Lb = Fb(:, 2:p) .* (1:p - 1);
    Lu = iHorner(Lb, u);
end
end

% -------------------------------------------------------------------------
function Y = iHorner(P, u)
%IHORNER Evaluate rows of ascending polynomial coefficients at u (1 x Q).
[M, p] = size(P);
Q = numel(u);
Y = repmat(P(:, p), 1, Q);
for j = p - 1:-1:1
    Y = Y .* u + P(:, j);
end
if M == 1
    Y = reshape(Y, 1, Q);
end
end
