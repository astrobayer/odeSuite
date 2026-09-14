function flag = coreSmoothness(A, C, options)
%CORESMOOTHNESS Smoothness monitor: flag undeclared discontinuities in the
%accelerations.
%   The highest-order backward difference of the acceleration history,
%   Delta^order a_k, is proportional to h^order a^(order)(t): for a smooth
%   force model it varies slowly from node to node, at a DISCONTINUITY -
%   a thruster firing, an empirical-acceleration bucket boundary, an
%   accelerometer gap, an eclipse entry - it jumps by orders of magnitude,
%   because a step of size da in one acceleration enters the difference
%   with a binomial weight (70 da at the centre of an order-8 stencil)
%   while the smooth background is h^order a^(order). This is the guard
%   against the single most under-appreciated limitation of multistep
%   methods (handover L4.5, review Limitation 1): a declared breakpoint
%   restores full order through gjToolbox.coreReseed; an undeclared one is
%   only ever seen here.
%
%   THRESHOLD. The ratio of the current difference to the LARGEST
%   difference over the previous Window nodes is compared with Threshold,
%   default 10. Justification: for a smooth force the difference changes
%   by a factor (1 + O(h omega)) per node, so against the trailing maximum
%   the ratio of a smooth arc stays near or below 1 (measured over a J2
%   day at h = 60 s in tLte, printed there), while a discontinuity of the
%   size of the smallest force a POD models (1e-9 m/s^2) enters an order-8
%   difference at h = 5 s as 70 x 1e-9 against a background of h^8 |a^(8)|
%   ~ 1e-20 - a ratio above 1e9. A factor 10 therefore separates the two
%   populations by many decades in either direction and still tolerates
%   the smooth-but-fast events (eclipse penumbra, ~2 min) that change the
%   difference by a factor of 2-3. The reference is a maximum, not a
%   median, because the order-th difference of an orbital acceleration
%   oscillates through zero twice per revolution, and a median taken near
%   those phases is small enough to flag the smooth signal itself
%   (measured: ratio 5.6 on the J2 day with a 36-node median).
%
%   SYNTAX
%     flag = gjToolbox.coreSmoothness(A, C)
%     flag = gjToolbox.coreSmoothness(A, C, Threshold = 10, Window = 4 * M)
%
%   INPUTS
%     A  double  [n x m x K]   Acceleration history at K consecutive nodes
%                              (gjToolbox.coreStep's out.A), or [n*m x K].
%     C  struct  [1 x 1]       gjToolbox.coeffTables(order).
%
%   OPTIONS
%     Threshold  double  [1 x 1]  Ratio that flags a node. Default 10.
%     Window     double  [1 x 1]  Nodes of the trailing reference maximum
%                                 (the Window nodes BEFORE the current
%                                 one). Default 4 M.
%
%   OUTPUTS
%     flag  struct  [1 x 1]
%       .difference  double  [1 x K]  max over the columns of
%                                     |Delta^order a| at each node (NaN
%                                     for the first order nodes, which
%                                     have no full stencil behind them).
%       .reference   double  [1 x K]  trailing maximum of the previous
%                                     Window differences (NaN where fewer
%                                     than one previous value exists).
%       .ratio       double  [1 x K]  difference / reference.
%       .suspect     logical [1 x K]  ratio > Threshold.
%       .suspectDiscontinuity  logical [1 x 1]  any(suspect).
%       .threshold   double  [1 x 1]  the threshold used.
%
%   ERRORS
%     gjToolbox:smoothness:history   Fewer than order + 1 nodes.
%
%   ALGORITHM
%     Binomial weights (-1)^j C(order, j), j = 0..order, applied to the
%     trailing order + 1 nodes (a convolution along the history); the
%     running maximum over the Window nodes before each one (movmax with a
%     one-sided window, shifted by one); no force evaluation, no
%     allocation per node.
%
%   EXAMPLE
%     [~, out] = gjToolbox.coreStep(dyn, g, state, C, struct());
%     flag = gjToolbox.coreSmoothness(out.A, C);
%     find(flag.suspect)
%
%   See also GJTOOLBOX.CORELTE, GJTOOLBOX.CORESTEP, GJTOOLBOX.CORERESEED.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 16:00 UTC by Claude Fable 5.1 (Anthropic).

arguments
    A double
    C (1, 1) struct
    options.Threshold (1, 1) double {mustBePositive} = 10
    options.Window (1, 1) double {mustBePositive, mustBeInteger} = 4 * C.M
end

order = C.order;
sz = size(A);
if ndims(A) == 3
    K = sz(3);
    Af = reshape(A, sz(1) * sz(2), K);
else
    K = sz(2);
    Af = A;
end
if K < order + 1
    error('gjToolbox:smoothness:history', ...
        'The monitor needs at least order + 1 = %d nodes; got %d.', order + 1, K);
end
% (-1)^j binomial(order, j): the order-th backward difference
w = (-1).^(0:order) .* arrayfun(@(j) nchoosek(order, j), 0:order);
d = NaN(1, K);
for k = order + 1:K
    % newest node first: w(1) a_k + w(2) a_{k-1} + ...
    d(k) = max(abs(Af(:, k:-1:k - order) * w.'));
end
ref = NaN(1, K);
valid = order + 1:K;
trailing = movmax(d(valid), [options.Window - 1, 0]);   % includes the current node
ref(valid(2:end)) = trailing(1:end - 1);                % ... so shift by one
ratio = d ./ ref;
flag = struct('difference', d, 'reference', ref, 'ratio', ratio, ...
    'suspect', ratio > options.Threshold, ...
    'suspectDiscontinuity', any(ratio > options.Threshold), ...
    'threshold', options.Threshold);
end
