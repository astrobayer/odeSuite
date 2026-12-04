function flag = coreSmoothness(Awin, C, history, opt)
%CORESMOOTHNESS Watch the highest difference for an undeclared discontinuity.
%   The toolbox's guard against the single most under-appreciated limitation
%   of a multistep method: it assumes the acceleration is smooth over the
%   whole stencil, and says nothing at all when it is not. A thruster
%   firing, an empirical-acceleration bucket boundary, an accelerometer gap
%   or an eclipse entry breaks that assumption, and the method does not
%   fail - it quietly loses its order and keeps producing numbers.
%
%   WHAT IS WATCHED. The highest-order backward difference of the
%   acceleration history is proportional to h^order times the order-th
%   derivative. For a smooth force model it varies slowly, on the time scale
%   of the orbit; at a discontinuity it JUMPS by orders of magnitude,
%   because a step function's high differences are the binomial
%   coefficients rather than anything small.
%
%   THE THRESHOLD IS 10, AND HERE IS WHY THAT NUMBER. Over a smooth LEO arc
%   the highest difference varies by a factor of about 1.5 per orbit, driven
%   by the eccentricity and the J2 short-period terms, so a factor of 10 is
%   nearly an order of magnitude of headroom above the normal variation. A
%   genuine step discontinuity in the acceleration produces a ratio of
%   2^order - 256 at order 8 - so the two populations are separated by more
%   than an order of magnitude in both directions and the exact threshold
%   inside that gap does not matter much. It is exposed as an option
%   anyway, because a model with legitimately rough forcing is entitled to
%   raise it rather than switch the monitor off.
%
%   IT IS A MONITOR, NOT A GATE. It flags; it never changes the step, never
%   restarts the table and never errors. A false positive on a rough model
%   would otherwise silently double the cost of every arc.
%
%   A SEQUENCE, NOT ONE WINDOW, is what a run hands it (decision D-193). A
%   discontinuity M nodes before the end of a span has left the last window,
%   so a monitor that looked once per span saw nothing - and with no history
%   it flagged nothing either, which is what gjToolbox.propagate did until
%   D-193. Given K >= M samples, oldest first, it answers every window of M
%   consecutive samples at once, against a trailing median.
%
%   A STEP IS SUDDEN, AND A SMOOTH ARC IS NOT: TWO RATIOS, BOTH REQUIRED
%   (decision D-194). A window is suspect when its value is more than
%   Threshold (10) times the median of the Window (8) values before it AND
%   more than JumpRatio (5) times the value just before it. Either alone
%   fails on an eccentric arc, where the highest difference swings a hundred
%   fold over an orbit: measured on two-body arcs of e = 0 to 0.5 at orders 4
%   to 14 and steps of 30 to 240 s, the median ratio alone reaches 255 at
%   e = 0.5, order 14, h = 240 s, and the step-to-step ratio alone 13.6 - but
%   never both at once. A step does both at its first window: 1e-6 m/s^2 on a
%   circular LEO arc gives a step-to-step ratio of 316. Both denominators are
%   floored at the roundoff of the difference, eps * 2^(M-1) * max|a| over the
%   window, so noise compared with noise is never a discontinuity.
%
%   SYNTAX
%     flag = gjToolbox.internal.coreSmoothness(Awin, C)
%     flag = gjToolbox.internal.coreSmoothness(Awin, C, history)
%     flag = gjToolbox.internal.coreSmoothness(Awin, C, history, Threshold = 10)
%     flag = gjToolbox.internal.coreSmoothness(Awin, C, history, Window = 8, ...
%         JumpRatio = 5)
%
%   INPUTS
%     Awin     double [n x m x K] or [n*m x K]  The accelerations, oldest
%                                 column first. K = M is one window; K > M
%                                 is the sequence of the K-M+1 windows of M
%                                 consecutive columns.
%     C        struct [1 x 1]     Coefficient tables.
%     history  double [1 x H]     Previous values of the highest difference,
%                                 for the running median. Optional; with
%                                 none, the monitor reports the value and
%                                 flags nothing, because a single sample
%                                 cannot be anomalous.
%     Threshold double [1 x 1]    Ratio above the running median that counts
%                                 as a discontinuity. Default 10.
%     Window   double [1 x 1]     How many previous values the median trails
%                                 over. Default 8.
%     JumpRatio double [1 x 1]    Ratio above the value just before that a
%                                 suspect must also exceed. Default 5.
%
%   OUTPUTS
%     flag  struct [1 x 1]  Fields, one entry per window, [1 x K-M+1]:
%       .Difference            double   the highest difference of the window
%       .Median                double   the median of the Window values
%                                       before it, NaN for the very first
%       .Ratio                 double   Difference / Median, the median
%                                       floored at roundoff
%       .Jump                  double   Difference / the value before it,
%                                       floored likewise; NaN for the first
%       .SuspectDiscontinuity  logical  Ratio > Threshold AND
%                                       Jump > JumpRatio
%       .History               double [1 x <=Window]  the last Window values,
%                                       for the next call
%
%   ERRORS
%     gjToolbox:smoothness:size  AWIN has fewer than M columns.
%
%   ALGORITHM
%     The (M-1)-th backward difference of M samples - the order-th, since
%     M = order+1 - is the alternating binomial contraction
%     sum_j (-1)^j nchoosek(M-1, j) a_(M-j), which is formed once from the
%     window with no allocation and no force evaluation. Its largest
%     absolute component over all state components is the reported scalar.
%     For a sequence the contraction is M whole-row additions over shifted
%     slices, one pass for every window at once, and the trailing median is
%     one movmedian - the same arithmetic for one window as for many, so the
%     two agree to the bit.
%
%   EXAMPLE
%     C = gjToolbox.coeffTables(8);
%     t = 0:60:6000;
%     Awin = [cos(t / 900); sin(t / 900); 0 * t];     % a smooth sequence
%     Awin(1, 60:end) = Awin(1, 60:end) + 1e-3;       % and a step in it
%     flag = gjToolbox.internal.coreSmoothness(Awin, C);
%     t(find(flag.SuspectDiscontinuity, 1) + C.M - 1) % newest node flagged
%     % A later call continues the trailing median from the history:
%     next = gjToolbox.internal.coreSmoothness(Awin(:, end - C.M + 1:end), ...
%         C, flag.History);
%
%   REFERENCES
%     Hairer, E., Norsett, S. P. and Wanner, G. (1993). Solving Ordinary
%     Differential Equations I, 2nd ed., III.7, on discontinuities in
%     multistep methods.
%
%   See also GJTOOLBOX.INTERNAL.CORELTE, GJTOOLBOX.INTERNAL.CORERESEED.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 17:20 UTC by Claude Opus 5 (Anthropic).

arguments
    Awin double
    C (1, 1) struct
    history (1, :) double = zeros(1, 0)
    opt.Threshold (1, 1) double {mustBePositive} = 10
    opt.Window (1, 1) double {mustBePositive, mustBeInteger} = 8
    opt.JumpRatio (1, 1) double {mustBePositive} = 5
end

M = C.M;
if ndims(Awin) == 3
    Awin = reshape(Awin, [], size(Awin, 3));
end
K = size(Awin, 2);
if K < M
    error('gjToolbox:smoothness:size', ...
        'The window has %d columns and the stencil is %d wide.', K, M);
end

% The (M-1)-th backward difference: alternating binomials, newest first.
% Window w holds columns w..w+M-1, so its j-th newest sample is column
% w+M-1-j, and over every window at once that is the slice (M-j):(K-j).
signs = ((-1) .^ (0:M - 1)) .* arrayfun(@(j) nchoosek(M - 1, j), 0:M - 1);
D = zeros(size(Awin, 1), K - M + 1);
for j = 0:M - 1
    D = D + signs(j + 1) * Awin(:, (M - j):(K - j));
end
value = max(abs(D), [], 1);

% THE MEDIAN OF THE WINDOW VALUES BEFORE EACH ONE, earlier calls' included.
% movmedian over [Window-1 0] at position q is the median of the Window
% values ending at q, so the median BEFORE position p is its value at p-1.
series = [history, value];
first = numel(history) + 1;
trailing = movmedian(series, [opt.Window - 1, 0]);
before = [NaN, trailing(1:end - 1)];
med = before(first:end);
previous = [NaN, series(1:end - 1)];
previous = previous(first:end);

% THE ROUNDOFF OF THE DIFFERENCE ITSELF: 2^(M-1) is the sum of the binomial
% weights, so eps times that times the largest sample in the window bounds
% the value an exactly smooth window can take from rounding alone.
largest = movmax(max(abs(Awin), [], 1), [M - 1, 0]);
noise = eps * sum(abs(signs)) * largest(M:end);

flag = struct();
flag.Difference = value;
flag.Median = med;
flag.Ratio = value ./ max(med, noise);
flag.Jump = value ./ max(previous, noise);
flag.SuspectDiscontinuity = ~isnan(med) & ~isnan(previous) & ...
    flag.Ratio > opt.Threshold & flag.Jump > opt.JumpRatio;
flag.Ratio(isnan(med)) = NaN;
flag.Jump(isnan(previous)) = NaN;
flag.History = series(max(1, end - opt.Window + 1):end);
end
