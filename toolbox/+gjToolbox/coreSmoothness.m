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
%   SYNTAX
%     flag = gjToolbox.coreSmoothness(Awin, C)
%     flag = gjToolbox.coreSmoothness(Awin, C, history)
%     flag = gjToolbox.coreSmoothness(Awin, C, history, Threshold = 10)
%
%   INPUTS
%     Awin     double [n x m x M] or [n*m x M]  The acceleration window,
%                                 oldest column first.
%     C        struct [1 x 1]     Coefficient tables.
%     history  double [1 x K]     Previous values of the highest difference,
%                                 for the running median. Optional; with
%                                 none, the monitor reports the value and
%                                 flags nothing, because a single sample
%                                 cannot be anomalous.
%     Threshold double [1 x 1]    Ratio above the running median that counts
%                                 as a discontinuity. Default 10.
%
%   OUTPUTS
%     flag  struct [1 x 1]  Fields:
%       .Difference            double [1x1]  the current highest difference
%       .Median                double [1x1]  the running median of HISTORY
%       .Ratio                 double [1x1]  Difference / Median
%       .SuspectDiscontinuity  logical [1x1] Ratio > Threshold
%       .History               double [1xK+1] HISTORY with the new value
%
%   ERRORS
%     gjToolbox:smoothness:size  AWIN does not have M columns.
%
%   ALGORITHM
%     The M-th backward difference of M samples is the alternating binomial
%     contraction sum_j (-1)^j nchoosek(M-1, j) a_(M-j), which is formed
%     once from the window with no allocation and no force evaluation. Its
%     norm over all state components is the reported scalar.
%
%   EXAMPLE
%     flag = gjToolbox.coreSmoothness(Awin, C, flag.History);
%     if flag.SuspectDiscontinuity
%         warning('a discontinuity was not declared at t = %g', t);
%     end
%
%   REFERENCES
%     Hairer, E., Norsett, S. P. and Wanner, G. (1993). Solving Ordinary
%     Differential Equations I, 2nd ed., III.7, on discontinuities in
%     multistep methods.
%
%   See also GJTOOLBOX.CORELTE, GJTOOLBOX.CORERESEED.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 17:20 UTC by Claude Opus 5 (Anthropic).

arguments
    Awin double
    C (1, 1) struct
    history (1, :) double = zeros(1, 0)
    opt.Threshold (1, 1) double {mustBePositive} = 10
end

M = C.M;
if ndims(Awin) == 3
    Awin = reshape(Awin, [], M);
end
if size(Awin, 2) ~= M
    error('gjToolbox:smoothness:size', ...
        'The window has %d columns and the stencil is %d wide.', ...
        size(Awin, 2), M);
end

% The (M-1)-th backward difference: alternating binomials, newest first.
signs = ((-1) .^ (0:M - 1)) .* arrayfun(@(j) nchoosek(M - 1, j), 0:M - 1);
diffVec = Awin(:, end:-1:1) * signs(:);
value = norm(diffVec, Inf);

flag = struct();
flag.Difference = value;
if isempty(history)
    flag.Median = NaN;
    flag.Ratio = NaN;
    flag.SuspectDiscontinuity = false;
else
    flag.Median = median(history);
    flag.Ratio = value / max(flag.Median, realmin);
    flag.SuspectDiscontinuity = flag.Ratio > opt.Threshold;
end
flag.History = [history, value];
end
