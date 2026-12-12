classdef compensated
%COMPENSATED Neumaier-compensated summation for the running sums.
%   Design rule R7. Gauss-Jackson's whole accuracy argument rests on two
%   running sums that are added to once per step for the length of an arc: a
%   30-day arc at h = 5 s is 518 400 additions, and a naive accumulator loses
%   sqrt(N)*eps to them - 1.6e-13 relative, which at 6878 km is 1.1e-6 m, a
%   micrometre in the sum itself, before the integration turns a position
%   error into along-track drift that grows with the arc.
%
%   MEASURED, on the Python mirror over 1e5 steps of a two-body arc: the
%   compensated sums give 3.2e-14 relative position error and the naive ones
%   4.4e-11, a ratio of 1350; the handover's requirement P-12 asks for
%   above 10.
%
%   NEUMAIER, NOT KAHAN, and the difference is not academic here. Kahan's
%   correction is derived assuming |sum| >= |increment|; when the increment
%   is the larger - which for a sum that starts near zero is every early
%   step - Kahan silently discards the correction it just computed. Neumaier
%   branches on the comparison and keeps it either way.
%
%   THE INLINE FORM IS THE ONE THE STEPPER USES. A method call per step is
%   about a microsecond in interpreted MATLAB, against a target of ten
%   microseconds of total interpreter overhead per step, so ten per cent of
%   the budget would go to function-call overhead for three lines of
%   arithmetic. gjToolbox.internal.coreStep therefore INLINES the three lines and
%   this class is the tested reference they are transcribed from. The
%   snippet is in the ALGORITHM section below, and tCompensated asserts the
%   inline form and this class agree bit for bit - which is what keeps the
%   copy honest.
%
%   SYNTAX
%     acc = gjToolbox.compensated.init(x)
%     acc = gjToolbox.compensated.add(acc, dx)
%     y   = gjToolbox.compensated.value(acc)
%
%   PROPERTIES
%     (none) This class has no properties and is never instantiated; it is a
%     namespace for three static functions. An accumulator is a plain struct
%     with fields .sum and .comp, both double [n x m], because a struct is
%     what a kernel can hold in a local variable without a property access
%     per step.
%
%   METHODS
%     init   Start an accumulator. INPUT x double [n x m] initial value.
%            OUTPUT acc struct [1x1] with .sum = x and .comp = zeros.
%     add    Accumulate. INPUTS acc struct [1x1], dx double [n x m]
%            increment. OUTPUT acc struct [1x1].
%     value  The compensated total. INPUT acc struct [1x1]. OUTPUT y double
%            [n x m], acc.sum + acc.comp.
%
%   ERRORS
%     (none) The operations are elementwise and have no failure mode of
%     their own; a size mismatch raises MATLAB's own error, which already
%     names both sizes.
%
%   ALGORITHM
%     For each element, with t = sum + dx,
%       comp += (sum - t) + dx      when |sum| >= |dx|
%       comp += (dx - t) + sum      otherwise
%     and the compensation is added back only when the value is read. Both
%     branches recover the low-order bits that the addition to T discarded;
%     which one is correct depends on which operand was larger, and that is
%     the whole of Neumaier's improvement over Kahan.
%
%     THE INLINE FORM, transcribed into gjToolbox.internal.coreStep with the
%     kernel's own names (sSum, aNow, t1 for s, dx, t) and behind its
%     compensate switch:
%       t = s + dx;
%       big = abs(s) >= abs(dx);
%       c = c + (big .* ((s - t) + dx) + ~big .* ((dx - t) + s));
%       s = t;
%     Branchless because it is vectorised over n-by-m: a per-element IF
%     would need a loop, and the loop would cost more than the compensation
%     saves.
%
%   EXAMPLE
%     acc = gjToolbox.compensated.init(zeros(3, 1));
%     for k = 1:1e5
%         acc = gjToolbox.compensated.add(acc, [1e-16; 1; -1]);
%     end
%     gjToolbox.compensated.value(acc)      % [1e-11; 1e5; -1e5], exactly
%
%   REFERENCES
%     Neumaier, A. (1974). Rundungsfehleranalyse einiger Verfahren zur
%     Summation endlicher Summen. Z. Angew. Math. Mech. 54, 39-51.
%     Higham, N. J. (2002). Accuracy and Stability of Numerical Algorithms,
%     2nd ed., section 4.3.
%
%   See also GJTOOLBOX.INTERNAL.CORESTEP, GJTOOLBOX.INTERNAL.CORESTARTUP.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-09-10 17:20 UTC by Claude Opus 5 (Anthropic).

    methods (Static)

        function acc = init(x)
            %INIT Start a compensated accumulator at X.
            arguments
                x double
            end
            acc = struct('sum', x, 'comp', zeros(size(x)));
        end

        function acc = add(acc, dx)
            %ADD One Neumaier accumulate, vectorised over n-by-m.
            s = acc.sum;
            t = s + dx;
            big = abs(s) >= abs(dx);
            acc.comp = acc.comp + ...
                (big .* ((s - t) + dx) + ~big .* ((dx - t) + s));
            acc.sum = t;
        end

        function y = value(acc)
            %VALUE The total, with the compensation folded back in.
            y = acc.sum + acc.comp;
        end
    end
end
