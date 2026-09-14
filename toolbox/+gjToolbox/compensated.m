classdef compensated
%COMPENSATED Compensated summation for the running sums (rule R7).
%   The doubly summed Gauss-Jackson form carries two running sums, s and S,
%   across every step of an arc: at h = 5 s a 30-day arc is 518,400
%   accumulations, and the roundoff of a naive sum grows like sqrt(N) eps
%   or, on a biased sequence, like N eps. The compensation keeps the
%   accumulated error at O(eps) regardless of N. The low part of each
%   addition is recovered EXACTLY with Knuth's TwoSum, which - like
%   Neumaier's variant of Kahan and unlike plain Kahan - is correct when a
%   term is larger than the running sum (the second sum's first increments
%   are), and which is branch-free: measured 2.6x a naive add against 6.5x
%   for the vectorised Neumaier form (decision D-42).
%
%   An accumulator is a pair (sum, comp) of n-by-m doubles; the value is
%   sum + comp. Three static methods, vectorised, no loops.
%
%   THE INLINE FORM. A static-method call costs of order a microsecond in
%   interpreted MATLAB, which next to a 30 us force model is noise but
%   next to a zero-cost model is the whole step. gjToolbox.coreStep
%   therefore inlines the three lines below; this class is the tested
%   reference the inlined copy is asserted against (tCompensated,
%   tStep).
%
%     t = s + x;
%     z = t - s;
%     c = c + ((s - (t - z)) + (x - z));
%     s = t;
%
%   SYNTAX
%     acc = gjToolbox.compensated.init(x)
%     acc = gjToolbox.compensated.add(acc, dx)
%     y   = gjToolbox.compensated.value(acc)
%
%   PROPERTIES
%     (none: the accumulator is a plain struct .sum, .comp, both double
%     [n x m], so the kernels can hold the two fields as locals)
%
%   METHODS
%     init   (Static) INPUT x double [n x m]. OUTPUT acc struct with .sum =
%            x and .comp = zeros.
%     add    (Static) INPUTS acc, dx double [n x m]. OUTPUT acc with dx
%            accumulated, the exact low part carried in .comp.
%     value  (Static) INPUT acc. OUTPUT acc.sum + acc.comp, double [n x m].
%
%   ERRORS
%     (none: shapes are the caller's; a mismatch fails in the arithmetic
%     with MATLAB's own message)
%
%   ALGORITHM
%     TwoSum (Knuth 1998, chapter 4, Theorem B of 4.2; Moller 1965): t = s + x,
%     z = t - s, e = (s - (t - z)) + (x - z) is EXACTLY the rounding error
%     of the addition for any magnitudes (six operations, no comparison);
%     the low parts are accumulated separately and added once at read-out.
%
%   EXAMPLE
%     acc = gjToolbox.compensated.init(1);
%     for k = 1:1e6, acc = gjToolbox.compensated.add(acc, 1e-16); end
%     gjToolbox.compensated.value(acc) - (1 + 1e-10)      % ~0; naive: -1e-10
%
%   REFERENCES
%     Knuth, D. E. (1998). The Art of Computer Programming, vol. 2, 3rd ed.,
%     chapter 4, section 2, part 2 (accuracy of floating point), Theorem B.
%     Neumaier, A. (1974). Rundungsfehleranalyse einiger Verfahren zur
%     Summation endlicher Summen. ZAMM 54, 39-51.
%
%   See also GJTOOLBOX.CORESTEP, GJTOOLBOX.CORESTARTUP.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build provenance.
%   Generated 2026-09-14 12:30 UTC by Claude Fable 5.1 (Anthropic).

    methods (Static)
        function acc = init(x)
            %INIT Start an accumulator at x.
            acc = struct('sum', x, 'comp', zeros(size(x)));
        end

        function acc = add(acc, dx)
            %ADD Accumulate dx; the exact low part goes to comp (TwoSum).
            s = acc.sum;
            t = s + dx;
            z = t - s;
            acc.comp = acc.comp + ((s - (t - z)) + (dx - z));
            acc.sum = t;
        end

        function y = value(acc)
            %VALUE The compensated sum.
            y = acc.sum + acc.comp;
        end
    end
end
