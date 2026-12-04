classdef Rat
%RAT Exact rational number on a pair of int64, with overflow DETECTION.
%   The foundation the whole toolbox's correctness rests on. The coefficient
%   tables are derived once, offline, in exact arithmetic, precisely so that
%   no conditioning question can reach the shipped numbers - and that is only
%   true if the arithmetic really is exact. A silent overflow here would
%   produce a plausible wrong coefficient that every downstream test would
%   then confirm.
%
%   MATLAB INTEGER ARITHMETIC SATURATES, IT DOES NOT WRAP. int64 overflow
%   yields intmax quietly, with no error and no warning, so a saturated
%   product looks like an ordinary large number. Every multiply and every add
%   is therefore checked BEFORE it happens, and every reduction is by GCD
%   immediately afterwards so that magnitudes never drift upward without
%   cause.
%
%   THE SUPPORTED ORDER CEILING IS A PROPERTY OF THE ANSWER, NOT THE METHOD.
%   The widest exact coefficient of the summed Gauss-Jackson tables is 59 bits
%   at order 14 and 65 bits at order 15 (measured; see gjToolbox.coeffGenerate
%   and tRat). No cleverer elimination can change that: the number itself does
%   not fit. Hence orders 2..14 (project decision Q6), and order 15 and above
%   must ERROR rather than fall back to double.
%
%   SYNTAX
%     r = gjToolbox.Rat(n)              integer n, denominator 1
%     r = gjToolbox.Rat(n, d)           n/d, reduced, sign carried by Num
%     c = a + b, a - b, a * b, a / b    exact, overflow checked
%     tf = a == b, a < b, a <= b, ...   exact comparison
%     x = double(r)                     CORRECTLY ROUNDED, see ALGORITHM
%     s = string(r)                     "n/d", or "n" when d is 1
%
%   PROPERTIES
%     Num  int64 [1 x 1]  Numerator. Carries the sign. Reduced against Den.
%     Den  int64 [1 x 1]  Denominator. Strictly positive, always. Reduced.
%
%   METHODS
%     Rat        Construct from one or two integers.
%     plus       a + b, exact.
%     minus      a - b, exact.
%     mtimes     a * b, exact. Also times (.*), same operation on scalars.
%     mrdivide   a / b, exact. Also rdivide (./).
%     uminus     -a. Errors on the one value that cannot be negated.
%     abs        |a|.
%     sign       -1, 0 or 1, as a double.
%     isZero     True when the numerator is zero.
%     eq ne lt le gt ge   Exact comparison by cross-multiplication.
%     double     Correctly rounded conversion. See ALGORITHM.
%     string     Human-readable form. Also char and disp.
%     bitWidth   max(bits in |Num|, bits in Den). Instrumentation for the
%                bit-budget measurement; not part of the arithmetic.
%
%   ERRORS
%     gjToolbox:rat:overflow      An operation would exceed int64. The message
%                                 names the operation and both operands, so a
%                                 generator run says which order and which
%                                 step ran out of room.
%     gjToolbox:rat:zeroDenom     Denominator zero.
%     gjToolbox:rat:notInteger    An input is not an integer value.
%     gjToolbox:rat:intMin        An input is intmin('int64'), whose magnitude
%                                 has no int64 representation, so it cannot be
%                                 reduced or negated safely.
%
%   ALGORITHM
%     Reduction. After every operation both parts are divided by their GCD and
%     the sign is moved to the numerator. Reducing EVERY time, rather than at
%     the end, is what keeps the intermediates small enough to fit: deferring
%     it overflows the coefficient generation several orders earlier.
%
%     Overflow checks. Before a*b the test is |b| > intmax/|a|, done in int64
%     so the check itself cannot overflow. Before a+b the test is on the sign
%     of the operands and the remaining headroom. No operation is attempted
%     and then inspected, because a saturated result is indistinguishable from
%     a legitimate intmax.
%
%     DOUBLE CONVERSION IS NOT double(Num)/double(Den). Numerator and
%     denominator reach 59 bits, past the 53 a double holds exactly, so that
%     expression rounds both operands and then divides two already-wrong
%     numbers. On random 62-bit pairs it gives the wrong double about 6% of
%     the time (measured). Instead the significand is built by integer long
%     division: the quotient is normalised into [1,2) by powers of two, 53
%     bits are extracted one at a time, then a round bit and a sticky bit, and
%     round-half-to-even is applied. Every intermediate stays below 2^61.
%
%   EXAMPLE
%     a = gjToolbox.Rat(1, 12);
%     b = gjToolbox.Rat(-1, 120);
%     disp(string(a + b))                 % "3/40"
%     double(gjToolbox.Rat(int64(2)^59 - 1, int64(3)))
%
%   REFERENCES
%     Berry, M. M. and Healy, L. M. (2004). Implementation of Gauss-Jackson
%     integration for orbit propagation. J. Astronaut. Sci. 52(3), 331-357.
%     Muller, J.-M. et al. (2018). Handbook of Floating-Point Arithmetic,
%     2nd ed., chapter 4, on correctly rounded division.
%
%   See also GJTOOLBOX.COEFFGENERATE, GJTOOLBOX.COEFFTABLES.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   Generated 2026-08-20 21:40 UTC by Claude Opus 5 (Anthropic).

    properties (SetAccess = immutable)
        Num (1, 1) int64 = int64(0)
        Den (1, 1) int64 = int64(1)
    end

    methods
        function obj = Rat(n, d)
            %RAT Construct an exact rational from one or two integers.
            arguments
                n (1, 1) = int64(0)
                d (1, 1) = int64(1)
            end
            n = iAsInt64(n, 'numerator');
            d = iAsInt64(d, 'denominator');
            if d == 0
                error('gjToolbox:rat:zeroDenom', ...
                    'Denominator is zero (numerator was %d).', n);
            end
            [obj.Num, obj.Den] = iReduce(n, d);
        end

        function c = plus(a, b)
            %PLUS Exact addition.
            [a, b] = iPair(a, b);
            % Reduce the denominators against each other FIRST. Forming
            % a.Den*b.Den and reducing afterwards overflows the order-12
            % generation; this way the product that is actually formed is
            % a.Den * (b.Den/g), which is the least common multiple.
            g   = iGcd(a.Den, b.Den);
            bd  = b.Den / g;
            den = iMul(a.Den, bd, 'plus:denominator');
            num = iAdd(iMul(a.Num, bd, 'plus:left'), ...
                       iMul(b.Num, a.Den / g, 'plus:right'), 'plus:numerator');
            c = gjToolbox.Rat(num, den);
        end

        function c = minus(a, b)
            %MINUS Exact subtraction.
            [a, b] = iPair(a, b);
            c = a + (-b);
        end

        function c = mtimes(a, b)
            %MTIMES Exact multiplication.
            [a, b] = iPair(a, b);
            % Cross-reduce before multiplying, for the same reason as in PLUS.
            g1 = iGcd(a.Num, b.Den);
            g2 = iGcd(b.Num, a.Den);
            num = iMul(a.Num / g1, b.Num / g2, 'mtimes:numerator');
            den = iMul(a.Den / g2, b.Den / g1, 'mtimes:denominator');
            c = gjToolbox.Rat(num, den);
        end

        function c = times(a, b)
            %TIMES Exact multiplication; scalars only, so identical to MTIMES.
            c = mtimes(a, b);
        end

        function c = mrdivide(a, b)
            %MRDIVIDE Exact division.
            [a, b] = iPair(a, b);
            if b.Num == 0
                error('gjToolbox:rat:zeroDenom', ...
                    'Division by the zero rational.');
            end
            c = a * gjToolbox.Rat(b.Den, b.Num);
        end

        function c = rdivide(a, b)
            %RDIVIDE Exact division; scalars only, so identical to MRDIVIDE.
            c = mrdivide(a, b);
        end

        function c = uminus(a)
            %UMINUS Negation.
            if a.Num == intmin('int64')
                error('gjToolbox:rat:intMin', ...
                    'Cannot negate intmin(''int64'').');
            end
            c = gjToolbox.Rat(-a.Num, a.Den);
        end

        function c = abs(a)
            %ABS Magnitude.
            if a.Num == intmin('int64')
                error('gjToolbox:rat:intMin', ...
                    'Cannot take the magnitude of intmin(''int64'').');
            end
            c = gjToolbox.Rat(abs(a.Num), a.Den);
        end

        function s = sign(a)
            %SIGN Sign as a double: -1, 0 or 1.
            s = double(sign(a.Num));
        end

        function tf = isZero(a)
            %ISZERO True when the value is exactly zero.
            tf = (a.Num == 0);
        end

        function tf = eq(a, b)
            %EQ Exact equality. Both operands are reduced, so this is direct.
            [a, b] = iPair(a, b);
            tf = (a.Num == b.Num) && (a.Den == b.Den);
        end

        function tf = ne(a, b)
            %NE Exact inequality.
            tf = ~eq(a, b);
        end

        function tf = lt(a, b)
            %LT Exact less-than.
            tf = (iCompare(a, b) < 0);
        end

        function tf = le(a, b)
            %LE Exact less-than-or-equal.
            tf = (iCompare(a, b) <= 0);
        end

        function tf = gt(a, b)
            %GT Exact greater-than.
            tf = (iCompare(a, b) > 0);
        end

        function tf = ge(a, b)
            %GE Exact greater-than-or-equal.
            tf = (iCompare(a, b) >= 0);
        end

        function x = double(a)
            %DOUBLE Correctly rounded conversion. See the ALGORITHM section.
            x = iToDouble(a.Num, a.Den);
        end

        function n = bitWidth(a)
            %BITWIDTH Bits needed by the wider of |Num| and Den.
            %   Instrumentation for the bit-budget measurement, not part of
            %   the arithmetic. The budget is defended by measuring this, not
            %   by trusting a comment.
            n = max(iBitLength(a.Num), iBitLength(a.Den));
        end

        function s = string(a)
            %STRING Readable form: "n/d", or "n" when the denominator is one.
            if a.Den == 1
                s = string(a.Num);
            else
                s = string(a.Num) + "/" + string(a.Den);
            end
        end

        function s = char(a)
            %CHAR Readable form as a character vector.
            s = char(string(a));
        end

        function disp(a)
            %DISP Show the exact value and its correctly rounded double.
            fprintf('  %s  (%.17g)\n', string(a), double(a));
        end
    end
end

% =========================================================================
function v = iAsInt64(x, what)
%IASINT64 Accept an integer-valued numeric and return it as int64.
%   A non-integer double is REFUSED rather than rounded: this class exists so
%   that nothing is approximated, and silently truncating 0.5 would be the
%   first approximation.
if isa(x, 'int64')
    v = x;
elseif isinteger(x)
    v = int64(x);
elseif isnumeric(x) && isreal(x) && isfinite(x) && x == fix(x)
    if abs(x) > 2^53
        error('gjToolbox:rat:notInteger', ...
            ['The %s %.17g exceeds 2^53, so it is not exactly ' ...
             'representable as a double and cannot be trusted as an ' ...
             'integer. Pass an int64.'], what, x);
    end
    v = int64(x);
else
    error('gjToolbox:rat:notInteger', ...
        'The %s must be an integer value; got %s.', what, ...
        gjToolbox.valueSummary(x));
end
if v == intmin('int64')
    error('gjToolbox:rat:intMin', ...
        ['The %s is intmin(''int64''), whose magnitude has no int64 ' ...
         'representation, so it cannot be reduced or negated safely.'], what);
end
end

% =========================================================================
function [n, d] = iReduce(n, d)
%IREDUCE Divide out the GCD and move the sign to the numerator.
if n == 0
    d = int64(1);
    return
end
if d < 0
    n = -n;
    d = -d;
end
g = iGcd(n, d);
n = n / g;
d = d / g;
end

% =========================================================================
function g = iGcd(a, b)
%IGCD Euclid, in int64, on magnitudes. Never overflows: it only ever shrinks.
a = abs(a);
b = abs(b);
while b ~= 0
    t = mod(a, b);
    a = b;
    b = t;
end
g = a;
if g == 0
    g = int64(1);
end
end

% =========================================================================
function c = iMul(a, b, where)
%IMUL Multiply with the check done BEFORE the operation.
%   MATLAB saturates on int64 overflow, so a result equal to intmax is
%   ambiguous: it could be correct. The only safe test is the one that never
%   forms the bad product.
if a == 0 || b == 0
    c = int64(0);
    return
end
if abs(b) > idivide(intmax('int64'), abs(a), 'floor')
    error('gjToolbox:rat:overflow', ...
        ['Exact arithmetic exceeded int64 at %s: %d * %d needs more than ' ...
         '63 bits. The exact result is correct and simply does not fit; a ' ...
         'multiword integer path would be required. It must NEVER fall ' ...
         'back to double.'], where, a, b);
end
c = a * b;
end

% =========================================================================
function c = iAdd(a, b, where)
%IADD Add with the check done BEFORE the operation.
if (b > 0 && a > intmax('int64') - b) || (b < 0 && a < intmin('int64') - b)
    error('gjToolbox:rat:overflow', ...
        ['Exact arithmetic exceeded int64 at %s: %d + %d needs more than ' ...
         '63 bits.'], where, a, b);
end
c = a + b;
end

% =========================================================================
function s = iCompare(a, b)
%ICOMPARE Exact three-way comparison by cross-multiplication.
%   Denominators are positive, so the sign of a.Num*b.Den - b.Num*a.Den is the
%   answer. The subtraction is done on the SIGNS first where possible, so that
%   two values of opposite sign never form a product at all.
[a, b] = iPair(a, b);
sa = sign(a.Num);
sb = sign(b.Num);
if sa ~= sb
    s = double(sa - sb);
    return
end
left  = iMul(a.Num, b.Den, 'compare:left');
right = iMul(b.Num, a.Den, 'compare:right');
s = double(sign(iAdd(left, -right, 'compare:difference')));
end

% =========================================================================
function [a, b] = iPair(a, b)
%IPAIR Promote a bare integer operand to a Rat, so mixed arithmetic works.
if ~isa(a, 'gjToolbox.Rat')
    a = gjToolbox.Rat(a);
end
if ~isa(b, 'gjToolbox.Rat')
    b = gjToolbox.Rat(b);
end
end

% =========================================================================
function n = iBitLength(v)
%IBITLENGTH Number of bits in the magnitude of V. Zero has length zero.
v = abs(v);
n = 0;
while v ~= 0
    v = idivide(v, int64(2), 'floor');
    n = n + 1;
end
end

% =========================================================================
function x = iToDouble(num, den)
%ITODOUBLE Correctly rounded num/den, by integer long division.
%   See the ALGORITHM section of the class help for why this is not
%   double(num)/double(den).
if num == 0
    x = 0;
    return
end
s = 1;
if (num < 0) ~= (den < 0)
    s = -1;
end
a = abs(num);
b = abs(den);

% The long division doubles the running remainder, which stays below 2*b, so
% b must leave one bit of room. The shipped coefficients peak at 59 bits, so
% this is never reached in practice - but a silent saturation here would
% produce a wrong double from an exact rational, which is the one failure this
% class exists to prevent.
if a > int64(2)^61 || b > int64(2)^61
    error('gjToolbox:rat:overflow', ...
        ['Conversion to double needs |Num| and Den below 2^61; got %d and ' ...
         '%d. The value is exact and simply cannot be converted by this ' ...
         'routine.'], num, den);
end

[a, b, e] = iNormalise(a, b);

% 53 significand bits, then a round bit, then a sticky bit.
sig = int64(0);
for k = 1:53
    sig = sig * 2;
    if a >= b
        a = a - b;
        sig = sig + 1;
    end
    a = a * 2;
end
roundBit = (a >= b);
if roundBit
    a = a - b;
end
sticky = (a ~= 0);

[sig, e] = iRoundHalfEven(sig, roundBit, sticky, e);
x = s * double(sig) * 2^(e - 52);
end

% =========================================================================
function [a, b, e] = iNormalise(a, b)
%INORMALISE Scale a/b into [1,2) by powers of two; E is the exponent taken.
% Normalise a/b into [1,2) by powers of two. Only one of the two loops runs.
% The shifted operand stays below 2^62 because the other is at least 1.
e = 0;
while a >= 2 * b && b <= idivide(intmax('int64'), int64(2), 'floor')
    b = b * 2;
    e = e + 1;
end
while a < b && a <= idivide(intmax('int64'), int64(2), 'floor')
    a = a * 2;
    e = e - 1;
end
end

% =========================================================================
function [sig, e] = iRoundHalfEven(sig, roundBit, sticky, e)
%IROUNDHALFEVEN Round the 53-bit significand half to even, carrying into E.
if roundBit && (sticky || mod(sig, 2) == 1)
    sig = sig + 1;
    if sig >= int64(2)^53
        sig = idivide(sig, int64(2), 'floor');
        e = e + 1;
    end
end
end
