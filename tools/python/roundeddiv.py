"""Correctly rounded int64/int64 -> double, by integer long division.

WHY THIS IS NOT double(n)/double(d).  The exact coefficients reach 59 bits at
order 14, past the 53 bits a double holds exactly, so converting numerator and
denominator to double FIRST rounds them BOTH and then divides two wrong
numbers.  The error is small but it is not the correctly rounded result, and a
coefficient table that is one ulp off is a coefficient table nobody can use as
a reference.

The algorithm builds the significand by integer long division: 53 bits, then
one round bit, then a sticky bit recording whether anything nonzero remains,
and applies round-half-to-even.  Every intermediate stays below 2^61.
"""

def to_double(num, den):
    if num == 0:
        return 0.0
    sign = -1.0 if (num < 0) != (den < 0) else 1.0
    a, b = abs(num), abs(den)

    # Normalise a/b into [1, 2) by powers of two, tracking the exponent.
    exp = 0
    while a >= 2 * b:
        b <<= 1
        exp += 1
    while a < b:
        a <<= 1
        exp -= 1

    # a/b is now in [1,2).  Extract 53 significand bits, a round bit, a sticky.
    sig = 0
    for _ in range(53):
        sig <<= 1
        if a >= b:
            a -= b
            sig |= 1
        a <<= 1
    round_bit = 1 if a >= b else 0
    if round_bit:
        a -= b
    sticky = 1 if a != 0 else 0

    if round_bit and (sticky or (sig & 1)):
        sig += 1
        if sig >> 53:                      # carried out of the significand
            sig >>= 1
            exp += 1
    return sign * sig * 2.0 ** (exp - 52)
