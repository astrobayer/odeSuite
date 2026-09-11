"""The L7 diagnostics, in Python, so the statistics are validated before MATLAB.

WHY THIS EXISTS
    Three pieces of L7 can be silently wrong in a way no structural check sees:
    the zero-baseline drift rule, the SECULAR SLOPE TEST that is the point of
    P-27, and the along-track growth exponent that found the 930x defect in
    v1.8.  Each is a small piece of statistics, and a small piece of statistics
    that is wrong returns a plausible number rather than an error.

THE CONSTRAINT THAT SHAPES ALL OF IT
    The Parallel Computing Toolbox is the only optional dependency this project
    has (D-01, versionInfo.Dependencies), so there is NO Statistics Toolbox and
    tcdf() does not exist.  The p-value is therefore computed here, and in
    MATLAB, from the regularized incomplete beta function by its continued
    fraction - and checked against two closed forms that owe it nothing:

        df = 1:  P(|T| > t) = 1 - (2/pi) atan(t)
        df = 2:  P(|T| > t) = 1 - t / sqrt(2 + t^2)

    plus published table values.  Those are the oracle; the continued fraction
    is the thing under test.

Generated 2026-09-11 by Claude (Anthropic).
"""

from __future__ import annotations

import math

TINY = 1.0e-300


# ---------------------------------------------------------------------------
# the regularized incomplete beta, and the t tail built on it
# ---------------------------------------------------------------------------


def _betacf(a: float, b: float, x: float, itmax: int = 300,
            eps: float = 3.0e-16) -> float:
    """Continued fraction for the incomplete beta, by modified Lentz."""
    qab, qap, qam = a + b, a + 1.0, a - 1.0
    c = 1.0
    d = 1.0 - qab * x / qap
    if abs(d) < TINY:
        d = TINY
    d = 1.0 / d
    h = d
    for m in range(1, itmax + 1):
        m2 = 2 * m
        aa = m * (b - m) * x / ((qam + m2) * (a + m2))
        d = 1.0 + aa * d
        if abs(d) < TINY:
            d = TINY
        c = 1.0 + aa / c
        if abs(c) < TINY:
            c = TINY
        d = 1.0 / d
        h *= d * c
        aa = -(a + m) * (qab + m) * x / ((a + m2) * (qap + m2))
        d = 1.0 + aa * d
        if abs(d) < TINY:
            d = TINY
        c = 1.0 + aa / c
        if abs(c) < TINY:
            c = TINY
        d = 1.0 / d
        delta = d * c
        h *= delta
        if abs(delta - 1.0) < eps:
            return h
    raise ArithmeticError(
        f"the incomplete beta did not converge for a={a}, b={b}, x={x}")


def betainc_reg(a: float, b: float, x: float) -> float:
    """I_x(a, b), the regularized incomplete beta function."""
    if not 0.0 <= x <= 1.0:
        raise ValueError(f"x must lie in [0, 1]; got {x}")
    if x in (0.0, 1.0):
        return x
    front = math.exp(math.lgamma(a + b) - math.lgamma(a) - math.lgamma(b)
                     + a * math.log(x) + b * math.log1p(-x))
    # THE SYMMETRY IS NOT AN OPTIMISATION. The continued fraction converges
    # quickly only for x < (a+1)/(a+b+2); reflecting is what keeps it from
    # needing hundreds of terms in the other half.
    if x < (a + 1.0) / (a + b + 2.0):
        return front * _betacf(a, b, x) / a
    return 1.0 - front * _betacf(b, a, 1.0 - x) / b


def t_two_sided(t: float, df: float) -> float:
    """P(|T| > |t|) for Student's t with DF degrees of freedom."""
    if df <= 0:
        raise ValueError(f"df must be positive; got {df}")
    if not math.isfinite(t):
        return 0.0
    return betainc_reg(df / 2.0, 0.5, df / (df + t * t))


# ---------------------------------------------------------------------------
# drift, and the secular test that is the point of P-27
# ---------------------------------------------------------------------------


def drift(c):
    """Relative drift from the first sample, ABSOLUTE where that sample is 0.

    v1.8's rule, and it was right: a quantity whose initial value is zero - a
    cross-track angular-momentum component of an equatorial orbit, say - has no
    relative change to report, and dividing by it turns a healthy diagnostic
    into Inf or NaN.
    """
    c0 = c[0]
    if c0 == 0.0:
        return [x - c0 for x in c]
    return [(x - c0) / abs(c0) for x in c]


def secular(t, d):
    """Least-squares slope of D against T, and whether it differs from zero.

    A BOUNDED OSCILLATING drift is healthy; a SECULAR one means the wrong
    formulation or too coarse a step. The slope alone cannot say which, because
    a large slope on noisy data and a small slope on clean data can carry the
    same evidence - so the two-sided p-value of the usual t statistic on the
    slope travels with it.
    """
    n = len(t)
    if n != len(d):
        raise ValueError(f"t has {n} samples and d has {len(d)}")
    if n < 3:
        raise ValueError("a slope and its significance need at least 3 samples")
    tbar = sum(t) / n
    dbar = sum(d) / n
    stt = sum((x - tbar) ** 2 for x in t)
    if stt == 0.0:
        raise ValueError("every sample is at the same time; the slope is undefined")
    slope = sum((t[i] - tbar) * (d[i] - dbar) for i in range(n)) / stt
    intercept = dbar - slope * tbar
    resid = [d[i] - (intercept + slope * t[i]) for i in range(n)]
    sse = sum(r * r for r in resid)
    df = n - 2
    if sse == 0.0:
        # AN EXACT FIT. The slope is what it is with no residual to doubt it:
        # p = 0 when there is a slope, and 1 when there is not.
        return slope, (0.0 if slope != 0.0 else 1.0), 0.0
    se = math.sqrt(sse / df / stt)
    return slope, t_two_sided(slope / se, df), se


# ---------------------------------------------------------------------------
# geometry, and the growth exponent
# ---------------------------------------------------------------------------


def rtn(r, v):
    """The inertial -> RTN rotation whose ROWS are the triad. See frames.m."""
    rn = math.sqrt(sum(x * x for x in r))
    if rn == 0.0:
        raise ValueError("|r| is zero; the radial direction is undefined")
    rhat = [x / rn for x in r]
    h = [r[1] * v[2] - r[2] * v[1],
         r[2] * v[0] - r[0] * v[2],
         r[0] * v[1] - r[1] * v[0]]
    hn = math.sqrt(sum(x * x for x in h))
    if hn == 0.0:
        raise ValueError("r and v are parallel; the orbit normal is undefined")
    nhat = [x / hn for x in h]
    that = [nhat[1] * rhat[2] - nhat[2] * rhat[1],
            nhat[2] * rhat[0] - nhat[0] * rhat[2],
            nhat[0] * rhat[1] - nhat[1] * rhat[0]]
    return [rhat, that, nhat]


def growth_exponent(t, e):
    """The fitted p in |e| ~ t^p, from a straight line through log-log.

    THE DIAGNOSTIC THAT FOUND THE 930x DEFECT. Along-track error grows like t
    when the energy is right and like t^2 when it is drifting, so the exponent
    separates a large-but-honest error from a small-but-rotten one.
    """
    pairs = [(math.log(t[i]), math.log(e[i]))
             for i in range(len(t)) if t[i] > 0.0 and e[i] > 0.0]
    if len(pairs) < 3:
        raise ValueError("fewer than 3 samples are positive in both t and e")
    n = len(pairs)
    xbar = sum(p[0] for p in pairs) / n
    ybar = sum(p[1] for p in pairs) / n
    sxx = sum((p[0] - xbar) ** 2 for p in pairs)
    if sxx == 0.0:
        raise ValueError("every sample is at the same time")
    return sum((p[0] - xbar) * (p[1] - ybar) for p in pairs) / sxx
