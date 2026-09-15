#!/usr/bin/env python3
"""Mirror of the NUMERICAL core of gjToolbox.Grid.

WHAT IS MIRRORED, AND WHAT IS NOT
    The two-product, the index inversion and the incommensurate-span rule
    are arithmetic, and arithmetic is what a Tier-B session has to validate
    before MATLAB sees it.  Everything else in Grid is datetime plumbing -
    time zones, leap seconds, MJD - which Python cannot mirror faithfully
    and which no mirror would make safer.  Those are covered by tGrid on the
    MATLAB tier, and the split is deliberate rather than a gap: a mirror
    that pretended to model MATLAB's datetime would be a second wrong
    implementation.

    The exactness reference is ``fractions.Fraction``, which is what makes
    this more than a transcription: MATLAB cannot form the true product of
    two doubles, and Python can.

Generated 2026-09-10 12:40 UTC by Claude Opus 5 (Anthropic).
"""

from __future__ import annotations

from fractions import Fraction as F

SPLIT = 134217729.0                                  # 2^27 + 1


def two_product(a: float, b: float) -> tuple[float, float]:
    """Dekker's two-product: fl(a*b) and the exact residual."""
    p = a * b
    a_hi = SPLIT * a
    a_hi = a_hi - (a_hi - a)
    a_lo = a - a_hi
    b_hi = SPLIT * b
    b_hi = b_hi - (b_hi - b)
    b_lo = b - b_hi
    e = ((a_hi * b_hi - p) + a_hi * b_lo + a_lo * b_hi) + a_lo * b_lo
    return p, e


def exact_product(a: float, b: float) -> tuple[float, float]:
    """The same pair, from arbitrary-precision rationals. The ORACLE."""
    exact = F(a) * F(b)
    p = float(exact)
    e = float(exact - F(p))
    return p, e


def index_of(t: float, t_lo: float, h: float) -> float:
    """Invert two_product: the index of an offset, fractional in general."""
    k0 = round(t / h)
    p, p_lo = two_product(float(k0), h)
    residual = (t - p) + (t_lo - p_lo)
    return k0 + residual / h


def two_sum(a: float, b: float) -> tuple[float, float]:
    """Knuth's two-sum: fl(a+b) and the exact residual, for any a and b."""
    s = a + b
    bb = s - a
    e = (a - (s - bb)) + (b - bb)
    return s, e


def offset(origin: float, k: float, h: float) -> tuple[float, float]:
    """Node K on the caller's axis, ORIGIN + K*H, as a two-part pair (D-159).

    The two-product first, then a two-sum with the origin: the high part is
    fl(origin + fl(k*h)), which is what a C kernel evaluating t0 + node*h
    computes, and the low part carries both residuals.
    """
    p, p_lo = two_product(float(k), h)
    t, s_lo = two_sum(origin, p)
    return t, s_lo + p_lo


def index_on_axis(t: float, t_lo: float, origin: float, h: float) -> float:
    """Invert offset: the index of a time on the axis, fractional in general."""
    d, d_lo = two_sum(t, -origin)
    return index_of(d, d_lo + t_lo, h)


def steps_in_span(h: float, tspan: tuple[float, float]):
    """N, or the reason it does not exist. Mirrors Grid.stepsInSpan."""
    width = tspan[1] - tspan[0]
    if width == 0 or width != width or abs(width) == float("inf"):
        return None, "span must be finite and nonzero"
    if (width > 0) != (h > 0):
        return None, "step and span run in opposite directions"
    ratio = width / h
    n = round(ratio)
    if n < 1 or abs(ratio - n) > 1e-9 * max(1.0, abs(ratio)):
        n_lo = max(int(ratio // 1), 1)
        n_hi = max(-int(-ratio // 1), n_lo + 1)
        return None, (width / n_lo, n_lo, width / n_hi, n_hi)
    return n, None
