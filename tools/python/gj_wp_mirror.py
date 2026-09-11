#!/usr/bin/env python3
"""Mirror of the ANALYSIS half of gjToolbox.workPrecision.

WHAT IS MIRRORED, AND WHAT IS NOT
    A work-precision study has two halves.  One integrates - Gauss-Jackson,
    ode113 - and there is no second implementation of that in Python worth
    trusting, so it is not mirrored here.  The other half turns a scatter of
    (force evaluations, error) pairs into the two numbers a reader actually
    quotes: the work needed to reach a stated accuracy, and the slope of the
    curve.  That half is pure arithmetic on a short list, it decides what the
    documentation says, and a bug in it is SILENT - a wrong crossing point
    still looks like a plausible number.  So it is written here first and
    transcribed into MATLAB second (VALIDATION_GUIDE Part 8, Tier B).

THE ONE DESIGN DECISION WORTH READING
    A target the sweep never straddles has no answer, and there are two
    different ways not to straddle it: the coarsest setting already beat it,
    or the finest never reached it.  Those call for opposite responses from
    whoever reads the table - widen the sweep downward, or upward - so they
    are reported as different statuses rather than as one NaN.  Nothing here
    extrapolates: a work-precision curve bends at the roundoff floor, and an
    extrapolation across that bend is confidently wrong.

Generated 2026-09-11 by Claude (Anthropic).
"""

from __future__ import annotations

import math

# The statuses bracket_target can return.  They are strings and not codes
# because a code needs a table and a table is a second authority.
BRACKETED = "bracketed"
MET_AT_COARSEST = "met-at-coarsest"
NOT_REACHED = "not-reached"
INSUFFICIENT = "insufficient"


def usable(work, error):
    """The (work, error) pairs a log-log analysis can use, sorted by work.

    Drops any pair that is not finite and positive in BOTH coordinates: a
    failed configuration carries NaN, and an error of exactly zero has no
    logarithm.  Sorting is by work ascending, which is the direction the
    crossing walk below assumes.
    """
    pairs = [
        (float(w), float(e))
        for w, e in zip(work, error)
        if math.isfinite(w) and math.isfinite(e) and w > 0.0 and e > 0.0
    ]
    return sorted(pairs, key=lambda p: p[0])


def bracket_target(work, error, target):
    """Force evaluations at which the curve first reaches TARGET.

    Returns (evals, status).  Only ``bracketed`` carries a number; every
    other status returns NaN, paired with the word that says why.
    """
    if not (math.isfinite(target) and target > 0.0):
        raise ValueError("target must be finite and positive")
    pts = usable(work, error)
    if len(pts) < 2:
        return float("nan"), INSUFFICIENT
    if pts[0][1] <= target:
        return float("nan"), MET_AT_COARSEST
    for (w0, e0), (w1, e1) in zip(pts, pts[1:]):
        if e1 <= target < e0:
            if w1 == w0:
                # Two settings that cost the same and disagree on accuracy.
                # There is nothing to interpolate ALONG, and the crossing is
                # at that one work level.
                return w1, BRACKETED
            f = (math.log(target) - math.log(e0)) / (math.log(e1) - math.log(e0))
            return math.exp(math.log(w0) + f * (math.log(w1) - math.log(w0))), BRACKETED
    return float("nan"), NOT_REACHED


def efficiency_slope(work, error):
    """Least-squares slope of log10(error) against log10(work).

    Returns (slope, n).  Negative: more work, less error.  A curve that has
    reached its roundoff floor flattens, so a slope near zero is a statement
    about the sweep, not about the method.
    """
    pts = usable(work, error)
    n = len(pts)
    if n < 2:
        return float("nan"), n
    xs = [math.log10(w) for w, _ in pts]
    ys = [math.log10(e) for _, e in pts]
    xm = sum(xs) / n
    ym = sum(ys) / n
    sxx = sum((x - xm) ** 2 for x in xs)
    if sxx == 0.0:
        return float("nan"), n
    sxy = sum((x - xm) * (y - ym) for x, y in zip(xs, ys))
    return sxy / sxx, n


def crossover(workA, errorA, workB, errorB, targets):
    """Which of two methods is cheaper at each target, and by how much.

    Returns one tuple per target: (target, evalsA, evalsB, ratio).  The ratio
    is A over B where both are bracketed and NaN otherwise - a ratio against
    a number that does not exist is the kind of figure that gets quoted.
    """
    out = []
    for t in targets:
        a, sa = bracket_target(workA, errorA, t)
        b, sb = bracket_target(workB, errorB, t)
        ratio = a / b if (sa == BRACKETED and sb == BRACKETED and b > 0) else float("nan")
        out.append((t, a, b, ratio))
    return out
