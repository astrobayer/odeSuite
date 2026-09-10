#!/usr/bin/env python3
"""Mirror of the analytic gradients in gjToolbox.reference*.

WHY THESE, AND ONLY THESE
    A wrong analytic gradient is the defect this project fears most: it
    yields a plausible state transition matrix, a slowly converging least
    squares and a biased answer, with nothing anywhere that looks like a
    failure.  gjToolbox.Dynamics validates every supplied gradient eagerly
    against central differences, but the reference problems are what that
    validation is itself calibrated on, so they are checked here first.

    The check is the same one MATLAB will run - central differences - but
    run against an independently transcribed expression.  Two transcriptions
    of the same algebra agreeing to eight digits is weaker evidence than an
    exact oracle and stronger than either alone.

Generated 2026-09-10 14:10 UTC by Claude Opus 5 (Anthropic).
"""

from __future__ import annotations

import math

MU = 3.986004418e14
RE = 6378136.3
J2 = 1.0826359e-3


def _norm(r):
    return math.sqrt(sum(x * x for x in r))


def two_body_accel(r, mu=MU):
    rn = _norm(r)
    return [-mu * x / rn ** 3 for x in r]


def two_body_gradient(r, mu=MU):
    rn = _norm(r)
    return [[mu * (3 * r[i] * r[j] / rn ** 5 - (1.0 if i == j else 0.0)
                   / rn ** 3) for j in range(3)] for i in range(3)]


def j2_accel(r, mu=MU, re=RE, j2=J2):
    k = 1.5 * j2 * mu * re ** 2
    rn = _norm(r)
    r2 = rn * rn
    f = 5 * r[2] ** 2 / r2
    shape = [f - 1, f - 1, f - 3]
    return [-mu * r[i] / rn ** 3 + k / rn ** 5 * r[i] * shape[i]
            for i in range(3)]


def j2_gradient(r, mu=MU, re=RE, j2=J2):
    k = 1.5 * j2 * mu * re ** 2
    rn = _norm(r)
    r2 = rn * rn
    z = r[2]
    f = 5 * z * z / r2
    c = [f - 1, f - 1, f - 3]
    dfdr = [(-10 * z * z / r2 ** 2) * r[0],
            (-10 * z * z / r2 ** 2) * r[1],
            (10 * z / r2) - (10 * z * z / r2 ** 2) * r[2]]
    G = two_body_gradient(r, mu)
    out = [[G[i][j] for j in range(3)] for i in range(3)]
    for i in range(3):
        for j in range(3):
            term = (c[i] if i == j else 0.0)
            term += r[i] * dfdr[j]
            term += -5 * (r[i] * c[i]) * r[j] / r2
            out[i][j] += k / rn ** 5 * term
    return out


def central_difference(accel, r, scale=None):
    """da/dr by central differences, the same rule gjToolbox.Dynamics uses."""
    step = (2.220446049250313e-16) ** (1 / 3)
    n = len(r)
    base = scale if scale is not None else _norm(r) / n
    G = [[0.0] * n for _ in range(n)]
    for j in range(n):
        h = step * max(abs(r[j]), base)
        rp = list(r)
        rm = list(r)
        rp[j] += h
        rm[j] -= h
        ap = accel(rp)
        am = accel(rm)
        for i in range(n):
            G[i][j] = (ap[i] - am[i]) / (2 * h)
    return G


def relative_error(a, b):
    num = math.sqrt(sum((a[i][j] - b[i][j]) ** 2
                        for i in range(len(a)) for j in range(len(a[0]))))
    den = math.sqrt(sum(b[i][j] ** 2
                        for i in range(len(b)) for j in range(len(b[0]))))
    return num / max(den, 1e-300)
