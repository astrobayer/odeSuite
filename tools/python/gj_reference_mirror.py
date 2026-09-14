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


# ===========================================================================
# The eager gradient check of gjToolbox.Dynamics, and its noise floor.
#
# WHY IT IS MIRRORED AT ALL.  The check is an instrument, and issue #29 is
# the report that the instrument measured itself: for a force model whose
# only velocity dependence is relativistic, the central difference of da/dv
# is noisier than da/dv is large, so no relative bound can describe the
# agreement.  The criterion that replaces it is arithmetic, and Tier B can
# measure arithmetic before MATLAB ever sees it.
# ===========================================================================
EPS = 2.220446049250313e-16
NOISE_FACTOR = 4


def _fro(M):
    return math.sqrt(sum(x * x for row in M for x in row))


def _noise_floor(a_plus, a_minus, steps):
    """The roundoff of the difference quotient, in the block's own units.

    Each evaluation carries at least the rounding of its own result,
    eps * |A|; the subtraction cannot recover it; dividing by 2h amplifies
    it by 1 / (2h).  Measured from the accelerations that were actually
    differenced - the same rule gjToolbox.Dynamics.centralDifference uses.
    """
    n = len(steps)
    return _fro([[EPS * max(abs(a_plus[i][j]), abs(a_minus[i][j]))
                  / (2 * steps[j]) for j in range(n)]
                 for i in range(len(a_plus))])


def central_difference_blocks(accel, r, v):
    """Gr, Gv and their noise floors, exactly as Dynamics computes them.

    ACCEL takes (r, v) and returns a list of n accelerations.  Returns
    (Fr, Fv, floor_r, floor_v).
    """
    step = EPS ** (1 / 3)
    n = len(r)
    hr = [step * max(abs(r[j]), _norm(r) / n) for j in range(n)]
    hv = [step * max(abs(v[j]), _norm(v) / n) for j in range(n)]

    def block(x, h, plug):
        plus, minus = [], []
        for j in range(n):
            xp, xm = list(x), list(x)
            xp[j] += h[j]
            xm[j] -= h[j]
            plus.append(accel(*plug(xp)))
            minus.append(accel(*plug(xm)))
        # plus[j][i] is column j, row i; transpose into the block layout
        ap = [[plus[j][i] for j in range(n)] for i in range(n)]
        am = [[minus[j][i] for j in range(n)] for i in range(n)]
        G = [[(ap[i][j] - am[i][j]) / (2 * h[j]) for j in range(n)]
             for i in range(n)]
        return G, _noise_floor(ap, am, h)

    Fr, floor_r = block(r, hr, lambda x: (x, v))
    Fv, floor_v = block(v, hv, lambda x: (r, x))
    return Fr, Fv, floor_r, floor_v


def gradient_accepted(analytic, numeric, tol, noise_floor,
                      factor=NOISE_FACTOR):
    """The criterion of decision D-102: relative allowance plus the floor."""
    err = _fro([[analytic[i][j] - numeric[i][j] for j in range(len(numeric[0]))]
                for i in range(len(numeric))])
    return err <= tol * _fro(numeric) + factor * noise_floor
