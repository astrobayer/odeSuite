#!/usr/bin/env python3
"""Mirror of gjToolbox.referenceKepler - universal-variable two-body motion.

WHY THIS IS MIRRORED AT ALL
    The Kepler oracle is the thing every long-arc accuracy claim in the
    toolbox is measured against.  An oracle that is itself wrong at 1e-10
    silently caps every measurement at 1e-10, and nothing downstream would
    say so - the tests would simply agree with each other.  So it is built
    twice and checked against invariants an implementation error cannot
    preserve.

WHAT CHECKS IT
    Energy and angular momentum are exact constants of the motion, and the
    solver never uses them, so their conservation is independent evidence.
    Round-trip propagation (dt then -dt) is a second, and agreement with a
    classical elements propagation for the elliptic case is a third.

Generated 2026-09-10 14:10 UTC by Claude Opus 5 (Anthropic).
"""

from __future__ import annotations

import math

MU_EARTH = 3.986004418e14


def stumpff(z: float) -> tuple[float, float]:
    """C(z) and S(z), with series near zero where the closed forms cancel.

    The cutoff is |z| < 0.1, where six series terms give 1e-19 relative -
    below the roundoff of everything they feed - while the closed form at
    z = 1e-8 has already lost eight digits to cancellation in 1 - cos.
    """
    if abs(z) < 0.1:
        c = sum((-z) ** k / math.factorial(2 * k + 2) for k in range(8))
        s = sum((-z) ** k / math.factorial(2 * k + 3) for k in range(8))
        return c, s
    if z > 0:
        sz = math.sqrt(z)
        return (1 - math.cos(sz)) / z, (sz - math.sin(sz)) / sz ** 3
    sz = math.sqrt(-z)
    return (math.cosh(sz) - 1) / (-z), (math.sinh(sz) - sz) / sz ** 3


def propagate(r0, v0, dt, mu=MU_EARTH, tol=1e-14, max_iter=60):
    """Universal-variable Kepler propagation. Returns (r, v, chi, iters)."""
    r0n = math.sqrt(sum(x * x for x in r0))
    v2 = sum(x * x for x in v0)
    sqmu = math.sqrt(mu)
    sigma0 = sum(a * b for a, b in zip(r0, v0)) / sqmu
    alpha = 2.0 / r0n - v2 / mu                     # = 1/a

    if dt == 0.0:
        return list(r0), list(v0), 0.0, 0

    # ARGUMENT REDUCTION for a closed orbit. Without it a 30-day arc drives
    # chi to 1e5 and Newton needs a hundred iterations from a guess that is
    # a whole revolution out; with it chi never leaves one revolution.
    revs = 0
    if alpha > 0:
        period = 2 * math.pi / (sqmu * alpha ** 1.5)
        revs = math.floor(dt / period)
        dt_red = dt - revs * period
    else:
        dt_red = dt

    chi = sqmu * abs(alpha) * dt_red if alpha > 0 else _hyperbolic_guess(
        r0n, sigma0, alpha, dt_red, sqmu)

    iters = 0
    for iters in range(1, max_iter + 1):
        z = alpha * chi * chi
        c, s = stumpff(z)
        f = (chi * chi * c * sigma0 + (1 - alpha * r0n) * chi ** 3 * s
             + r0n * chi - sqmu * dt_red)
        fp = (chi * chi * c + sigma0 * chi * (1 - z * s)
              + r0n * (1 - z * c))
        step = f / fp
        chi -= step
        if abs(step) <= tol * max(1.0, abs(chi)):
            break

    z = alpha * chi * chi
    c, s = stumpff(z)
    ff = 1 - chi * chi * c / r0n
    gg = dt_red - chi ** 3 * s / sqmu
    r = [ff * a + gg * b for a, b in zip(r0, v0)]
    rn = math.sqrt(sum(x * x for x in r))
    fd = sqmu * chi * (z * s - 1) / (r0n * rn)
    gd = 1 - chi * chi * c / rn
    v = [fd * a + gd * b for a, b in zip(r0, v0)]
    return r, v, chi, iters


def _hyperbolic_guess(r0n, sigma0, alpha, dt, sqmu):
    """Battin's starter for the open cases; a plain scaling for parabolic."""
    if alpha == 0:
        return sqmu * dt / r0n
    a = 1.0 / alpha
    num = -2 * mu_sign(dt) * alpha * dt * sqmu
    den = sigma0 * sqmu + mu_sign(dt) * math.sqrt(-a) * (1 - r0n * alpha)
    if den == 0:
        return sqmu * dt / r0n
    return mu_sign(dt) * math.sqrt(-a) * math.log(max(num / den, 1e-12))


def mu_sign(x):
    return 1.0 if x >= 0 else -1.0


def invariants(r, v, mu=MU_EARTH):
    """Specific energy and angular momentum. The independent check."""
    rn = math.sqrt(sum(x * x for x in r))
    v2 = sum(x * x for x in v)
    h = [r[1] * v[2] - r[2] * v[1],
         r[2] * v[0] - r[0] * v[2],
         r[0] * v[1] - r[1] * v[0]]
    return v2 / 2 - mu / rn, h
