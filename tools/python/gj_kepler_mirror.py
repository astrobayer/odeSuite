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

import decimal
import math
from decimal import Decimal as D

MU_EARTH = 3.986004418e14
# pi to 50 digits, for the 40-digit period (decision D-270).
PI = D("3.1415926535897932384626433832795028841971693993751")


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


# The dimensionless |alpha * r0n| below which an orbit is treated as
# parabolic, and the relative Newton step below which stagnation counts as
# convergence. Both are documented where they are used.
NEAR_PARABOLIC = 1e-8
STALL = 1e-10


def propagate(r0, v0, dt, mu=MU_EARTH, tol=1e-14, max_iter=60):
    """Universal-variable Kepler propagation. Returns (r, v, chi, iters)."""
    if not (math.isfinite(mu) and mu > 0):
        # The MATLAB raises gjToolbox:reference:mu here (decision D-269).
        raise ValueError(f"mu must be positive and finite; got {mu}")
    sqmu = math.sqrt(mu)
    sigma0 = sum(a * b for a, b in zip(r0, v0)) / sqmu
    # ALPHA AND THE PERIOD IN 40-DIGIT DECIMAL (decision D-270). Their
    # rounding grows with the arc - in plain double it put the one-day LEO
    # state 2.6e-7 m off. The MATLAB uses double-double; this is a
    # different route to the same precision, from the same exact doubles.
    ctx = decimal.Context(prec=40)
    r0n_d = ctx.sqrt(_dot40(ctx, r0, r0))
    v2_d = _dot40(ctx, v0, v0)
    alpha_d = ctx.subtract(ctx.divide(D(2), r0n_d), ctx.divide(v2_d, D(mu)))
    r0n = float(r0n_d)
    alpha = float(alpha_d)                          # = 1/a

    if dt == 0.0:
        return list(r0), list(v0), 0.0, 0

    # WHICH CONIC THIS IS, DECIDED ON A DIMENSIONLESS NUMBER. alpha has
    # units of 1/length, so "alpha > 0" is a test against a scale the
    # problem never supplied; alpha * r0n is the shape itself. A parabola
    # has alpha = 0 in algebra and something near 1e-24 in a double, and
    # the closed branch then computes a period of 1e30 s and an initial
    # guess of essentially zero - which is how a parabolic round trip came
    # back 4e5 relative out while every other eccentricity was at 1e-13.
    shape = alpha * r0n
    closed = shape > NEAR_PARABOLIC
    parabolic = abs(shape) <= NEAR_PARABOLIC

    # ARGUMENT REDUCTION for a closed orbit. Without it a 30-day arc drives
    # chi to 1e5 and Newton needs a hundred iterations from a guess that is
    # a whole revolution out; with it chi never leaves one revolution.
    revs = 0
    dt_red = dt
    dt_red_d = D(dt)
    if closed:
        period_d = ctx.divide(
            ctx.multiply(D(2), PI),
            ctx.multiply(ctx.sqrt(D(mu)),
                         ctx.multiply(alpha_d, ctx.sqrt(alpha_d))))
        period = float(period_d)
        # TO THE NEAREST WHOLE PERIOD, half away from zero as MATLAB's
        # ROUND does. FLOOR sent a small negative dt almost a full
        # revolution round, and g then cancelled two terms of size P
        # (decision D-266).
        x = dt / period
        revs = math.copysign(math.floor(abs(x) + 0.5), x)
        dt_red_d = ctx.subtract(D(dt), ctx.multiply(D(revs), period_d))
        dt_red = float(dt_red_d)

    if closed:
        chi = sqmu * abs(alpha) * dt_red
    elif parabolic:
        chi = sqmu * dt_red / r0n
    else:
        chi = _hyperbolic_guess(r0n, sigma0, alpha, dt_red, sqmu)

    # A BRACKET for the whole iteration (decision D-267). The residual is
    # strictly increasing (derivative |r|), so a Newton step that leaves
    # the interval known to hold the root is replaced by bisection. One
    # revolution, chi = +-2 pi/sqrt(alpha), brackets a closed orbit's root
    # once |dt_red| <= P/2; an open orbit's root has the sign of dt_red.
    if closed:
        lo = -2 * math.pi / math.sqrt(alpha)
        hi = -lo
    elif dt_red > 0:
        lo, hi = 0.0, math.inf
    else:
        lo, hi = -math.inf, 0.0
    if not lo < chi < hi:
        chi = sqmu * dt_red / r0n

    iters = 0
    prev = math.inf
    converged = False
    for iters in range(1, max_iter + 1):
        z = alpha * chi * chi
        c, s = stumpff(z)
        f = (chi * chi * c * sigma0 + (1 - alpha * r0n) * chi ** 3 * s
             + r0n * chi - sqmu * dt_red)
        fp = (chi * chi * c + sigma0 * chi * (1 - z * s)
              + r0n * (1 - z * c))
        if f < 0:
            lo = chi
        elif f > 0:
            hi = chi
        nxt = chi - f / fp
        if not lo <= nxt <= hi:
            # Ends included: a converged sub-ulp step lands on one.
            nxt = 0.5 * (lo + hi)
        step = chi - nxt
        chi = nxt
        rel = abs(step) / max(1.0, abs(chi))
        if rel <= tol:
            converged = True
            break
        # STAGNATION IS CONVERGENCE, ONCE THE STEP IS ALREADY SMALL. The
        # residual is a difference of terms of size sqrt(mu)*dt, so how
        # finely chi can be resolved depends on the conditioning of that
        # cancellation - and on a hyperbolic arc run backwards it settles
        # about three ulp of chi above the requested 1e-14, where Newton
        # stops making progress. Demanding more is demanding what the
        # arithmetic does not have. The STALL guard keeps this from
        # accepting a transient non-monotone step far from the root.
        if iters >= 3 and abs(step) >= prev and rel <= STALL:
            converged = True
            break
        prev = abs(step)
    if not converged:
        raise RuntimeError(
            f"universal anomaly did not converge at dt = {dt}: "
            f"last relative Newton step {rel:.3g}")

    if closed:
        # A CLOSED CONIC IS FINISHED IN 40 DIGITS (decision D-308): Newton
        # on the universal Kepler equation from the double chi, then the
        # Lagrange coefficients, rounded once. The MATLAB does this in
        # double-double; this is a different route to the same precision.
        r, v, chi = _finish40(ctx, r0, v0, mu, alpha_d, r0n_d, dt_red_d, chi)
        return r, v, chi, iters

    z = alpha * chi * chi
    c, s = stumpff(z)
    ff = 1 - chi * chi * c / r0n
    # g without the subtraction: Kepler's equation substituted for
    # sqrt(mu) dt_red removes the chi^3 S term exactly (decision D-266).
    w = _one_minus_zs(z, s)
    gg = (sigma0 * chi * chi * c + r0n * chi * w) / sqmu
    r = [ff * a + gg * b for a, b in zip(r0, v0)]
    rn = math.sqrt(sum(x * x for x in r))
    fd = -sqmu * chi * w / (r0n * rn)
    gd = 1 - chi * chi * c / rn
    v = [fd * a + gd * b for a, b in zip(r0, v0)]
    return r, v, chi, iters


def _finish40(ctx, r0, v0, mu, alpha_d, r0n_d, dt_red_d, chi):
    """The closed conic at a reduced time in 40-digit decimal (D-308).
    Every operator below runs in CTX, not the default 28-digit context."""
    with decimal.localcontext(ctx):
        return _finish40_in(ctx, r0, v0, mu, alpha_d, r0n_d, dt_red_d, chi)


def _finish40_in(ctx, r0, v0, mu, alpha_d, r0n_d, dt_red_d, chi):
    """Body of _finish40, inside the 40-digit context."""
    r0d = [D(x) for x in r0]
    v0d = [D(x) for x in v0]
    sqmu = ctx.sqrt(D(mu))
    sigma0 = ctx.divide(_dot40(ctx, r0, v0), sqmu)
    one_ar = ctx.subtract(D(1), ctx.multiply(alpha_d, r0n_d))
    x = D(chi)
    for _ in range(3):
        c, s = _stumpff40(ctx, ctx.multiply(alpha_d, x * x))
        z = ctx.multiply(alpha_d, x * x)
        f = (x * x * c * sigma0 + one_ar * x * x * x * s + r0n_d * x
             - sqmu * dt_red_d)
        fp = (x * x * c + sigma0 * x * (1 - z * s) + r0n_d * (1 - z * c))
        x = ctx.subtract(x, ctx.divide(f, fp))
    z = ctx.multiply(alpha_d, x * x)
    c, s = _stumpff40(ctx, z)
    w = 1 - z * s
    ff = 1 - x * x * c / r0n_d
    gg = (sigma0 * x * x * c + r0n_d * x * w) / sqmu
    r = [ff * a + gg * b for a, b in zip(r0d, v0d)]
    rn = ctx.sqrt(sum(e * e for e in r))
    fd = -sqmu * x * w / (r0n_d * rn)
    gd = 1 - x * x * c / rn
    v = [fd * a + gd * b for a, b in zip(r0d, v0d)]
    return [float(e) for e in r], [float(e) for e in v], float(x)


def _stumpff40(ctx, z):
    """C(z) and S(z) by their series in the context's precision; the
    reduction keeps |z| <= pi^2, where 30 terms are below 1e-50."""
    c = D(0)
    s = D(0)
    fact2 = D(2)                         # (2k + 2)!
    fact3 = D(6)                         # (2k + 3)!
    power = D(1)
    for k in range(30):
        c += ctx.divide(power, fact2)
        s += ctx.divide(power, fact3)
        power = ctx.multiply(power, -z)
        fact2 = fact2 * (2 * k + 3) * (2 * k + 4)
        fact3 = fact3 * (2 * k + 4) * (2 * k + 5)
    return c, s


def _one_minus_zs(z, s):
    """1 - z S(z) without the subtraction where the closed form exists:
    sin(sqrt z)/sqrt z, which 1 - z S cancels to at half a revolution
    (decision D-270)."""
    if abs(z) < 0.1:
        return 1 - z * s
    if z > 0:
        return math.sin(math.sqrt(z)) / math.sqrt(z)
    return math.sinh(math.sqrt(-z)) / math.sqrt(-z)


def _dot40(ctx, a, b):
    """a.b in the context's precision, from the exact decimal values."""
    s = D(0)
    for x, y in zip(a, b):
        s = ctx.add(s, ctx.multiply(D(x), D(y)))
    return s


def _hyperbolic_guess(r0n, sigma0, alpha, dt, sqmu):
    """Battin's starter for the open cases; a plain scaling for parabolic."""
    if alpha == 0:
        return sqmu * dt / r0n
    a = 1.0 / alpha
    # Vallado's numerator and denominator, both divided by sqrt(mu), so
    # both are in m^(1/2) and the r0.v0 term is sigma0, not
    # sigma0*sqrt(mu) (decision D-268). Same expression as the MATLAB.
    num = -2 * alpha * dt * sqmu
    den = sigma0 + mu_sign(dt) * math.sqrt(-a) * (1 - r0n * alpha)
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
