#!/usr/bin/env python3
"""Mirror of the NON-SUMMED (Stormer-Cowell ordinate) stepper.

WHY THIS EXISTS
    The central claim of the odeSuite redesign is that the DOUBLY SUMMED
    Gauss-Jackson recursion has no secular energy drift where the ordinate
    form - what v1.8 shipped as its default - does.  Until there is a
    running non-summed integrator to compare against, that claim is asserted
    against nothing.  This mirror is where the claim is first measured, and
    where the algebra is checked, before any MATLAB is written (Tier B).

THE ALGEBRA, AND WHY ONLY THE RECURSION DIFFERS
    Write W_n for the acceleration window ending at a_n, and b_c, a_c for the
    shipped corrector rows.  The summed corrector is

        r_{n+1} = h^2 (S_{n+1} + a_c . W_{n+1})
        v_{n+1} = h   (s_{n+1} + b_c . W_{n+1}),   s_{n+1} = sHalf_{n+1} + a_{n+1}/2

    Differencing against node n and eliminating the running sums through
    v_n = h (s_n + b_c . W_n) and r_n = h^2 (S_n + a_c . W_n) gives

        base_v = v_n + h (a_n/2 - b_c . W_n)          ( = h * sHalf_{n+1} )
        base_r = r_n + h * base_v - h^2 a_c . W_n     ( = h^2 * S_{n+1}   )

    so that r_{n+1} = base_r + h^2 a_c . W_{n+1} and
    v_{n+1} = base_v + h (a_{n+1}/2 + b_c . W_{n+1}) - the SAME coefficient
    rows, the same predictor rows, and no second table anywhere.

    THE DIFFERENCE IS ARITHMETIC, NOT MATHEMATICS.  The summed form carries
    S as the primitive and accumulates it in a compensated accumulator, so
    roundoff enters at the scale of the per-step INCREMENT.  The ordinate
    form reconstructs the same S every step out of r_n, whose magnitude is
    the orbit radius - about 7e6 m for LEO - so roundoff enters at that
    scale instead and does not cancel.  Over tens of thousands of steps the
    difference is a secular drift in one and not the other.  That is the
    whole of the finding, and it is why this file shares gj_kernel_mirror's
    tables and startup rather than owning any of its own.

Generated 2026-09-11 by Claude (Anthropic).
"""

from __future__ import annotations

import math

import gj_kernel_mirror as K


def seed(st):
    """(r, v) at the startup's top node, reconstructed from the sums.

    Exact: it is the corrector relation evaluated at the node the startup
    converged on, so the ordinate run begins from the same state the summed
    run is already at, and the two are comparable from the first step.
    """
    C, n, h = st.C, st.n, st.h
    W = st.window
    sHalf = st.sHalf.value()
    S = st.S.value()
    s = [sHalf[i] + W[-1][i] / 2 for i in range(n)]
    v = [h * (s[i] + K._dot(C["bCorrect"], W, i)) for i in range(n)]
    r = [h * h * (S[i] + K._dot(C["aCorrect"], W, i)) for i in range(n)]
    return r, v


class ScState:
    """The ordinate form's working state: a window, and r and v. No sums."""

    def __init__(self, st):
        self.C = st.C
        self.n = st.n
        self.h = st.h
        self.t0 = st.t0
        self.node = st.node
        self.window = [list(w) for w in st.window]
        self.r, self.v = seed(st)
        self.evals = st.evals

    def time(self, node):
        return self.t0 + node * self.h


def sc_step(accel, st, corrector_iters=1):
    """One ordinate-form predictor-corrector step."""
    C, n, h = st.C, st.n, st.h
    W = st.window
    a_n = W[-1]

    base_v = [st.v[i] + h * (a_n[i] / 2 - K._dot(C["bCorrect"], W, i))
              for i in range(n)]
    base_r = [st.r[i] + h * base_v[i] - h * h * K._dot(C["aCorrect"], W, i)
              for i in range(n)]

    r = [base_r[i] + h * h * K._dot(C["aPredict"], W, i) for i in range(n)]
    v = [base_v[i] + h * K._dot(C["bPredictStep"], W, i) for i in range(n)]

    node = st.node + 1
    t = st.time(node)
    a = accel(t, r, v)
    st.evals += 1

    for _ in range(corrector_iters):
        W2 = W[1:] + [a]
        r = [base_r[i] + h * h * K._dot(C["aCorrect"], W2, i)
             for i in range(n)]
        v = [base_v[i] + h * (a[i] / 2 + K._dot(C["bCorrect"], W2, i))
             for i in range(n)]
        a = accel(t, r, v)
        st.evals += 1

    st.window = W[1:] + [a]
    st.node = node
    st.r, st.v = r, v
    return r, v, a


def integrate(accel, order, t0, r0, v0, h, n_steps, mode="centred",
              corrector_iters=1, compensated=True, keep=False):
    """Startup (shared) then ordinate-form steps to node n_steps.

    COMPENSATED APPLIES ONLY TO THE STARTUP here: the ordinate form has no
    running sum to compensate, which is the point.
    """
    st0, diag = K.startup(accel, order, t0, r0, v0, h, mode,
                          compensated=compensated)
    st = ScState(st0)
    history = []
    remaining = n_steps - st.node
    r, v = st.r, st.v
    for _ in range(max(remaining, 0)):
        r, v, _ = sc_step(accel, st, corrector_iters)
        if keep:
            history.append((st.time(st.node), list(r), list(v)))
    diag = dict(diag)
    diag["evals"] = st.evals
    diag["steps"] = max(remaining, 0)
    return r, v, st, diag, history
