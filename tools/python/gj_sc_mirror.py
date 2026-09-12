#!/usr/bin/env python3
"""Mirror of the NON-SUMMED (Stormer-Cowell ordinate) stepper.

WHY THIS EXISTS
    The central claim of the odeSuite redesign is that the DOUBLY SUMMED
    Gauss-Jackson recursion has no secular energy drift where the ordinate
    form - what v1.8 shipped as its default - does.  Until a non-summed
    integrator actually runs, that claim is asserted against nothing.  This
    is where it is measured, before MATLAB transcribes it (Tier B).

WHAT IT STEPS
    The classical Stormer-Cowell predictor-corrector, on the SHIPPED ordinate
    rows of coeffData:

        predictor   v* = v_n + h   (bOrdPredict . W_n)
                    r* = r_n + h v_n + h^2 (aOrdPredict . W_n)
        corrector   v_(n+1) = v_n + h   (bOrdCorrect . W_(n+1))
                    r_(n+1) = r_n + h v_n + h^2 (aOrdCorrect . W_(n+1))

    The velocity rows are the classical Adams-Bashforth and Adams-Moulton
    coefficients; the position rows are their twice-integrated twins.  The
    startup is SHARED with the summed kernel, so the two formulations begin
    from the same state and differ only in how they step.

A SHORTCUT THAT DOES NOT WORK, RECORDED SO IT IS NOT RETRIED (decision D-85)
    It is tempting to avoid new coefficients entirely: difference the summed
    corrector against node n, eliminate the running sums, and step with

        base_v = v_n + h (a_n/2 - b_c . W_n)
        base_r = r_n + h * base_v - h^2 a_c . W_n

    That rearrangement is exact in the mathematics and FALSE in a PECE
    implementation.  The corrector is evaluated against a window ending in
    the PREDICTED-state acceleration, and the window is then refreshed with
    the CORRECTED-state one, so the invariant it rests on -
    v_n = h (s_n + b_c . W_n) against the STORED window - is wrong by about
    6e-08 m/s per step.  Measured: agreement holds for one step at 2.3e-10 m
    and breaks at the second at 5.1e-06 m.  An earlier version of this file
    implemented that shortcut; it shipped once, unreferenced and untested,
    and is replaced here.

WHAT THE DIFFERENCE ACTUALLY IS
    Both forms have the same ORDER and different error constants, so they do
    NOT agree to roundoff over a short arc - they differ at truncation, and
    their difference converges at the method order (D-86).  What separates
    them over a long arc is arithmetic: the summed form carries S as the
    primitive in a compensated accumulator, so roundoff enters at the scale
    of the per-step increment, while the ordinate form re-forms the same
    quantity from r_n every step, whose magnitude is the orbit radius.

Generated 2026-09-12 by Claude (Anthropic).
"""

from __future__ import annotations

import gj_kernel_mirror as K


def seed(st):
    """(r, v) at the startup's top node, reconstructed from the sums.

    Exact: the corrector relation evaluated at the node the startup
    converged on, so the ordinate run begins from the state the summed run
    is already at and the two are comparable from the first step.
    """
    C, n, h, W = st.C, st.n, st.h, st.window
    sHalf, S = st.sHalf.value(), st.S.value()
    s = [sHalf[i] + W[-1][i] / 2 for i in range(n)]
    v = [h * (s[i] + K._dot(C["bCorrect"], W, i)) for i in range(n)]
    r = [h * h * (S[i] + K._dot(C["aCorrect"], W, i)) for i in range(n)]
    return r, v


class ScState:
    """The ordinate form's working state: a window, r and v. NO sums.

    The absence is the point: there is no S to accumulate, so there is
    nothing to compensate, and the roundoff has nowhere to cancel.
    """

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
    """One ordinate-form PECE step. Returns (r, v, a)."""
    C, n, h = st.C, st.n, st.h
    W = st.window
    r_n, v_n = st.r, st.v

    r = [r_n[i] + h * v_n[i] + h * h * K._dot(C["aOrdPredict"], W, i)
         for i in range(n)]
    v = [v_n[i] + h * K._dot(C["bOrdPredict"], W, i) for i in range(n)]

    node = st.node + 1
    t = st.time(node)
    a = accel(t, r, v)
    st.evals += 1

    for _ in range(corrector_iters):
        W2 = W[1:] + [a]
        r = [r_n[i] + h * v_n[i] + h * h * K._dot(C["aOrdCorrect"], W2, i)
             for i in range(n)]
        v = [v_n[i] + h * K._dot(C["bOrdCorrect"], W2, i) for i in range(n)]
        a = accel(t, r, v)
        st.evals += 1

    st.window = W[1:] + [a]
    st.node = node
    st.r, st.v = r, v
    return r, v, a


def integrate(accel, order, t0, r0, v0, h, n_steps, mode="centred",
              corrector_iters=1, compensated=True, keep=False):
    """Shared startup, then ordinate-form steps to node n_steps.

    COMPENSATED APPLIES ONLY TO THE STARTUP: the ordinate form has no
    running sum to compensate, which is exactly what is being measured.
    """
    st0, diag = K.startup(accel, order, t0, r0, v0, h, mode,
                          compensated=compensated)
    st = ScState(st0)
    history = []
    r, v = st.r, st.v
    for _ in range(max(n_steps - st.node, 0)):
        r, v, _ = sc_step(accel, st, corrector_iters)
        if keep:
            history.append((st.time(st.node), list(r), list(v)))
    diag = dict(diag)
    diag["evals"] = st.evals
    diag["steps"] = max(n_steps - st0.node, 0)
    return r, v, st, diag, history
