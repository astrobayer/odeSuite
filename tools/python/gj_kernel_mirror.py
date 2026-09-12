#!/usr/bin/env python3
"""Mirror of the Gauss-Jackson kernels: startup, step, interpolant, LTE.

WHY THIS EXISTS
    The authoring sessions are Tier B and cannot run MATLAB, and L4 is the
    level whose claims are all numerical: polynomial exactness, order of
    convergence, reversibility, non-secular energy drift, exact
    force-evaluation counts.  Every one of those is measured here first, so
    that the MATLAB code is a transcription of something already shown to
    work rather than a hypothesis.

    It is deliberately NOT a performance mirror.  Interpreter overhead per
    step is a MATLAB question and this file says nothing about it.

THE FORMULATION, settled and shared with the MATLAB kernels
    The summed relations are v_n = h(s_n + b(n).A) and r_n = h^2(S_n +
    a(n).A) with s_n - s_(n-1) = (a_(n-1) + a_n)/2 and
    S_n - S_(n-1) = s_(n-1) + a_(n-1)/2.

    Carrying s directly would put a_(n+1) inside the accumulator, so the
    compensated state is sHalf = s_n - a_n/2, which advances as
    sHalf_(n+1) = sHalf_n + a_n and depends on nothing the predictor does
    not have.  Then S_(n+1) = S_n + sHalf_(n+1), the predictor uses the
    bPredictStep row, and the corrector recovers s_(n+1) = sHalf_(n+1) +
    a_(n+1)/2 once the new acceleration exists.

Generated 2026-09-10 16:40 UTC by Claude Opus 5 (Anthropic).
"""

from __future__ import annotations

import math

import coeff_reference as CR

EPS = 2.220446049250313e-16


def neumaier_add(total, comp, value):
    """One Neumaier accumulate. Returns the new (total, compensation).

    Neumaier rather than Kahan: Kahan loses the correction when |value| is
    LARGER than |total|, which for a running sum that starts near zero is
    every early step.
    """
    t = total + value
    if abs(total) >= abs(value):
        comp += (total - t) + value
    else:
        comp += (value - t) + total
    return t, comp


class Compensated:
    """A vector Neumaier accumulator, one component per state component."""

    def __init__(self, values):
        self.total = list(values)
        self.comp = [0.0] * len(values)

    def add(self, delta):
        for i, d in enumerate(delta):
            self.total[i], self.comp[i] = neumaier_add(
                self.total[i], self.comp[i], d)

    def value(self):
        return [t + c for t, c in zip(self.total, self.comp)]


class NaiveSum:
    """The same accumulator without compensation. The control, not the code."""

    def __init__(self, values):
        self.total = list(values)

    def add(self, delta):
        self.total = [t + d for t, d in zip(self.total, delta)]

    def value(self):
        return list(self.total)


_TABLES = {}


def tables(order):
    """The shipped doubles for one order."""
    if order not in _TABLES:
        T = CR.tables(order)
        C = {"order": order, "half": T["half"], "M": T["M"],
             "nodes": T["nodes"]}
        for name in ("bSummed", "aSummed", "interpB", "interpA"):
            C[name] = [[float(x) for x in row] for row in T[name]]
        for name in ("bPredict", "bPredictStep", "aPredict", "bCorrect",
                     "aCorrect", "bOrdPredict", "aOrdPredict", "bOrdCorrect",
                     "aOrdCorrect"):
            C[name] = [float(x) for x in T[name]]
        C["errorConst"] = {k: float(v) for k, v in T["errorConst"].items()}
        _TABLES[order] = C
    return _TABLES[order]


def _dot(row, window, comp):
    return math.fsum(row[i] * window[i][comp] for i in range(len(row)))


def rk4_seed(accel, t0, r0, v0, h, steps):
    """A fixed-step RK4 starter. Refined by the iteration, never trusted.

    Its four evaluations per step ARE force evaluations and ARE counted
    (rule R6). The first version of this mirror counted only the iteration
    and reported a startup of 54 where the true figure is 86 - which is the
    kind of accounting error that makes a performance claim quietly wrong.
    """
    out = [(t0, list(r0), list(v0))]
    t, r, v = t0, list(r0), list(v0)
    n = len(r0)
    for _ in range(steps):
        k1v = accel(t, r, v)
        k1r = list(v)
        k2r = [v[i] + h / 2 * k1v[i] for i in range(n)]
        k2v = accel(t + h / 2, [r[i] + h / 2 * k1r[i] for i in range(n)], k2r)
        k3r = [v[i] + h / 2 * k2v[i] for i in range(n)]
        k3v = accel(t + h / 2, [r[i] + h / 2 * k2r[i] for i in range(n)], k3r)
        k4r = [v[i] + h * k3v[i] for i in range(n)]
        k4v = accel(t + h, [r[i] + h * k3r[i] for i in range(n)], k4r)
        r = [r[i] + h / 6 * (k1r[i] + 2 * k2r[i] + 2 * k3r[i] + k4r[i])
             for i in range(n)]
        v = [v[i] + h / 6 * (k1v[i] + 2 * k2v[i] + 2 * k3v[i] + k4v[i])
             for i in range(n)]
        t += h
        out.append((t, r, v))
    return out


class State:
    """The kernel's working state: a ring of accelerations and two sums."""

    def __init__(self, order, n, node, window, s_half, S, t0, h,
                 compensated=True):
        self.C = tables(order)
        self.n = n
        self.node = node                 # absolute index of the NEWEST node
        self.window = [list(w) for w in window]   # M entries, oldest first
        acc = Compensated if compensated else NaiveSum
        self.sHalf = acc(s_half)
        self.S = acc(S)
        self.t0 = t0
        self.h = h
        self.evals = 0

    def time(self, node):
        return self.t0 + node * self.h


def startup(accel, order, t0, r0, v0, h, mode="centred", tol=None,
            max_iter=12, compensated=True):
    """Seed the difference table and the sums, self-consistently."""
    C = tables(order)
    M = C["M"]
    n = len(r0)
    if tol is None:
        tol = 8 * EPS

    if mode == "centred":
        offsets = list(C["nodes"])
    elif mode == "onesided":
        offsets = list(range(0, M))
    else:
        raise ValueError(f"unknown startup mode {mode!r}")

    states = {0: (list(r0), list(v0))}
    forward = [k for k in offsets if k > 0]
    backward = [k for k in offsets if k < 0]
    if forward:
        seq = rk4_seed(accel, t0, r0, v0, h, max(forward))
        for k in forward:
            states[k] = (seq[k][1], seq[k][2])
    if backward:
        seq = rk4_seed(accel, t0, r0, v0, -h, -min(backward))
        for k in backward:
            states[k] = (seq[-k][1], seq[-k][2])

    A = {k: accel(t0 + k * h, *states[k]) for k in offsets}
    # FOUR PER RK4 STEP, on both sides, plus one per stencil node here.
    evals = len(offsets) + 4 * ((max(forward) if forward else 0)
                                + (-min(backward) if backward else 0))
    idx0 = offsets.index(0)

    residual = math.inf
    iterations = 0
    converged = False
    for iterations in range(1, max_iter + 1):
        window = [A[k] for k in offsets]
        s0 = [v0[i] / h - _dot(C["bSummed"][idx0], window, i)
              for i in range(n)]
        S0 = [r0[i] / h ** 2 - _dot(C["aSummed"][idx0], window, i)
              for i in range(n)]
        s, S = {0: s0}, {0: S0}
        for k in range(1, max(offsets) + 1):
            s[k] = [s[k - 1][i] + (A[k - 1][i] + A[k][i]) / 2
                    for i in range(n)]
            S[k] = [S[k - 1][i] + s[k - 1][i] + A[k - 1][i] / 2
                    for i in range(n)]
        for k in range(-1, min(offsets) - 1, -1):
            s[k] = [s[k + 1][i] - (A[k][i] + A[k + 1][i]) / 2
                    for i in range(n)]
            S[k] = [S[k + 1][i] - s[k][i] - A[k][i] / 2 for i in range(n)]

        newA = {}
        for j, k in enumerate(offsets):
            rk = [h ** 2 * (S[k][i] + _dot(C["aSummed"][j], window, i))
                  for i in range(n)]
            vk = [h * (s[k][i] + _dot(C["bSummed"][j], window, i))
                  for i in range(n)]
            newA[k] = accel(t0 + k * h, rk, vk)
            evals += 1

        scale = max(max(abs(x) for x in newA[k]) for k in offsets)
        residual = max(max(abs(newA[k][i] - A[k][i]) for i in range(n))
                       for k in offsets)
        A = newA
        if residual <= tol * max(scale, 1e-300):
            converged = True
            break
    if not converged:
        raise RuntimeError(
            f"startup did not converge: residual {residual:.3e} after "
            f"{max_iter} iterations, {evals} evaluations")

    window = [A[k] for k in offsets]
    s_cur = [v0[i] / h - _dot(C["bSummed"][idx0], window, i)
             for i in range(n)]
    S_cur = [r0[i] / h ** 2 - _dot(C["aSummed"][idx0], window, i)
             for i in range(n)]
    top = max(offsets)
    for k in range(1, top + 1):
        S_cur = [S_cur[i] + s_cur[i] + A[k - 1][i] / 2 for i in range(n)]
        s_cur = [s_cur[i] + (A[k - 1][i] + A[k][i]) / 2 for i in range(n)]
    sHalf = [s_cur[i] - A[top][i] / 2 for i in range(n)]

    st = State(order, n, top, window, sHalf, S_cur, t0, h, compensated)
    st.evals = evals
    return st, {"iterations": iterations, "residual": residual,
                "evals": evals, "mode": mode}


def step(accel, st, corrector_iters=1):
    """One predictor-corrector step. Returns (r, v, a, thetas)."""
    C = st.C
    n, h = st.n, st.h

    st.sHalf.add(st.window[-1])
    sHalf = st.sHalf.value()
    st.S.add(sHalf)
    S = st.S.value()

    r = [h * h * (S[i] + _dot(C["aPredict"], st.window, i)) for i in range(n)]
    v = [h * (sHalf[i] + _dot(C["bPredictStep"], st.window, i))
         for i in range(n)]
    r_pred, v_pred = list(r), list(v)

    node = st.node + 1
    t = st.time(node)
    a = accel(t, r, v)
    st.evals += 1

    thetas = []
    prev = None
    for _ in range(corrector_iters):
        window2 = st.window[1:] + [a]
        s = [sHalf[i] + a[i] / 2 for i in range(n)]
        rc = [h * h * (S[i] + _dot(C["aCorrect"], window2, i))
              for i in range(n)]
        vc = [h * (s[i] + _dot(C["bCorrect"], window2, i)) for i in range(n)]
        delta = max(abs(rc[i] - r[i]) for i in range(n))
        if prev is not None and prev > 0:
            thetas.append(delta / prev)
        prev = delta
        r, v = rc, vc
        a = accel(t, r, v)
        st.evals += 1

    st.window = st.window[1:] + [a]
    st.node = node
    return r, v, a, thetas, r_pred, v_pred


def lte(r_pred, r_corr, C):
    """The Milne device, in the form the coefficients actually support.

    NOT c_c/(c_p - c_c). The POSITION corrector defect is governed by the
    VELOCITY error constant, because the seed carries its own defect into S
    through s - see gjToolbox.coeffVerify, property 5, where the four
    defects are derived in closed form.
    """
    E = C["errorConst"]
    k = E["vCorrect"] / (E["rPredict"] - E["rCorrect"])
    return [k * (rc - rp) for rc, rp in zip(r_corr, r_pred)]


def interpolate(window, r_node, v_node, j, sigma, C, h):
    """Dense output at index j + sigma inside a window, from the tables.

    The stored tables give P_k(x) = int_0^x L_k and Q_k(x) = int_0^x int_0^u
    L_k, both from the stencil's ZERO. Evaluating from an arbitrary node j
    is therefore a difference of two polynomial evaluations rather than a
    second table:
        v(j+s) = v(j) + h [P(j+s) - P(j)] . A
        r(j+s) = r(j) + h s v(j) + h^2 [Q(j+s) - Q(j) - s P(j)] . A
    """
    n = len(r_node)
    x1, x0 = j + sigma, j
    P1 = [_poly(C["interpB"][k], x1) for k in range(C["M"])]
    P0 = [_poly(C["interpB"][k], x0) for k in range(C["M"])]
    Q1 = [_poly(C["interpA"][k], x1) for k in range(C["M"])]
    Q0 = [_poly(C["interpA"][k], x0) for k in range(C["M"])]
    v = [v_node[i] + h * math.fsum((P1[k] - P0[k]) * window[k][i]
                                   for k in range(C["M"]))
         for i in range(n)]
    r = [r_node[i] + h * sigma * v_node[i]
         + h * h * math.fsum((Q1[k] - Q0[k] - sigma * P0[k]) * window[k][i]
                             for k in range(C["M"]))
         for i in range(n)]
    a = [math.fsum(_lagrange(C["nodes"], k, x1) * window[k][i]
                   for k in range(C["M"])) for i in range(n)]
    return r, v, a


def _poly(coeffs, x):
    """Horner, ascending coefficients."""
    y = 0.0
    for c in reversed(coeffs):
        y = y * x + c
    return y


def _lagrange(nodes, k, x):
    num = den = 1.0
    for j, xj in enumerate(nodes):
        if j != k:
            num *= (x - xj)
            den *= (nodes[k] - xj)
    return num / den


def integrate(accel, order, t0, r0, v0, h, n_steps, mode="centred",
              corrector_iters=1, keep=False, compensated=True):
    """Startup then steps to node n_steps. Returns (r, v, state, diag, hist)."""
    st, diag = startup(accel, order, t0, r0, v0, h, mode,
                       compensated=compensated)
    r, v = list(r0), list(v0)
    history = []
    remaining = n_steps - st.node
    for _ in range(max(remaining, 0)):
        r, v, a, _, _, _ = step(accel, st, corrector_iters)
        if keep:
            history.append((st.time(st.node), list(r), list(v)))
    diag["evals"] = st.evals
    diag["steps"] = max(remaining, 0)
    return r, v, st, diag, history
