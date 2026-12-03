#!/usr/bin/env python3
"""Mirror of the s-stage Gauss-Legendre collocation integrator (L8.3 round B).

WHY THIS EXISTS
    gjToolbox.altIrkGauss is the toolbox's SYMPLECTIC cross-check: for a
    conservative field it preserves the symplectic form by construction, which
    makes it the independent witness for the long-arc drift claims that
    motivated the rewrite.  Everything it asserts is measured here first, before
    MATLAB transcribes any of it (tier B).

THE METHOD, IN THE FORM THE SPEC ASKS FOR
    Applied to y = [r; v] with F(t, y) = [v; a(t, r, v)], the s-stage collocation
    method solves the coupled stage system

        Z_i = y_n + h sum_j A[i,j] F(t + c_j h, Z_j),     i = 1..s
        y_(n+1) = y_n + h sum_i b_i F(t + c_i h, Z_i)

    by SIMPLIFIED NEWTON on the analytic Jacobian: with J = dF/dy evaluated ONCE
    per step at (t, y_n),

        J = [[0, I], [Gr, Gv]]        M = I_(2ns) - h (A kron J)

    is formed and factorised once and reused for every iteration of that step.
    Fixed-point iteration would need h*sqrt(rho(Gr)) small and cost many more
    force evaluations; with exact gradients there is no reason to accept that
    (decision Q2 pays off again).

WHY numpy HERE AND NOT IN THE DERIVATION
    requirements.txt draws the line where it matters: the EXACT-RATIONAL
    derivation of the coefficients uses nothing but the standard library, so the
    mathematics the toolbox rests on cannot change because a wheel did.  This
    file is not that.  It is floating-point linear algebra on a 2ns-by-2ns
    system - 36-by-36 at s = 6, n = 3 - and solving it in pure Python would be
    both slower and a worse model of what MATLAB's backslash does.

WHAT IS NOT HERE, AND WHY (decision D-96)
    No variational columns and no step control.  The prompt asks for both; the
    first is a second machine this round deliberately does not carry, and the
    second names an "embedded estimate" that does not exist - Gauss-Legendre
    collocation is not an embedded pair, which is exactly why RADAU5 is built on
    Radau IIA instead.

Generated 2026-09-13 by Claude (Anthropic).
"""

from __future__ import annotations

import math

import numpy as np

import irk_reference as IR
from roundeddiv import to_double as td

# The Newton defaults. MaxIter is 12 for the reason gjToolbox.internal.coreStartup gives
# for its own: simplified Newton on a well-resolved step contracts by a large
# factor per pass and reaches roundoff in three or four, so twelve is generous
# and a case needing twenty is a case whose step is wrong.
MAX_ITER = 12
TOL = 8 * np.finfo(float).eps


def tableau(stages: int) -> dict:
    """The shipped tableau as DOUBLES - the same numbers irkData carries.

    Read through irk_reference and rounded with roundeddiv.to_double, so this
    mirror and the MATLAB it mirrors multiply identical values rather than two
    independently rounded sets.
    """
    T = IR.tableau(stages)
    dbl = lambda x: td(x.numerator, x.denominator)          # noqa: E731
    return {
        "stages": stages,
        "order": T["order"],
        "c": np.array([dbl(x) for x in T["c"]]),
        "b": np.array([dbl(x) for x in T["b"]]),
        "A": np.array([[dbl(x) for x in row] for row in T["A"]]),
        "interpB": np.array([[dbl(x) for x in row] for row in T["interpB"]]),
        "interpA": np.array([[dbl(x) for x in row] for row in T["interpA"]]),
    }


class Counter:
    """Force evaluations, counted the way gjToolbox.Budget counts them."""

    def __init__(self):
        self.accel = 0
        self.gradient = 0
        self.newton = 0
        self.steps = 0
        self.worst_theta = 0.0


def _iteration_matrix(A, J, h, n):
    """M = I - h (A kron J), dense. 2ns-by-2ns, so 36-by-36 at s = 6, n = 3."""
    s = A.shape[0]
    return np.eye(2 * n * s) - h * np.kron(A, J)


def irk_step(accel, gradient, t, r, v, h, T, cnt, a0=None,
             max_iter=MAX_ITER, tol=TOL, lo=None):
    """One fixed-step collocation step.

    Returns (r_next, v_next, stage_A, a_next): the state at t + h, the s stage
    accelerations of the CONVERGED stages - which are the dense output's
    coefficients - and the acceleration at the node just reached.

    A0 IS HANDED IN AND A_NEXT HANDED BACK, and that is not bookkeeping. The
    Gauss nodes are strictly interior, 0 < c_i < 1, so a(t + h) is not one of
    the stages and has to be evaluated; it is also this step's successor's
    initial guess. Passing it along the arc is what keeps the per-step cost at
    1 + (k+1)s while still reporting the TRUE acceleration at every node rather
    than the collocation polynomial extrapolated to sigma = 1.

    RAISES on non-convergence. An unconverged stage returned quietly would be a
    plausible-looking trajectory that solves nothing the caller asked for, which
    is the failure rule R4 exists to forbid.

    LO, WHEN GIVEN, IS THE LOW PART OF [r; v] and is updated IN PLACE
    (decision D-273): the state is carried as hi + lo and advanced by Knuth's
    error-free two-sum, exactly as gjToolbox.altIrkGauss does. A single step
    from lo = 0 is bitwise the uncompensated update.
    """
    n = len(r)
    s = T["stages"]
    A, b, c = T["A"], T["b"], T["c"]
    y0 = np.concatenate([r, v])

    # The Jacobian ONCE per step, at (t, y_n): that is what makes this
    # SIMPLIFIED Newton rather than Newton.
    Gr, Gv = gradient(t, r, v)
    cnt.gradient += 1
    J = np.zeros((2 * n, 2 * n))
    J[:n, n:] = np.eye(n)
    J[n:, :n] = Gr
    J[n:, n:] = Gv
    M = _iteration_matrix(A, J, h, n)
    lu = np.linalg.inv(M)          # one factorisation per step, reused below

    # A CHEAP FIRST GUESS BUYS AN ITERATION. Extrapolating along F(y_n) costs
    # one evaluation already made and starts Newton inside the contraction
    # region for any step a real run would use.
    if a0 is None:
        a0 = accel(t, r, v)
        cnt.accel += 1
    F0 = np.concatenate([v, a0])
    Z = np.array([y0 + c[i] * h * F0 for i in range(s)]).reshape(-1)

    prev = math.inf
    converged = False
    stage_A = None
    for k in range(max_iter):
        Zs = Z.reshape(s, 2 * n)
        F = np.empty((s, 2 * n))
        for i in range(s):
            Ri, Vi = Zs[i][:n], Zs[i][n:]
            Ai = accel(t + c[i] * h, Ri, Vi)
            cnt.accel += 1
            F[i, :n] = Vi
            F[i, n:] = Ai
        stage_A = F[:, n:].copy()
        G = Z - np.tile(y0, s) - h * (np.kron(A, np.eye(2 * n)) @ F.reshape(-1))
        dZ = -(lu @ G)
        Z = Z + dZ
        cnt.newton += 1
        delta = np.max(np.abs(dZ))
        # THETA ONLY WHILE THE ITERATION IS STILL ABOVE ROUNDOFF, for the reason
        # gjToolbox.internal.coreStep records in decision D-58: once converged,
        # successive deltas are differences of numbers agreeing to the last bit
        # and their ratio measures rounding, not contraction.
        floor = tol * max(np.max(np.abs(Z)), np.finfo(float).tiny)
        if k > 0 and prev > floor:
            cnt.worst_theta = max(cnt.worst_theta, delta / prev)
        prev = delta
        if delta <= tol * max(np.max(np.abs(Z)), 1.0):
            converged = True
            break

    if not converged:
        raise RuntimeError(
            f"simplified Newton did not converge in {max_iter} iterations: "
            f"last correction {delta:.3e}. The step is too large for {s} "
            f"stages, not the cap too low.")

    # The final stage accelerations belong to the CONVERGED stages, so one more
    # sweep is needed after the last correction - the same [E] that PECE cannot
    # skip, for the same reason.
    Zs = Z.reshape(s, 2 * n)
    F = np.empty((s, 2 * n))
    for i in range(s):
        Ri, Vi = Zs[i][:n], Zs[i][n:]
        Ai = accel(t + c[i] * h, Ri, Vi)
        cnt.accel += 1
        F[i, :n] = Vi
        F[i, n:] = Ai
    dy = h * (b @ F)
    if lo is None:
        y1 = y0 + dy
    else:
        # The two-sum of gjToolbox.altIrkGauss, line for line (D-273): the
        # velocity's low part enters the position increment as h*vLo because
        # the weights sum to one.
        dy[:n] = dy[:n] + h * lo[n:]
        dy = dy + lo
        y1 = y0 + dy
        back = y1 - y0
        lo[:] = (y0 - (y1 - back)) + (dy - back)
    r1, v1 = y1[:n], y1[n:]
    a1 = accel(t + h, r1, v1)
    cnt.accel += 1
    cnt.steps += 1
    return r1, v1, F[:, n:], a1


def integrate(accel, gradient, stages, t0, r0, v0, h, n_steps, keep=False):
    """Fixed-step arc. Returns (r, v, counter, history).

    HISTORY carries (t, r, v, a, stage_a) per node so that the dense output can
    be reconstructed for any step without re-integrating: stage_a is the block
    that step's collocation polynomial is built from.
    """
    T = tableau(stages)
    cnt = Counter()
    r, v = np.array(r0, float), np.array(v0, float)
    a = accel(t0, r, v)
    cnt.accel += 1
    hist = []
    lo = np.zeros(2 * len(r))           # the low part of [r; v] (D-273)
    for k in range(n_steps):
        r, v, stage_a, a = irk_step(accel, gradient, t0 + k * h, r, v, h, T,
                                    cnt, a0=a, lo=lo)
        if keep:
            hist.append((t0 + (k + 1) * h, r.copy(), v.copy(), a.copy(),
                         stage_a.copy()))
    return r, v, cnt, hist


# ---------------------------------------------------------------------------
# the dense output: the collocation polynomial itself
# ---------------------------------------------------------------------------

def lagrange_rows(T):
    """L_k(sigma), ascending coefficients, BY DIFFERENTIATING interpB.

    interpB row k is the antiderivative of L_k with a zero constant term, so
    L_k comes back by term-by-term differentiation - a multiply by the small
    integers 1..s, which is exact. No second table is shipped and no second
    rounding is introduced: one authority for the dense-output coefficients
    (rule R1).
    """
    B = T["interpB"]
    return B[:, 1:] * np.arange(1, B.shape[1])


def dense(T, h, r_n, v_n, stage_a, sigma):
    """The collocation polynomial at sigma in [0, 1]. Returns (r, v, a).

    The acceleration polynomial P interpolates the s CONVERGED stage
    accelerations at the nodes c, and the other two are its integrals:

        a(sigma) = sum_k L_k(sigma)         a_k
        v(sigma) = v_n + h     sum_k interpB_k(sigma) a_k
        r(sigma) = r_n + sigma h v_n + h^2 sum_k interpA_k(sigma) a_k

    so r is the exact antiderivative of v by construction rather than by
    agreement - which is the property tIrkTables already checks on the rows.

    IT IS NOT AN ORDER-2s OBJECT, and the help says so. P interpolates s
    values, so a is O(h^s), v is O(h^(s+1)) and r is O(h^(s+2)) between the
    nodes, against 2s AT them. Superconvergence is a property of the Gauss
    nodes, not of the polynomial through them.
    """
    sig = np.asarray(sigma, float)
    powB = sig[..., None] ** np.arange(T["interpB"].shape[1])
    powA = sig[..., None] ** np.arange(T["interpA"].shape[1])
    powL = sig[..., None] ** np.arange(T["stages"])
    wa = powL @ lagrange_rows(T).T
    wv = powB @ T["interpB"].T
    wr = powA @ T["interpA"].T
    a = wa @ stage_a
    v = v_n + h * (wv @ stage_a)
    r = r_n + sig[..., None] * h * v_n + h * h * (wr @ stage_a)
    return r, v, a


# ---------------------------------------------------------------------------
# the two fixtures this mirror measures against
# ---------------------------------------------------------------------------

def oscillator(omega):
    """y'' = -omega^2 y. LINEAR, which is what makes Phi exact (D-96)."""
    w2 = float(omega) ** 2

    def accel(t, r, v):
        return -w2 * np.asarray(r, float)

    def grad(t, r, v):
        n = len(r)
        return -w2 * np.eye(n), np.zeros((n, n))

    return accel, grad


def two_body(mu):
    """The point mass, with its exact gradient."""
    def accel(t, r, v):
        r = np.asarray(r, float)
        d = math.sqrt(float(r @ r))
        return -mu * r / d ** 3

    def grad(t, r, v):
        r = np.asarray(r, float)
        d = math.sqrt(float(r @ r))
        I = np.eye(len(r))
        return -mu / d ** 3 * (I - 3.0 * np.outer(r, r) / d ** 2), \
            np.zeros((len(r), len(r)))

    return accel, grad


def one_step_map(stages, omega, h, n=1):
    """Phi for the oscillator, EXACTLY, by linearity (decision D-96).

    The one-step map of any Runge-Kutta method on a LINEAR problem is itself
    linear, so its Jacobian IS the map: stepping 2n unit initial conditions
    assembles Phi with no differencing at all. Finite differences would reach
    about 1e-8 and the symplecticity claim is made at 1e-14.
    """
    accel, grad = oscillator(omega)
    T = tableau(stages)
    cols = []
    for j in range(2 * n):
        e = np.zeros(2 * n)
        e[j] = 1.0
        r1, v1, _, _ = irk_step(accel, grad, 0.0, e[:n], e[n:], h, T,
                                Counter())
        cols.append(np.concatenate([r1, v1]))
    return np.array(cols).T


def symplectic_defect(Phi):
    """max |Phi^T J Phi - J|, the statement symplecticity actually makes."""
    m = Phi.shape[0] // 2
    J = np.zeros((2 * m, 2 * m))
    J[:m, m:] = np.eye(m)
    J[m:, :m] = -np.eye(m)
    return float(np.max(np.abs(Phi.T @ J @ Phi - J)))
