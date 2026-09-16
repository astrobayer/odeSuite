#!/usr/bin/env python3
"""The Chebyshev-Picard arithmetic gjToolbox.altMcpi runs, mirrored.

WHAT THIS MIRRORS, AND WHY IT USES numpy
    gjToolbox.mcpiTables builds three matrices from closed forms and
    gjToolbox.altMcpi iterates with their product. There is nothing exact to
    derive here - the nodes are cosines of rational multiples of pi, which
    fractions cannot hold - so this mirror sits with gj_irk_mirror.py on the
    numpy side of the line requirements.txt draws, not with the
    exact-rational derivations.

WHAT IT IS EVIDENCE FOR
    The operator P has a property that pins it down completely and owes
    nothing to the implementation: it is the exact integral, from -1, of the
    interpolant through the nodal values. So on a polynomial of degree below
    N it must be the exact integral, and that is checkable against a closed
    form for every monomial.

    THE CHECK HAS ALREADY CAUGHT ITS FIRST DEFECT. The first version of the
    transform applied the end-point weights twice to one index and never to
    the other - invisible in a table of cosines - and the residual came back
    1.9 where a correct operator gives 3e-16 (decision D-204).

Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
provenance.
Generated 2026-09-16 05:40 UTC by Claude (Anthropic).
"""

from __future__ import annotations

import numpy as np

MIN_DEGREE = 8
MAX_DEGREE = 128


def nodes(N):
    """The N+1 Chebyshev-Gauss-Lobatto points of [-1, 1], ascending.

    The ends are SET rather than computed: cos of a rounded pi*k/N is not
    exactly +-1 for every N, and the segment boundaries have to be the
    boundaries.
    """
    tau = -np.cos(np.pi * np.arange(N + 1) / N)
    tau[0] = -1.0
    tau[-1] = 1.0
    return tau


def operators(N):
    """(tau, Ca, P): the nodes, the transform, and the Picard operator."""
    if not (MIN_DEGREE <= N <= MAX_DEGREE):
        raise ValueError(f"N must be in [{MIN_DEGREE}, {MAX_DEGREE}]")
    tau = nodes(N)
    k = np.arange(N + 1)
    Tx = np.cos(np.outer(np.arccos(np.clip(tau, -1.0, 1.0)), k))

    # The Lobatto points give the inverse transform in CLOSED FORM: nothing
    # is inverted numerically, which is the whole reason these operators can
    # be built at run time (decision D-204).
    w = np.ones(N + 1)
    w[0] = w[-1] = 0.5
    Ca = (2.0 / N) * (w[:, None] * Tx.T * w[None, :])

    # Integrate a Chebyshev series from -1.
    S = np.zeros((N + 2, N + 1))
    S[1, 0] = 1.0
    S[2, 1] = 0.25
    S[0, 1] = 0.25
    for n in range(2, N + 1):
        S[n + 1, n] = 1.0 / (2 * (n + 1))
        S[n - 1, n] -= 1.0 / (2 * (n - 1))
    S = S[:N + 1, :]
    S[0, :] -= np.cos(np.pi * k) @ S          # T_i(-1) = (-1)^i
    return tau, Ca, Tx @ S @ Ca


def exactness(N):
    """Worst residual of P over every monomial of degree 0 .. N-1."""
    tau, _Ca, P = operators(N)
    worst = 0.0
    for m in range(0, N):
        exact = (tau ** (m + 1) - (-1.0) ** (m + 1)) / (m + 1)
        worst = max(worst, float(np.max(np.abs(P @ (tau ** m) - exact))))
    return worst


def condition(N):
    """cond(P) on the subspace it is invertible on.

    P annihilates the constant at tau = -1 by construction - that is what
    "integral FROM -1" means - so the full matrix is singular and the number
    worth quoting is the conditioning of the rest.
    """
    _tau, _Ca, P = operators(N)
    return float(np.linalg.cond(P[1:, 1:]))


def segment(accel, r0, v0, T, N, tol=8 * np.finfo(float).eps, cap=200):
    """One Picard solve over a segment of length T, as altMcpi runs it.

    accel(t, r, v) -> a, one node at a time, because gjToolbox.Dynamics
    takes one time with an n-by-m state and these nodes are at different
    times.
    """
    tau, _Ca, P = operators(N)
    w = T / 2.0
    span = w * (tau + 1.0)
    R = r0[:, None] + np.outer(v0, span)
    V = v0[:, None] + np.outer(accel(0.0, r0, v0), span)
    for it in range(1, cap + 1):
        A = np.column_stack([accel(span[j], R[:, j], V[:, j])
                             for j in range(N + 1)])
        Vnew = v0[:, None] + w * (A @ P.T)
        Rnew = r0[:, None] + w * (Vnew @ P.T)
        delta = max(float(np.max(np.abs(Rnew - R))),
                    float(np.max(np.abs(Vnew - V))))
        R, V = Rnew, Vnew
        if delta <= tol * max(float(np.max(np.abs(R))), 1.0):
            return R, V, it
    raise RuntimeError(f"Picard did not converge in {cap} iterations")
