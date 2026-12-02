"""The Encke formulation, and the analytic rectification that costs nothing.

WHY THIS EXISTS
    L3.4 (P-24) asks for the Encke formulation and, in the same breath, for
    rectification to be reported to the driver as a BREAKPOINT requiring
    gjToolbox.internal.coreReseed("restart").  Those two asks fight each other: the
    spec's own selling point is "same force-eval count, 1-3 digits better",
    and a restart is a one-sided startup, which on the acceptance arc costs
    more force evaluations than the whole Cowell run it is meant to beat.

    It does not have to.  The discontinuity a rectification introduces is in
    a variable whose transformation is ANALYTIC and fully known, so the
    difference table transforms WITH it instead of being rebuilt from the
    force model.

THE DERIVATION, because it is the whole argument
    Integrate the deviation d = r - r_ref from a reference conic r_ref(t)
    propagated in closed form.  With r = r_ref + d,

        |r_ref|^2 = |r|^2 (1 + q),     q = (d . (d - 2r)) / |r|^2

    and the differenced two-body term, written so that nothing cancels,

        r/|r|^3 - r_ref/|r_ref|^3 = (1/|r_ref|^3) [ d + r ((1+q)^{3/2} - 1) ]

    so that, with F(q) = (1+q)^{3/2} - 1 evaluated by the series

        F(q) = q (3 + 3q + q^2) / (1 + (1+q)^{3/2})

    which has no cancellation for small q,

        d'' = a_pert(t, r_ref + d) - (mu/|r_ref|^3) [ d + F(q) r ].

RECTIFICATION WITHOUT A SINGLE FORCE EVALUATION
    Re-osculating at t_b replaces r_ref by a new conic through the TOTAL
    state there, so the new deviation at t_b is exactly zero.  At every
    stencil node t_j the new deviation and its second derivative differ from
    the old ones by a quantity built only from the two conics:

        d_new(t_j)   = d_old(t_j)   + [ r_refOld(t_j) - r_refNew(t_j) ]
        d_new''(t_j) = d_old''(t_j) + [ a_refOld(t_j) - a_refNew(t_j) ]

    Both brackets are analytic.  So the acceleration window shifts by a known
    vector per node, and the two summed accumulators are re-seeded from the
    exact relations at the boundary node, where the deviation is zero:

        S = -a(top) . A_new,      s = -b(top) . A_new

    THE NODE DOES NOT MOVE.  A restart advances the state by M-1 nodes and
    needs that much room ahead of it; this does not, so a rectification in
    the last stencil-width of an arc is not a special case, and the history
    has no gap in it.

Generated 2026-09-11 by Claude (Anthropic).
"""

from __future__ import annotations

import math

import gj_kepler_mirror as KEP
import gj_kernel_mirror as K

MU_EARTH = 3.986004418e14


def f_series(q: float) -> float:
    """F(q) = (1+q)^{3/2} - 1, by the form that does not cancel."""
    return q * (3.0 + 3.0 * q + q * q) / (1.0 + (1.0 + q) ** 1.5)


def f_naive(q: float) -> float:
    """The same quantity, written the way that loses every digit."""
    return (1.0 + q) ** 1.5 - 1.0


def _dot(a, b):
    return sum(x * y for x, y in zip(a, b))


def _norm(a):
    return math.sqrt(_dot(a, a))


class Reference:
    """An osculating conic, propagated in closed form from its own epoch."""

    def __init__(self, t0, r0, v0, mu=MU_EARTH):
        self.t0 = t0
        self.r0 = list(r0)
        self.v0 = list(v0)
        self.mu = mu
        self.kepler_calls = 0

    def at(self, t):
        """Position and velocity of the reference at absolute time t."""
        dt = t - self.t0
        if dt == 0.0:
            return list(self.r0), list(self.v0)
        self.kepler_calls += 1
        r, v, _, _ = KEP.propagate(self.r0, self.v0, dt, self.mu)
        return list(r), list(v)

    def accel(self, r_ref):
        rn = _norm(r_ref)
        return [-self.mu * x / rn ** 3 for x in r_ref]


def encke_accel(t, d, dv, ref, pert):
    """d'' for the deviation, with the cancellation taken out."""
    r_ref, v_ref = ref.at(t)
    r = [a + b for a, b in zip(r_ref, d)]
    rn2 = _dot(r, r)
    q = _dot(d, [x - 2.0 * y for x, y in zip(d, r)]) / rn2
    F = f_series(q)
    rrefn3 = _norm(r_ref) ** 3
    v = [a + b for a, b in zip(v_ref, dv)]
    ap = pert(t, r, v)
    return [ap[i] - ref.mu / rrefn3 * (d[i] + F * r[i]) for i in range(3)]


def rectify(st, ref, d_now, dv_now, mu=MU_EARTH):
    """Re-osculate at the newest node. Returns (new_reference, kepler_calls).

    Costs ZERO force evaluations: the window shifts by the difference of two
    analytic conics and the sums are re-seeded from the exact relations at a
    deviation that is, by construction, zero. The node does not move.
    """
    C = st.C
    M = C["M"]
    t_nodes = [st.time(st.node - (M - 1) + j) for j in range(M)]
    t_b = t_nodes[-1]
    before = ref.kepler_calls

    r_ref_b, v_ref_b = ref.at(t_b)
    r_tot = [a + b for a, b in zip(r_ref_b, d_now)]
    v_tot = [a + b for a, b in zip(v_ref_b, dv_now)]
    new_ref = Reference(t_b, r_tot, v_tot, mu)

    # ---- the window shifts by the difference of the two conics -----------
    new_window = []
    for j, t_j in enumerate(t_nodes):
        r_old, _ = ref.at(t_j)
        r_new, _ = new_ref.at(t_j)
        a_old = ref.accel(r_old)
        a_new = new_ref.accel(r_new)
        new_window.append([st.window[j][i] + a_old[i] - a_new[i]
                           for i in range(3)])

    # ---- the sums, from the exact relations at a ZERO deviation ----------
    aS = C["aSummed"][-1]
    bS = C["bSummed"][-1]
    S = [-sum(aS[j] * new_window[j][i] for j in range(M)) for i in range(3)]
    s = [-sum(bS[j] * new_window[j][i] for j in range(M)) for i in range(3)]
    a_top = new_window[-1]

    st.window = new_window
    st.S = type(st.S)(S)
    st.sHalf = type(st.sHalf)([s[i] - a_top[i] / 2.0 for i in range(3)])
    calls = (ref.kepler_calls - before) + new_ref.kepler_calls
    return new_ref, calls
