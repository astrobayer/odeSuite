"""Exact derivation of the summed Gauss-Jackson coefficients.

Prototype: the mathematics gets settled here, in Fraction, before any MATLAB
exists.  No conditioning question and no bit limit; the int64 budget is
MEASURED separately against this.

    v_n = h   * ( s_n + f_n(a) ),   f_n(a) = sum_k b[n,k] a(k)
    r_n = h^2 * ( S_n + q_n(a) ),   q_n(a) = sum_k A[n,k] a(k)
    s_n = s_{n-1} + (a_{n-1} + a_n)/2
    S_n = S_{n-1} + s_{n-1} + a_{n-1}/2

v_n - v_{n-1} = h*int_{n-1}^n a  gives      f_n - f_{n-1} = Trap_n           (1)
r_n - r_{n-1} = h v_{n-1} + h^2 J  gives    q_n - q_{n-1} = f_{n-1} + J_n
                                                            - a(n-1)/2      (2)
Those fix only the DIFFERENCES.  What fixes the rows is SHIFT INVARIANCE: s
and S are global sequences, so a node's correction may not depend on which
window it sits in.  Hence f_n = g o E^n and q_n = p o E^n, and (1),(2) each
become one functional equation for one unknown functional.  (I - E^-1) is
injective on the dual of the polynomials of degree <= order -- a shift
invariant functional there is identically zero -- so the solution is UNIQUE.
There is no free anchor row to hard-code; v1.8's hard-coded anchors were a
symptom of solving the wrong system.
"""

from fractions import Fraction as F
from math import comb


def stencil(order):
    """Node offsets and half.  Odd orders TRAIL: the extra node is on the +side."""
    half = order // 2
    if order % 2 == 0:
        return list(range(-half, half + 1)), half
    return list(range(-half, half + 2)), half


def trap_error(d):
    """L_d = int_{-1}^{0} u^d du - ((-1)^d + [d==0])/2, the trapezoid defect."""
    return F((-1) ** d, d + 1) - (F((-1) ** d) + (1 if d == 0 else 0)) / 2


def velocity_moments(top):
    """m[0..top] with m[d] = g(u^d).

    From g - g o E^-1 = Trap:  d*m[d-1] - sum_{j<d-1} C(d,j)(-1)^(d-j) m[j] = L_d
    """
    m = [F(0)] * (top + 1)
    for d in range(1, top + 2):
        known = sum(comb(d, j) * F((-1) ** (d - j)) * m[j] for j in range(d - 1))
        m[d - 1] = (trap_error(d) + known) / F(d)
        if d - 1 == top:
            break
    return m


def position_moments(top, m):
    """p[0..top] with p[d] = q(u^d).

    From q o E - q = g + J - delta_0/2:
        d*p[d-1] + sum_{j<d-1} C(d,j) p[j] = m[d] + 1/((d+1)(d+2)) - [d==0]/2
    """
    p = [F(0)] * (top + 1)
    for d in range(1, top + 2):
        rhs = m[d] + F(1, (d + 1) * (d + 2))
        known = sum(comb(d, j) * p[j] for j in range(d - 1))
        p[d - 1] = (rhs - known) / F(d)
        if d - 1 == top:
            break
    return p


def vandermonde_solve(nodes, rhs):
    """Exact solve of sum_k x[k] nodes[k]^d = rhs[d], d = 0..n-1."""
    n = len(nodes)
    A = [[F(nodes[k]) ** d for k in range(n)] for d in range(n)]
    b = [F(r) for r in rhs]
    for i in range(n):
        piv = next(r for r in range(i, n) if A[r][i] != 0)
        A[i], A[piv] = A[piv], A[i]
        b[i], b[piv] = b[piv], b[i]
        for r in range(i + 1, n):
            if A[r][i] == 0:
                continue
            fac = A[r][i] / A[i][i]
            for c in range(i, n):
                A[r][c] -= fac * A[i][c]
            b[r] -= fac * b[i]
    x = [F(0)] * n
    for i in reversed(range(n)):
        x[i] = (b[i] - sum(A[i][c] * x[c] for c in range(i + 1, n))) / A[i][i]
    return x


def row(nodes, moments, n, order):
    """Row for relative index n: sum_k row[k] k^d = moments((u+n)^d)."""
    rhs = [sum(comb(d, j) * F(n) ** (d - j) * moments[j] for j in range(d + 1))
           for d in range(order + 1)]
    return vandermonde_solve(nodes, rhs)


def tables(order):
    nodes, half = stencil(order)
    M = len(nodes)
    assert M == order + 1
    m = velocity_moments(order + 2)
    p = position_moments(order + 2, m)
    top = nodes[-1]
    bS = [row(nodes, m, n, order) for n in nodes]
    aS = [row(nodes, p, n, order) for n in nodes]
    return dict(order=order, half=half, M=M, nodes=nodes, m=m, p=p,
                bSummed=bS, aSummed=aS,
                bCorrect=row(nodes, m, top, order),
                aCorrect=row(nodes, p, top, order),
                bPredict=row(nodes, m, top + 1, order),
                aPredict=row(nodes, p, top + 1, order))
