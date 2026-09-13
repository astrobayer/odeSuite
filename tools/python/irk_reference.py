#!/usr/bin/env python3
"""Exact-as-possible derivation of the Gauss-Legendre collocation tableau.

WHY THIS EXISTS
    L8.3 gjToolbox.altIrkGauss is an s-stage Gauss-Legendre implicit
    Runge-Kutta collocation integrator - the toolbox's SYMPLECTIC cross-check,
    and therefore the independent witness for the long-arc drift claims that
    motivated the rewrite.  Its tableau must be derived offline and frozen,
    never solved at run time (design rule R2), which is what this file does.

THE PROMPT'S PREMISE IS WRONG AND THE CORRECTION IS THE INTERESTING PART
    L8.3 says to "GENERATE THEM EXACTLY in the P-05 generator alongside the GJ
    tables".  The GJ tables are exact rationals because their stencil nodes are
    INTEGERS.  The Gauss-Legendre nodes are roots of the shifted Legendre
    polynomial P_s(2x - 1) - algebraic IRRATIONALS; at s = 2 they are
    (3 -+ sqrt(3))/6.  gjToolbox.Rat carries int64 over int64 and refuses to
    fall back to double, so it cannot hold sqrt(3), and it is right not to.
    Decision D-92.

WHAT IS DONE INSTEAD, AND WHY IT IS STRONGER
    The NODES are pinned to PRECISION decimal digits by Newton iteration in
    exact rational arithmetic.  Everything downstream of them - the weights and
    the whole Butcher matrix - is then EXACT RATIONAL ARITHMETIC ON THOSE
    NODES, reusing coeff_reference.quad_weights unchanged:

        b_i    = int_0^1    L_i(u) du
        A[i,j] = int_0^c_i  L_j(u) du

    so the only inexactness in the tableau is the node truncation, and it shows
    up as a residual of about 10^-(PRECISION) in every check below.

    A stored rational would only ever prove the CONVERSION to double.  These
    four checks prove the NUMBERS, and every right-hand side is rational:

      1. quadrature exactness   sum_i b_i c_i^k = 1/(k+1),  k = 0 .. 2s-1
                                the defining property of the s-point Gauss rule
      2. simplifying assumption sum_j A_ij c_j^(k-1) = c_i^k / k,  k = 1 .. s
         C(s)                   the collocation conditions
      3. symmetry               c_i + c_(s+1-i) = 1  and  b_i = b_(s+1-i)
      4. published closed forms s = 2 and s = 3, from OUTSIDE this repository

NO NEW DEPENDENCY, ON PURPOSE
    requirements.txt says it plainly: the derivation the toolbox's correctness
    rests on "should not be able to change because a wheel did".  mpmath would
    have been the obvious tool and is not installed; the standard library's
    fractions module does the whole job, and the arbitrary precision comes from
    the rationals rather than from a float context.

Generated 2026-09-13 by Claude (Anthropic).
"""

from __future__ import annotations

import math
import sys
from fractions import Fraction as F

import coeff_reference as CR

MIN_STAGES = 2
MAX_STAGES = 8

# THE NODE PRECISION, AND WHY THIS MANY DIGITS. A double carries 17
# significant digits; every check below is then limited by the node truncation
# at 10^-PRECISION rather than by the double it will be stored as, so the
# checks measure the DERIVATION and not the rounding. 60 leaves 43 digits of
# headroom, and the cost is a denominator of about 10^(60 s) inside
# quad_weights, which Python integers absorb without comment.
PRECISION = 60
NODE_TOL = F(1, 10 ** (PRECISION - 5))

# Published closed forms, for the two stage counts where they are compact
# enough to quote and therefore to check against something outside this file.
# Hairer, Norsett and Wanner, Solving ODEs I, Table II.7.1 (Kuntzmann-Butcher).
PUBLISHED = {
    2: {"c": ["(3-sqrt(3))/6", "(3+sqrt(3))/6"], "b": [F(1, 2), F(1, 2)]},
    3: {"c": ["(5-sqrt(15))/10", "1/2", "(5+sqrt(15))/10"],
        "b": [F(5, 18), F(4, 9), F(5, 18)]},
}


def legendre(s: int) -> list[F]:
    """Coefficients of P_s on [-1, 1], ascending, as exact Fractions.

    The three-term recurrence (n+1) P_(n+1) = (2n+1) x P_n - n P_(n-1) is
    exact in rational arithmetic, so the polynomial whose roots are wanted is
    itself never approximated - only its roots are.
    """
    prev, cur = [F(1)], [F(0), F(1)]          # P_0 = 1, P_1 = x
    if s == 0:
        return prev
    for n in range(1, s):
        shifted = [F(0)] + cur                # x * P_n
        nxt = []
        for d in range(n + 2):
            a = shifted[d] if d < len(shifted) else F(0)
            b = prev[d] if d < len(prev) else F(0)
            nxt.append((F(2 * n + 1) * a - F(n) * b) / F(n + 1))
        prev, cur = cur, nxt
    return cur


def _horner(coeffs: list[F], x: F) -> F:
    out = F(0)
    for c in reversed(coeffs):
        out = out * x + c
    return out


def _derivative(coeffs: list[F]) -> list[F]:
    return [coeffs[d] * d for d in range(1, len(coeffs))]


def nodes_on_unit(s: int) -> list[F]:
    """The s Gauss-Legendre nodes mapped to [0, 1], to PRECISION digits.

    NEWTON IN EXACT RATIONALS, seeded from doubles. The seed only has to land
    in the right basin; the iteration is what supplies the digits, and
    truncating the iterate to PRECISION digits each step is what stops the
    denominators from doubling in length every pass. Convergence is asserted,
    never assumed: a root that does not reach NODE_TOL raises.
    """
    p = legendre(s)
    dp = _derivative(p)
    seeds = [math.cos(math.pi * (4 * i + 3) / (4 * s + 2))
             for i in range(s)]                       # Chebyshev-like guesses
    out = []
    for seed in sorted(seeds):
        x = F(seed).limit_denominator(10 ** 15)
        for _ in range(200):
            fx = _horner(p, x)
            if abs(fx) < NODE_TOL:
                break
            x = (x - fx / _horner(dp, x)).limit_denominator(10 ** PRECISION)
        residual = abs(_horner(p, x))
        if residual >= NODE_TOL:
            raise RuntimeError(
                f"stage count {s}: a Legendre root did not converge; "
                f"|P_s(x)| = {float(residual):.3e}")
        out.append((x + 1) / 2)
    return out


def tableau(s: int) -> dict:
    """The full Butcher tableau, exact rational arithmetic on the nodes.

    coeff_reference.quad_weights is reused UNCHANGED. Its docstring says
    "integer roots" of the helper it leans on, and its arithmetic is generic:
    it takes these rational nodes without modification, which is why there is
    one interpolatory-quadrature implementation in this repository and not two.
    """
    c = nodes_on_unit(s)
    b = CR.quad_weights(c, 0, 1)
    A = [CR.quad_weights(c, 0, ci) for ci in c]
    return {"stages": s, "order": 2 * s, "c": c, "b": b, "A": A}


def validate(T: dict) -> list[str]:
    """Every check, with the residual it actually reached. Returns problems."""
    s, c, b, A = T["stages"], T["c"], T["b"], T["A"]
    bad = []
    # Residuals are limited by the node truncation, not by the arithmetic, so
    # the band is set from PRECISION and not chosen.
    tol = F(1, 10 ** (PRECISION - 12))

    # 1. quadrature exactness through degree 2s-1: the Gauss property itself.
    for k in range(2 * s):
        got = sum(bi * ci ** k for bi, ci in zip(b, c))
        if abs(got - F(1, k + 1)) > tol:
            bad.append(f"s={s}: quadrature exactness fails at k={k}, "
                       f"residual {float(abs(got - F(1, k + 1))):.3e}")

    # 2. C(s): the collocation conditions the tableau is DEFINED by, checked
    #    against the closed form rather than against the construction.
    for i in range(s):
        for k in range(1, s + 1):
            got = sum(A[i][j] * c[j] ** (k - 1) for j in range(s))
            want = c[i] ** k / F(k)
            if abs(got - want) > tol:
                bad.append(f"s={s}: C(s) fails at i={i}, k={k}, "
                           f"residual {float(abs(got - want)):.3e}")

    # 3. Symmetry. Gauss-Legendre nodes are symmetric about the midpoint and
    #    the weights with them; an asymmetric tableau is a wrong tableau.
    for i in range(s):
        j = s - 1 - i
        if abs(c[i] + c[j] - 1) > tol:
            bad.append(f"s={s}: node symmetry fails at i={i}")
        if abs(b[i] - b[j]) > tol:
            bad.append(f"s={s}: weight symmetry fails at i={i}")

    # 4. The published rows, for the two stage counts where they are compact.
    if s in PUBLISHED:
        want = PUBLISHED[s]["b"]
        for i, w in enumerate(want):
            if abs(b[i] - w) > tol:
                bad.append(f"s={s}: b[{i}] = {float(b[i]):.17g} against "
                           f"published {float(w):.17g}")
        if s == 2:
            r3 = _sqrt_frac(3)
            for i, w in enumerate([(3 - r3) / 6, (3 + r3) / 6]):
                if abs(c[i] - w) > tol:
                    bad.append(f"s=2: c[{i}] against published closed form, "
                               f"residual {float(abs(c[i] - w)):.3e}")
        if s == 3:
            r15 = _sqrt_frac(15)
            for i, w in enumerate([(5 - r15) / 10, F(1, 2), (5 + r15) / 10]):
                if abs(c[i] - w) > tol:
                    bad.append(f"s=3: c[{i}] against published closed form, "
                               f"residual {float(abs(c[i] - w)):.3e}")

    # 5. Row sums. A e = c is implied by C(s) at k=1, and stating it separately
    #    costs nothing and is the check a reader looks for first.
    for i in range(s):
        if abs(sum(A[i]) - c[i]) > tol:
            bad.append(f"s={s}: row sum A[{i}] != c[{i}]")
    if abs(sum(b) - 1) > tol:
        bad.append(f"s={s}: sum(b) != 1")
    return bad


def _sqrt_frac(n: int) -> F:
    """sqrt(n) to PRECISION digits, by Newton in integers. No float involved.

    Used ONLY by the published-closed-form check, where leaning on math.sqrt
    would compare a 60-digit node against a 17-digit oracle and call the
    difference a failure.
    """
    scale = 10 ** PRECISION
    target = n * scale * scale
    x = int(math.isqrt(target))
    return F(x, scale)


def main(argv: list[str]) -> int:
    problems = []
    for s in range(MIN_STAGES, MAX_STAGES + 1):
        T = tableau(s)
        bad = validate(T)
        status = "OK" if not bad else "FAIL"
        print(f"  s = {s}  order {T['order']:2d}   {status}")
        problems.extend(bad)
    if problems:
        print("\nPROBLEMS:", file=sys.stderr)
        for p in problems:
            print("  " + p, file=sys.stderr)
        return 1
    print(f"\nall stage counts {MIN_STAGES}..{MAX_STAGES} validate")
    return 0


if __name__ == "__main__":
    raise SystemExit(main(sys.argv[1:]))
