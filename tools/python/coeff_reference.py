#!/usr/bin/env python3
"""The exact reference for the Gauss-Jackson coefficient tables.

WHAT THIS IS, AND WHAT IT IS NOT
    It is the ORACLE for ``gjToolbox.coeffGenerate``, and one of the two
    writers of the committed ``coeffData.m`` -- the one a session without
    MATLAB can run; ``gjToolbox.coeffGenerate("write")`` is the other, and
    both produce the same bytes.  The acceptance gate is that
    the MATLAB generator reproduces this file BYTE FOR BYTE:
    ``buildtool coeff`` regenerates and diffs.  Any disagreement between the
    MATLAB implementation and a derivation that is already proven correct
    shows up as a diff rather than as a wrong number nobody notices.

    It is NOT a second authority for the mathematics.  The derivation lives in
    ``derive.py`` (moments) and ``lagrange.py`` (rows); this module adds the
    error constants, the validation, and the emitter.

VALIDATION BEFORE EMISSION -- three checks, and none of them is self-referential
    1. EXTERNAL ORACLE.  Differencing two consecutive corrector rows and
       adding back the trapezoid term must give the interpolatory quadrature
       weights on the stencil -- which, because the corrector's stencil ends
       at the corrected node, are the CLASSICAL ADAMS-MOULTON COEFFICIENTS.
       Checked against the textbook values, exactly, in rationals:
       order 2 gives 5/12, 8/12, -1/12 and order 4 gives
       251/720, 646/720, -264/720, 106/720, -19/720.
       This is the strongest available check on the velocity rows and it uses
       numbers this project did not compute.
    2. TWO INDEPENDENT DERIVATIONS.  Gaussian elimination on the monomial
       system and Lagrange evaluation of the functional, agreeing to exact
       rational equality.
    3. THE DEFINING PROPERTY.  The summed recursions reproduce polynomial
       motion with zero residual, at every stencil node and at the one-sided
       predictor node, for every monomial up to the order.

    The L1.1 prompt asks instead for agreement with the published Berry &
    Healy / Koblick GJ8 table.  That table is not reachable from this sandbox,
    so the substitution is recorded rather than glossed: the Adams-Moulton
    identity is an external oracle of the same kind and covers every order
    rather than one.  Supplying the GJ8 table would close it directly and the
    check is written so that adding it is a table lookup.

Generated 2026-08-23 22:30 UTC by Claude Opus 5 (Anthropic).
"""

from __future__ import annotations

import sys
from fractions import Fraction as F
from math import comb, factorial
from pathlib import Path

import derive as D
import lagrange as LG
from roundeddiv import to_double


I64_HELPER = """function v = iI64(s)
%II64 Exact int64 from a decimal string. DO NOT REPLACE WITH A LITERAL.
%   MATLAB parses a numeric literal as a DOUBLE before int64() sees it, so
%   int64(-12798434136323813) yields ...812 - silently, because the literal is
%   54 bits and a double holds 53. The widest coefficient here is 59 bits, so
%   a plain literal corrupts the table on load and the corrupted value is a
%   perfectly plausible integer that reduces to a perfectly plausible rational.
%
%   Parsing digit by digit in int64 keeps every step inside the type. Only
%   entries past 2^53 use this; everything smaller stays a plain literal so the
%   file remains readable.
v = int64(0);
neg = ~isempty(s) && s(1) == '-';
if neg
    s = s(2:end);
end
for c = s
    v = v * int64(10) + int64(double(c) - double('0'));
end
if neg
    v = -v;
end
end"""

REPO_ROOT = Path(__file__).resolve().parents[2]
TARGET = REPO_ROOT / "toolbox" / "+gjToolbox" / "coeffData.m"

# Classical Adams-Moulton coefficients, newest node first. Textbook values,
# written here as the external oracle they are. Only the low orders are needed:
# the identity either holds structurally or it does not.
ADAMS_MOULTON = {
    2: ["5/12", "2/3", "-1/12"],
    3: ["3/8", "19/24", "-5/24", "1/24"],
    4: ["251/720", "323/360", "-11/30", "53/360", "-19/720"],
    5: ["95/288", "1427/1440", "-133/240", "241/720", "-173/1440", "3/160"],
}

# The EXPLICIT twin, for the ordinate predictor row.  Same source, same
# indexing: newest node first, so the stored row is this reversed.  An
# external oracle for a coefficient set is worth more than any internal
# identity, because it cannot share a mistake with the derivation.
ADAMS_BASHFORTH = {
    2: ["23/12", "-4/3", "5/12"],
    3: ["55/24", "-59/24", "37/24", "-3/8"],
    4: ["1901/720", "-1387/360", "109/30", "-637/360", "251/720"],
    5: ["4277/1440", "-2641/480", "4991/720", "-3649/720", "959/480",
        "-95/288"],
}


def quad_weights(nodes, lo, hi):
    """Exact interpolatory quadrature weights, w_k = int_lo^hi L_k(u) du."""
    out = []
    for k in nodes:
        others = [j for j in nodes if j != k]
        c = LG.poly_from_roots(others)
        den = 1
        for j in others:
            den *= (k - j)
        val = sum(F(c[d]) * (F(hi) ** (d + 1) - F(lo) ** (d + 1)) / F(d + 1)
                  for d in range(len(c)))
        out.append(val / den)
    return out


def double_quad_weights(nodes, lo, hi):
    """w_k = int_lo^hi int_lo^tau L_k(u) du dtau, exactly.

    CAUCHY'S REPEATED-INTEGRAL IDENTITY does this in one quadrature:
    the inner integral of a function over [lo, tau], integrated again over
    [lo, hi], equals int_lo^hi (hi - u) f(u) du.  Nesting two numeric
    quadratures would work too and would be a second place to be wrong.

    This is the POSITION half of the ordinate form.  The velocity half is
    quad_weights: one integration for v, two for r, which is the whole
    difference between an Adams method and a Stormer-Cowell one.
    """
    out = []
    lo, hi = F(lo), F(hi)
    for k in nodes:
        others = [j for j in nodes if j != k]
        c = LG.poly_from_roots(others)
        den = 1
        for j in others:
            den *= (k - j)
        val = F(0)
        for d in range(len(c)):
            m1 = (hi ** (d + 1) - lo ** (d + 1)) / F(d + 1)
            m2 = (hi ** (d + 2) - lo ** (d + 2)) / F(d + 2)
            val += F(c[d]) * (hi * m1 - m2)
        out.append(val / den)
    return out


def interp_tables(nodes):
    """Dense output: int_0^s P(u) du and int_0^s int_0^u P(w) dw du.

    P interpolates the stencil ordinates, so P = sum_k a_k L_k and both
    quadratures are LINEAR IN THE ORDINATES: row k is the polynomial in sigma,
    ascending, that multiplies a_k. Both start at 0, so the constant term
    vanishes by construction rather than by cancellation.

    These live in coeffData rather than being computed on first call, because
    P-06 says coeffTables solves nothing and R2 says coefficients are
    constants. It also means they are the SAME kind of object as every other
    coefficient here - exact, and checkable against its double.
    """
    single, double = [], []
    for k in nodes:
        others = [j for j in nodes if j != k]
        c = LG.poly_from_roots(others)
        den = 1
        for j in others:
            den *= (k - j)
        single.append([F(0)] + [F(c[d], (d + 1) * den) for d in range(len(c))])
        double.append([F(0), F(0)] +
                      [F(c[d], (d + 1) * (d + 2) * den) for d in range(len(c))])
    return single, double


def error_constants(order, moments_v, moments_r, nodes):
    """Leading error constants, for the predictor and corrector, v and r.

    The rows are built to be exact for degree <= order, so the first monomial
    they cannot reproduce is degree order+1. The DEFECT on that monomial is
    the whole error constant: for a(u) = u^q the row returns
    sum_k row_k k^q while the functional wants moment((u+n)^q), and the
    difference divided by q! is the coefficient of h^(q+1) a^(q) in the local
    error. Nothing is estimated and nothing is differenced numerically.
    """
    q = order + 1
    out = {}
    for tag, mom, rows in (("v", moments_v, "b"), ("r", moments_r, "a")):
        for role, n in (("Predict", nodes[-1] + 1), ("Correct", nodes[-1])):
            row = LG.row(nodes, mom[:order + 1], n)
            want = sum(comb(q, j) * F(n) ** (q - j) * mom[j]
                       for j in range(q + 1))
            got = sum(row[i] * F(k) ** q for i, k in enumerate(nodes))
            out[tag + role] = (want - got) / F(factorial(q))
    return out


def extrapolation_weights(nodes):
    """L_k evaluated one step past the stencil: a_(top+1) = sum_k w_k a_k.

    Exact small integers for an equally spaced stencil - the alternating
    binomials - but derived here from the Lagrange basis rather than asserted,
    so the odd-order stencil gets the same treatment as the even one.
    """
    x = nodes[-1] + 1
    out = []
    for k in nodes:
        num, den = F(1), F(1)
        for j in nodes:
            if j != k:
                num *= (x - j)
                den *= (k - j)
        out.append(num / den)
    return out


def tables(order):
    """Everything coeffData ships for one order, in exact rationals."""
    nodes, half = D.stencil(order)
    m = D.velocity_moments(order + 4)
    p = D.position_moments(order + 2, m)
    top = nodes[-1]
    ext = extrapolation_weights(nodes)
    b_predict = LG.row(nodes, m[:order + 1], top + 1)
    return {
        "order": order, "half": half, "M": len(nodes), "nodes": nodes,
        "bSummed": [LG.row(nodes, m[:order + 1], n) for n in nodes],
        "aSummed": [LG.row(nodes, p[:order + 1], n) for n in nodes],
        "bCorrect": LG.row(nodes, m[:order + 1], top),
        "aCorrect": LG.row(nodes, p[:order + 1], top),
        # THE ORDINATE ROWS. Not used by the Gauss-Jackson kernel at all:
        # they exist so that gjToolbox.altStormerCowell can run the NON-summed
        # recursion on the same stencil, which is what makes the no-secular-
        # drift claim falsifiable instead of merely asserted. Explicit rows
        # integrate over [top, top+1] on a basis ending at top; implicit rows
        # use a basis ending at top+1, which translation invariance turns into
        # the same quadrature over [top-1, top].
        "bOrdPredict": quad_weights(nodes, top, top + 1),
        "aOrdPredict": double_quad_weights(nodes, top, top + 1),
        "bOrdCorrect": quad_weights(nodes, top - 1, top),
        "aOrdCorrect": double_quad_weights(nodes, top - 1, top),
        "bPredict": b_predict,
        "aPredict": LG.row(nodes, p[:order + 1], top + 1),
        # THE ROW THE STEPPER ACTUALLY USES FOR VELOCITY. See the header.
        "bPredictStep": [b_predict[i] + ext[i] / 2 for i in range(len(nodes))],
        "errorConst": error_constants(order, m, p, nodes),
        "interpB": interp_tables(nodes)[0],
        "interpA": interp_tables(nodes)[1],
        "moments_v": m[:order + 1], "moments_r": p[:order + 1],
    }


def validate(order, T) -> list[str]:
    """Every check that must pass before a single line is written."""
    problems = []
    nodes = T["nodes"]
    top = nodes[-1]

    # 1. external oracle: the corrector IS Adams-Moulton
    lo, hi = top - 1, top
    w = quad_weights(nodes, lo, hi)
    prev = LG.row(nodes, T["moments_v"], top - 1)
    for i, k in enumerate(nodes):
        trap = F(1, 2) if k in (top - 1, top) else F(0)
        got = T["bCorrect"][i] - prev[i] + trap
        if got != w[i]:
            problems.append(
                f"order {order}: the corrector does not reduce to the "
                f"interpolatory quadrature at node {k}: {got} vs {w[i]}")
    if order in ADAMS_MOULTON:
        want = [F(s) for s in ADAMS_MOULTON[order]]
        if list(reversed(w)) != want:
            problems.append(
                f"order {order}: quadrature weights are not the classical "
                f"Adams-Moulton coefficients")

    # 2. two independent derivations
    import bits
    E = bits.generate(order)
    if E["bSummed"] != T["bSummed"] or E["aSummed"] != T["aSummed"]:
        problems.append(f"order {order}: the two derivations disagree")

    # 3. the defining property, on every monomial
    allnodes = nodes + [top + 1]
    for d in range(order + 1):
        a = {k: F(k) ** d for k in allnodes}
        s, S = {}, {}
        for n in allnodes:
            fr = LG.row(nodes, T["moments_v"], n)
            qr = LG.row(nodes, T["moments_r"], n)
            s[n] = F(n) ** (d + 1) / F(d + 1) - sum(
                fr[i] * a[k] for i, k in enumerate(nodes))
            S[n] = F(n) ** (d + 2) / F((d + 1) * (d + 2)) - sum(
                qr[i] * a[k] for i, k in enumerate(nodes))
        for n in allnodes[1:]:
            if s[n] - s[n - 1] != (a[n - 1] + a[n]) / 2:
                problems.append(f"order {order} degree {d}: first sum")
            if S[n] - S[n - 1] != s[n - 1] + a[n - 1] / 2:
                problems.append(f"order {order} degree {d}: second sum")

    # 3b. THE DENSE-OUTPUT TABLES, three ways, none of them self-referential.
    #     At sigma = 1 the single integral must reproduce the interpolatory
    #     weights over [0,1], computed independently; summing over the nodes
    #     must give exactly sigma, which is the P == 1 case; and the double
    #     integral summed must give exactly sigma^2/2. The last two fail
    #     loudly on a single wrong entry anywhere in the table.
    w01 = quad_weights(nodes, 0, 1)
    for i, row in enumerate(T["interpB"]):
        if sum(row) != w01[i]:
            problems.append(
                f"order {order}: interpB row {i} at sigma=1 is {sum(row)}, "
                f"not the quadrature weight {w01[i]}")
    nB = len(T["interpB"][0])
    totB = [sum(r[d] for r in T["interpB"]) for d in range(nB)]
    if totB != [F(0), F(1)] + [F(0)] * (nB - 2):
        problems.append(f"order {order}: interpB does not sum to sigma")
    nA = len(T["interpA"][0])
    totA = [sum(r[d] for r in T["interpA"]) for d in range(nA)]
    if totA != [F(0), F(0), F(1, 2)] + [F(0)] * (nA - 3):
        problems.append(f"order {order}: interpA does not sum to sigma^2/2")

    # 3c. THE STEP PREDICTOR, which is the row the kernel multiplies and
    #     therefore the one whose defect would show up as a wrong trajectory
    #     rather than as a wrong table. The summed velocity relation is
    #     v_n = h(s_n + bSummed(n) . a) and s_(n+1) = s_n + (a_n + a_(n+1))/2
    #     carries a_(n+1), which the predictor does not have. Extrapolating it
    #     off the stencil - exact for every polynomial the method claims -
    #     folds into the row as bPredictStep = bPredict + ext/2. Asserted here
    #     as EXACTNESS of the predicted velocity, not as an identity between
    #     two expressions, so a wrong extrapolation weight cannot cancel.
    for d in range(order + 1):
        a = [F(k) ** d for k in nodes]
        fr = LG.row(nodes, T["moments_v"], top)
        s_top = F(top) ** (d + 1) / F(d + 1) - sum(
            fr[i] * a[i] for i in range(len(nodes)))
        s_half = s_top + F(top) ** d / 2          # = s_(top+1) - a_(top+1)/2
        got = s_half + sum(T["bPredictStep"][i] * a[i]
                           for i in range(len(nodes)))
        want = F(top + 1) ** (d + 1) / F(d + 1)
        if got != want:
            problems.append(
                f"order {order} degree {d}: the step predictor gives {got}, "
                f"not the exact velocity {want}")
        # and the position predictor, which needs no extrapolation because
        # S_(n+1) closes before a_(n+1) is known
        qr = LG.row(nodes, T["moments_r"], top)
        S_top = F(top) ** (d + 2) / F((d + 1) * (d + 2)) - sum(
            qr[i] * a[i] for i in range(len(nodes)))
        gotR = S_top + s_half + sum(T["aPredict"][i] * a[i]
                                    for i in range(len(nodes)))
        wantR = F(top + 1) ** (d + 2) / F((d + 1) * (d + 2))
        if gotR != wantR:
            problems.append(
                f"order {order} degree {d}: the position predictor gives "
                f"{gotR}, not the exact position {wantR}")

    # 4. row-sum invariants
    for r in T["bSummed"]:
        if sum(r) != 0:
            problems.append(f"order {order}: a velocity row does not sum to 0")
    for r in T["aSummed"]:
        if sum(r) != F(1, 12):
            problems.append(f"order {order}: a position row does not sum to 1/12")

    # 5. the ordinate rows: exactness, and a published external oracle
    #     EXACTNESS IS THE DEFINING PROPERTY and is checked on every
    #     monomial the stencil can represent, for all four rows, against the
    #     integral computed in closed form rather than against another row.
    for deg in range(len(nodes)):
        for name, shift, dbl in (("bOrdPredict", 0, False),
                                 ("aOrdPredict", 0, True),
                                 ("bOrdCorrect", 1, False),
                                 ("aOrdCorrect", 1, True)):
            basis = [k + shift for k in nodes]
            got = sum(F(w) * F(k) ** deg
                      for w, k in zip(T[name], basis))
            lo_, hi_ = F(top), F(top + 1)
            m1 = (hi_ ** (deg + 1) - lo_ ** (deg + 1)) / F(deg + 1)
            if dbl:
                m2 = (hi_ ** (deg + 2) - lo_ ** (deg + 2)) / F(deg + 2)
                want = hi_ * m1 - m2
            else:
                want = m1
            if got != want:
                problems.append(
                    f"order {order}: {name} is not exact on u^{deg}: "
                    f"{got} vs {want}")
    if order in ADAMS_BASHFORTH:
        want = [F(x) for x in ADAMS_BASHFORTH[order]]
        if list(reversed(T["bOrdPredict"])) != want:
            problems.append(
                f"order {order}: bOrdPredict is not the classical "
                f"Adams-Bashforth row")
    if order in ADAMS_MOULTON:
        want = [F(x) for x in ADAMS_MOULTON[order]]
        if list(reversed(T["bOrdCorrect"])) != want:
            problems.append(
                f"order {order}: bOrdCorrect is not the classical "
                f"Adams-Moulton row")

    # 6. everything must fit int64, or the file must not be written
    for name in ("bSummed", "aSummed"):
        for r in T[name]:
            for x in r:
                if max(abs(x.numerator).bit_length(),
                       x.denominator.bit_length()) > 63:
                    problems.append(f"order {order}: {name} exceeds int64")
    return problems


# --------------------------------------------------------------------------
# the emitter
# --------------------------------------------------------------------------

def _wrap(tokens, indent, width=86):
    """Greedy wrap of one matrix row, MATLAB continuation style."""
    pad = " " * indent
    lines, cur = [], pad
    for tok in tokens:
        cand = pad + tok if cur.strip() == "" else cur + " " + tok
        if len(cand) > width - 4 and cur.strip() != "":
            lines.append(cur + " ...")
            cur = pad + "    " + tok
        else:
            cur = cand
    lines.append(cur)
    return lines


def _mat(rows, pick, indent=8):
    """An M-by-M matrix literal.

    ROWS ARE SEPARATED BY SEMICOLONS. Joining them with "..." alone builds a
    1-by-M^2 ROW VECTOR that looks right in the file and is the wrong shape at
    every use - the first version of this emitter did exactly that, and the
    lint that caught the line lengths would never have caught it.

    Every line is wrapped under the project's 88-column limit, because
    "buildtool coeff" regenerates this file and DIFFS it: a 350-character line
    makes the one diff that matters unreadable.
    """
    out = []
    for i, r in enumerate(rows):
        lines = _wrap([pick(x) for x in r], indent)
        if i < len(rows) - 1:
            lines[-1] = lines[-1] + "; ..."
        out.extend(lines)
    return "\n".join(out)


def _vec(r, pick, indent=8):
    """A 1-by-M row literal, wrapped."""
    return "\n".join(_wrap([pick(x) for x in r], indent))


LITERAL_SAFE = 2 ** 53


def _i64(v: int) -> str:
    """An int64 literal MATLAB will read EXACTLY.

    MATLAB parses a numeric literal as a DOUBLE before int64() sees it, so
    int64(-12798434136323813) silently yields ...812: the literal is 54 bits
    and a double holds 53. Every numerator past 2^53 in this file was being
    corrupted at load, and the corrupted value is a perfectly plausible
    integer that reduces to a perfectly plausible rational.

    Found because the shipped double and the conversion of the shipped
    rational disagreed by one ulp at order 14 - the test that exists only
    because decision D-29 stored the rationals as DATA. A comment could not
    have caught it.

    Values inside 2^53 stay plain, so the file stays readable and only the
    entries that need protection carry it.
    """
    if abs(v) < LITERAL_SAFE:
        return str(v)
    return f"iI64('{v}')"


def _num(x):
    return _i64(x.numerator)


def _den(x):
    return _i64(x.denominator)


def _dbl(x):
    return "%.17g" % to_double(x.numerator, x.denominator)


def emit_order(T) -> str:
    o = T["order"]
    lines = [f"function C = iOrder{o}()",
             f"%IORDER{o} Exact coefficient tables for order {o}."]
    lines.append(f"C.order = {o};")
    lines.append(f"C.half  = {T['half']};")
    lines.append(f"C.M     = {T['M']};")
    lines.append("C.nodes = [" + " ".join(str(k) for k in T["nodes"]) + "];")
    for name in ("bSummed", "aSummed"):
        rows = T[name]
        lines.append(f"C.{name}Num = int64([ ...")
        lines.append(_mat(rows, _num) + "]);")
        lines.append(f"C.{name}Den = int64([ ...")
        lines.append(_mat(rows, _den) + "]);")
        lines.append(f"C.{name} = [ ...")
        lines.append(_mat(rows, _dbl) + "];")
    for name in ("bPredict", "bPredictStep", "aPredict", "bCorrect",
                 "aCorrect", "bOrdPredict", "aOrdPredict", "bOrdCorrect",
                 "aOrdCorrect"):
        r = T[name]
        lines.append(f"C.{name}Num = int64([ ...")
        lines.append(_vec(r, _num) + "]);")
        lines.append(f"C.{name}Den = int64([ ...")
        lines.append(_vec(r, _den) + "]);")
        lines.append(f"C.{name} = [ ...")
        lines.append(_vec(r, _dbl) + "];")
    for name in ("interpB", "interpA"):
        rows = T[name]
        lines.append(f"C.{name}Num = int64([ ...")
        lines.append(_mat(rows, _num) + "]);")
        lines.append(f"C.{name}Den = int64([ ...")
        lines.append(_mat(rows, _den) + "]);")
        lines.append(f"C.{name} = [ ...")
        lines.append(_mat(rows, _dbl) + "];")
    ec = T["errorConst"]
    for key in sorted(ec):
        x = ec[key]
        lines.append(f"C.errorConstNum.{key} = int64({_num(x)});")
        lines.append(f"C.errorConstDen.{key} = int64({_den(x)});")
        lines.append(f"C.errorConst.{key} = {_dbl(x)};")
    lines.append("end")
    return "\n".join(lines)


HEADER = '''function C = coeffData(order)
%COEFFDATA Exact Gauss-Jackson coefficient tables. GENERATED - DO NOT EDIT.
%   Constant tables for the doubly summed Gauss-Jackson method, derived once
%   offline in exact rational arithmetic and frozen here. Design rule R2: the
%   coefficients are constants, not something solved at run time. The
%   predecessor toolbox solved the monomial system in double precision on
%   every call, at condition numbers reaching 2.2e12 by order 14; nothing in
%   this file was computed in floating point.
%
%   THIS FILE IS GENERATED, by either of two writers that produce the same
%   bytes: gjToolbox.coeffGenerate("write") and tools/python/coeff_reference.py.
%   tCoeffGenerate and "buildtool coeff" regenerate it and fail if the result
%   differs from what is committed. Do not edit it by hand: the next
%   regeneration will silently discard the edit.
%
%   WHAT IS STORED, AND WHY BOTH FORMS
%     <name>Num, <name>Den   the exact rational, as int64 pairs
%     <name>                 the CORRECTLY ROUNDED double
%   The doubles are what the kernels use. The rationals are kept as DATA
%   rather than as comments, so that gjToolbox.coeffVerify can check the two
%   against each other mechanically - a comment cannot be tested, and the
%   whole point of exact generation is lost if the conversion to double is
%   taken on trust. Note that double(Num)/double(Den) is NOT the right answer:
%   the numerators reach 59 bits, past the 53 a double holds exactly, so that
%   expression rounds both operands before dividing. The stored doubles come
%   from gjToolbox.Rat's long division.
%
%   SYNTAX
%     C = gjToolbox.coeffData(order)
%
%   INPUTS
%     order  double  [1 x 1]  Integration order, 2 to 14, even or odd.
%
%   OUTPUTS
%     C  struct  [1 x 1]  Fields, with M = order+1 and half = floor(order/2):
%       .order       double  [1 x 1]  the order
%       .half        double  [1 x 1]  floor(order/2)
%       .M           double  [1 x 1]  stencil size, order+1
%       .nodes       double  [1 x M]  node offsets, a ROW; odd orders TRAIL
%       .bSummed     double  [M x M]  velocity rows, n = nodes
%       .aSummed     double  [M x M]  position rows
%       .bPredict    double  [1 x M]  one-sided velocity predictor row
%       .bPredictStep double [1 x M]  the velocity predictor row the STEPPER
%                                     uses: bPredict plus half the Lagrange
%                                     weights that extrapolate a to node
%                                     top+1. The summed relation puts
%                                     a_(n+1)/2 inside s_(n+1) and the
%                                     predictor does not have a_(n+1), so it
%                                     extrapolates it - exactly, for every
%                                     polynomial the method integrates.
%       .aPredict    double  [1 x M]  one-sided position predictor row. No
%                                     step twin is needed: S_(n+1) closes
%                                     before a_(n+1) exists.
%       .bCorrect    double  [1 x M]  velocity corrector row, n = +half
%       .aCorrect    double  [1 x M]  position corrector row
%       .bOrdPredict double  [1 x M]  ORDINATE rows. These belong to the
%       .aOrdPredict double  [1 x M]  NON-summed Stormer-Cowell recursion
%       .bOrdCorrect double  [1 x M]  and no Gauss-Jackson kernel reads
%       .aOrdCorrect double  [1 x M]  them. They ship so that
%                                     gjToolbox.altStormerCowell can run the
%                                     ordinate form on this same stencil,
%                                     which is what turns "the summed form
%                                     does not drift and the ordinate form
%                                     does" from an assertion into a
%                                     measurement. b integrates once, a
%                                     twice; Predict is explicit on a basis
%                                     ending at the current node, Correct is
%                                     implicit on one ending at the new node.
%                                     The velocity rows are the classical
%                                     Adams-Bashforth and Adams-Moulton
%                                     coefficients and are checked against
%                                     published values.
%       .interpB     double  [M x (M+1)]  dense output in the fractional
%                                     step sigma in [0,1]: row k is
%                                     int_0^sigma L_k(u) du as a polynomial
%                                     in sigma, ascending
%       .interpA     double  [M x (M+2)]  the double integral, likewise
%       .errorConst  struct  [1 x 1]  leading error constants: vPredict,
%                                     vCorrect, rPredict, rCorrect
%       plus <name>Num and <name>Den for every one of the above.
%   Every row is a ROW vector, as listed; the tables are not reshaped to a
%   toolbox-wide orientation (decision D-319). NO KERNEL READS interpB,
%   interpA or any <name>Num/<name>Den: the Num/Den pairs exist for the tests
%   that grade each double against its rational, and interpB/interpA only
%   reach gjToolbox.coeffTables' .interp, which no kernel reads either.
%
%   ERRORS
%     gjToolbox:coeff:order   ORDER is outside the supported range.
%
%   ALGORITHM
%     A lookup. Nothing is solved here; see gjToolbox.coeffGenerate for the
%     derivation and gjToolbox.coeffVerify for the self-check.
%
%   EXAMPLE
%     C = gjToolbox.coeffData(8);
%     sum(C.bSummed, 2)      % exactly zero, to roundoff
%
%   REFERENCES
%     Berry, M. M. and Healy, L. M. (2004). Implementation of Gauss-Jackson
%     integration for orbit propagation. J. Astronaut. Sci. 52(3), 331-357.
%
%   See also GJTOOLBOX.COEFFGENERATE, GJTOOLBOX.COEFFTABLES, GJTOOLBOX.RAT.

%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for version and build
%   provenance.
%   GENERATED by gjToolbox.coeffGenerate or tools/python/coeff_reference.py
%   (the same bytes). Do not edit by hand.

arguments
    order (1, 1) double
end

switch order
'''


def emit() -> str:
    orders = list(range(2, 15))
    parts = [HEADER]
    for o in orders:
        parts.append(f"    case {o}\n        C = iOrder{o}();")
    parts.append("""    otherwise
        error('gjToolbox:coeff:order', ...
            ['No coefficient table for order %g. Supported: 2 to 14, even ' ...
             'and odd. The ceiling is exact-arithmetic capacity: the widest ' ...
             'exact coefficient is 59 bits at order 14 and 65 at order 15, ' ...
             'against the 63 an int64 holds.'], order);
end
end
""")
    for o in orders:
        parts.append("")
        parts.append("% " + "=" * 70)
        parts.append(emit_order(tables(o)))
    parts.append("")
    parts.append("%   Gauss-Jackson Toolbox - see gjToolbox.versionInfo for "
                 "version and build")
    parts.append("%   provenance.")
    parts.append("")
    parts.append("% " + "=" * 70)
    parts.append(I64_HELPER)
    parts.append("")
    parts.append("%   Generated 2026-08-23 22:30 UTC by Claude Opus 5 "
                 "(Anthropic).")
    return "\n".join(parts) + "\n"


def interp_check_fires() -> list[str]:
    """Prove the dense-output check fires on a wrong table.

    VALIDATION_GUIDE Part 3: no coverage claim from an instrument written in
    the same session as the thing it checks, unless it has been shown to fail
    on a known defect. This check WAS written in the same session, and its
    silence was quoted as evidence before it had ever been made to fail. This
    is the fixture that was owed.
    """
    problems = []
    for order in (2, 8, 14):
        T = tables(order)
        clean = validate(order, T)
        if clean:
            problems.append(f"order {order}: baseline not clean")
        # perturb ONE coefficient of ONE row by the smallest possible amount
        spoilt = {k: (list(map(list, v)) if k in ("interpB", "interpA")
                      else v) for k, v in T.items()}
        spoilt["interpB"][0][1] = spoilt["interpB"][0][1] + F(1, 10 ** 9)
        if not validate(order, spoilt):
            problems.append(
                f"order {order}: the dense-output check did NOT fire on a "
                f"perturbed interpB row - its silence means nothing")
        spoilt2 = {k: (list(map(list, v)) if k in ("interpB", "interpA")
                       else v) for k, v in T.items()}
        spoilt2["interpA"][0][2] = spoilt2["interpA"][0][2] + F(1, 10 ** 9)
        if not validate(order, spoilt2):
            problems.append(
                f"order {order}: the check did NOT fire on a perturbed "
                f"interpA row")
    return problems


def main(argv):
    if "--self-test" in argv:
        problems = interp_check_fires()
        for p in problems:
            print("SELF-TEST:", p)
        print("coeff_reference self-test:", "OK" if not problems else "FAILED")
        return 1 if problems else 0
    problems = []
    for o in range(2, 15):
        problems += validate(o, tables(o))
    if problems:
        for p in problems[:20]:
            print("VALIDATION:", p)
        print(f"REFUSING TO WRITE: {len(problems)} problem(s)")
        return 1
    text = emit()
    if "--check" in argv:
        current = TARGET.read_text(encoding="utf-8") if TARGET.exists() else ""
        if current != text:
            print("coeffData.m does not match the reference; regenerate it")
            return 1
        print("coeffData.m: OK")
        return 0
    TARGET.write_text(text, encoding="utf-8", newline="\n")   # LF everywhere
    print(f"validated orders 2..14, wrote {TARGET.relative_to(REPO_ROOT)} "
          f"({text.count(chr(10))} lines)")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv[1:]))
