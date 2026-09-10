#!/usr/bin/env python3
"""Mirror of gjToolbox.coeffVerify -- the Tier-B pre-validation of L1.3.

WHAT IT IS FOR
    The authoring sessions have no MATLAB, so every numerical claim the
    verifier makes has to be reproduced here first.  This module is a
    line-for-line transcription of ``coeffVerify.m``: the same tolerances,
    computed the same way, from the same shipped doubles.  If it and MATLAB
    ever disagree, one of them is wrong and the disagreement is the finding.

WHAT IT IS NOT
    It is not a second implementation of the mathematics.  It reads the
    committed ``coeffData.m`` through ``coeff_reference.tables`` rounded to
    double -- the same numbers the .m file holds, since both come from the
    same correctly rounded conversion -- and applies the verifier's rules.

Generated 2026-09-10 10:20 UTC by Claude Opus 5 (Anthropic).
"""

from __future__ import annotations

import math

import coeff_reference as CR

FIELDS_VEC = ("bPredict", "bPredictStep", "aPredict", "bCorrect", "aCorrect")


def shipped(order):
    """The doubles a MATLAB kernel would read, for one order."""
    T = CR.tables(order)
    C = {"order": order, "half": T["half"], "M": T["M"], "nodes": T["nodes"]}
    for name in ("bSummed", "aSummed"):
        C[name] = [[float(x) for x in row] for row in T[name]]
    for name in FIELDS_VEC:
        C[name] = [float(x) for x in T[name]]
    C["errorConst"] = {k: float(v) for k, v in T["errorConst"].items()}
    return C


def _dot(row, vals):
    return sum(r * v for r, v in zip(row, vals))


EPS = 2.220446049250313e-16


def _roundoff(M, budget):
    return 8 * M * EPS * budget


class _Worst:
    def __init__(self):
        self.res = 0.0
        self.tol = 0.0
        self.ratio = 0.0

    def offer(self, res, tol):
        ratio = res / max(tol, 5e-324)
        if ratio > self.ratio:
            self.res, self.tol, self.ratio = res, tol, ratio


def _horner(w, x):
    y = 0.0
    ay = 0.0
    for c in reversed(w):
        y = y * x + c
        ay = ay * abs(x) + abs(c)
    return y, ay


def exactness(C):
    nodes, M = C["nodes"], C["M"]
    sc = max(abs(k) for k in nodes)
    worst = _Worst()
    for d in range(C["order"] + 1):
        a = [(k / sc) ** d for k in nodes]
        vEx = [(k / sc) ** d * k / (d + 1) for k in nodes]
        rEx = [(k / sc) ** d * k ** 2 / ((d + 1) * (d + 2)) for k in nodes]
        magB = [sum(abs(c * v) for c, v in zip(C["bSummed"][i], a))
                for i in range(M)]
        magA = [sum(abs(c * v) for c, v in zip(C["aSummed"][i], a))
                for i in range(M)]
        s = [vEx[i] - _dot(C["bSummed"][i], a) for i in range(M)]
        S = [rEx[i] - _dot(C["aSummed"][i], a) for i in range(M)]
        for i in range(1, M):
            d1 = (s[i] - s[i - 1]) - (a[i - 1] + a[i]) / 2
            d2 = (S[i] - S[i - 1]) - (s[i - 1] + a[i - 1] / 2)
            b1 = (magB[i] + magB[i - 1] + abs(vEx[i]) + abs(vEx[i - 1])
                  + abs(a[i - 1]) + abs(a[i]))
            b2 = (magA[i] + magA[i - 1] + abs(rEx[i]) + abs(rEx[i - 1])
                  + abs(s[i - 1]) + magB[i - 1] + abs(a[i - 1]))
            worst.offer(abs(d1), _roundoff(M, b1))
            worst.offer(abs(d2), _roundoff(M, b2))
    return worst


def symmetry(C):
    if C["order"] % 2:
        return None
    M = C["M"]
    db = max(abs(C["bSummed"][i][k] + C["bSummed"][M - 1 - i][M - 1 - k])
             for i in range(M) for k in range(M))
    da = max(abs(C["aSummed"][i][k] - C["aSummed"][M - 1 - i][M - 1 - k])
             for i in range(M) for k in range(M))
    return max(db, da)


def shift_invariance(C):
    w = [1 / (d + 1) for d in range(C["order"] + 1)]
    nodes, M = C["nodes"], C["M"]
    sc = max(abs(k) for k in nodes)
    worst = _Worst()
    for i in range(M):
        pv, av = zip(*(_horner(w, u / sc) for u in nodes))
        base = _dot(C["bSummed"][i], pv)
        baseA = _dot(C["aSummed"][i], pv)
        magBi = sum(abs(c) * v for c, v in zip(C["bSummed"][i], av))
        magAi = sum(abs(c) * v for c, v in zip(C["aSummed"][i], av))
        for j in range(M):
            pj, aj = zip(*(_horner(w, (u + nodes[i] - nodes[j]) / sc)
                           for u in nodes))
            db = _dot(C["bSummed"][j], pj) - base
            da = _dot(C["aSummed"][j], pj) - baseA
            bb = sum(abs(c) * v for c, v in zip(C["bSummed"][j], aj)) + magBi
            ba = sum(abs(c) * v for c, v in zip(C["aSummed"][j], aj)) + magAi
            worst.offer(abs(db), _roundoff(M, bb))
            worst.offer(abs(da), _roundoff(M, ba))
    return worst


def index_step(C, degree):
    """One predictor-corrector step in index units, h = 1."""
    nodes, top = C["nodes"], C["nodes"][-1]
    sc = max(abs(k) for k in nodes)
    q = degree
    aF = lambda u: (u / sc) ** q
    vF = lambda u: u * (u / sc) ** q / (q + 1)
    rF = lambda u: u * u * (u / sc) ** q / ((q + 1) * (q + 2))
    A = [aF(u) for u in nodes]
    st = {}
    st["sTop"] = vF(top) - _dot(C["bSummed"][-1], A)
    st["STop"] = rF(top) - _dot(C["aSummed"][-1], A)
    sHalf = st["sTop"] + A[-1] / 2
    SNext = st["STop"] + sHalf
    st["vPred"] = sHalf + _dot(C["bPredictStep"], A)
    st["rPred"] = SNext + _dot(C["aPredict"], A)
    aNext = aF(top + 1)
    A2 = A[1:] + [aNext]
    st["vCorr"] = sHalf + aNext / 2 + _dot(C["bCorrect"], A2)
    st["rCorr"] = SNext + _dot(C["aCorrect"], A2)
    st["vExact"] = vF(top + 1)
    st["rExact"] = rF(top + 1)
    st["magPredV"] = (sum(abs(c * v) for c, v in zip(C["bPredictStep"], A))
                      + abs(st["sTop"]) + abs(A[-1]))
    st["magPredR"] = (sum(abs(c * v) for c, v in zip(C["aPredict"], A))
                      + abs(st["STop"]) + abs(st["sTop"]))
    st["magCorrV"] = (sum(abs(c * v) for c, v in zip(C["bCorrect"], A2))
                      + abs(st["sTop"]) + abs(aNext))
    st["magCorrR"] = (sum(abs(c * v) for c, v in zip(C["aCorrect"], A2))
                      + abs(st["STop"]) + abs(st["sTop"]))
    st["scale"] = sc
    return st


def one_step(C):
    worst = _Worst()
    M = C["M"]
    for d in range(C["order"] + 1):
        st = index_step(C, d)
        worst.offer(abs(st["vPred"] - st["vExact"]),
                    _roundoff(M, st["magPredV"] + abs(st["vExact"])))
        worst.offer(abs(st["rPred"] - st["rExact"]),
                    _roundoff(M, st["magPredR"] + abs(st["rExact"])))
        worst.offer(abs(st["vCorr"] - st["vExact"]),
                    _roundoff(M, st["magCorrV"] + abs(st["vExact"])))
        worst.offer(abs(st["rCorr"] - st["rExact"]),
                    _roundoff(M, st["magCorrR"] + abs(st["rExact"])))
    return worst.res, worst.tol


def error_constants(C):
    q = C["order"] + 1
    st = index_step(C, q)
    f = math.factorial(q) / st["scale"] ** q
    E = C["errorConst"]
    omega = 1.0
    for k in C["nodes"]:
        omega *= (C["nodes"][-1] + 1 - k)
    M = C["M"]
    worst = _Worst()
    worst.offer(abs((st["rCorr"] - st["rExact"]) - f * E["vCorrect"]),
                _roundoff(M, st["magCorrR"] + abs(st["rExact"])
                          + abs(f * E["vCorrect"])))
    worst.offer(abs((st["rPred"] - st["rExact"])
                    - f * (E["rCorrect"] + E["vCorrect"] - E["rPredict"])),
                _roundoff(M, st["magPredR"] + abs(st["rExact"])
                          + f * (abs(E["rCorrect"]) + abs(E["vCorrect"])
                                 + abs(E["rPredict"]))))
    worst.offer(abs((st["vPred"] - st["vExact"])
                    - (f * (E["vCorrect"] - E["vPredict"])
                       - omega / (2 * st["scale"] ** q))),
                _roundoff(M, st["magPredV"] + abs(st["vExact"])
                          + f * (abs(E["vCorrect"]) + abs(E["vPredict"]))
                          + abs(omega) / (2 * st["scale"] ** q)))
    worst.offer(abs(st["vCorr"] - st["vExact"]),
                _roundoff(M, st["magCorrV"] + abs(st["vExact"])))
    lte = (E["vCorrect"] / (E["rPredict"] - E["rCorrect"])
           * (st["rCorr"] - st["rPred"]))
    resM = abs(lte - (st["rCorr"] - st["rExact"]))
    tolM = _roundoff(M, abs(lte) + st["magCorrR"] + st["magPredR"]
                     + abs(st["rExact"]))
    return worst, resM, tolM


def extrapolation(nodes):
    M = len(nodes)
    x = nodes[-1] + 1
    out = []
    for k in nodes:
        num = den = 1.0
        for j in nodes:
            if j != k:
                num *= (x - j)
                den *= (k - j)
        out.append(num / den)
    return out


def row_identities(C):
    M = C["M"]
    worst = _Worst()
    for i in range(M):
        worst.offer(abs(sum(C["bSummed"][i])),
                    _roundoff(M, sum(abs(v) for v in C["bSummed"][i])))
        worst.offer(abs(sum(C["aSummed"][i]) - 1 / 12),
                    _roundoff(M, sum(abs(v) for v in C["aSummed"][i]) + 1 / 12))
    for nm in ("bPredict", "bCorrect"):
        worst.offer(abs(sum(C[nm])),
                    _roundoff(M, sum(abs(v) for v in C[nm])))
    for nm in ("aPredict", "aCorrect"):
        worst.offer(abs(sum(C[nm]) - 1 / 12),
                    _roundoff(M, sum(abs(v) for v in C[nm]) + 1 / 12))
    worst.offer(abs(sum(C["bPredictStep"]) - 0.5),
                _roundoff(M, sum(abs(v) for v in C["bPredictStep"]) + 0.5))
    exact = _Worst()
    exact.offer(max(abs(a - b) for a, b in
                    zip(C["bCorrect"], C["bSummed"][-1])), 0.0)
    exact.offer(max(abs(a - b) for a, b in
                    zip(C["aCorrect"], C["aSummed"][-1])), 0.0)
    ext = extrapolation(C["nodes"])
    diff = max(abs(st - (bp + e / 2)) for st, bp, e in
               zip(C["bPredictStep"], C["bPredict"], ext))
    exact.offer(diff, max(math.ulp(v) for v in C["bPredictStep"]))
    return worst, exact


def verify(order):
    """The whole report for one order, as (name, residual, tolerance, ok)."""
    return verify_tables(shipped(order))


def verify_tables(C):
    """The same, from a table set already in hand - what fault injection uses."""
    rows = []
    w = exactness(C)
    rows.append(("exactness, summed recursions", w.res, w.tol, w.res <= w.tol))
    sym = symmetry(C)
    if sym is None:
        rows.append(("symmetry (n/a: odd stencil trails)",
                     float("nan"), 0.0, True))
    else:
        rows.append(("symmetry, reversed stencil", sym, 0.0, sym <= 0.0))
    w = shift_invariance(C)
    rows.append(("shift invariance", w.res, w.tol, w.res <= w.tol))
    res, tol = one_step(C)
    rows.append(("predictor and corrector, one step", res, tol, res <= tol))
    w, resM, tolM = error_constants(C)
    rows.append(("error constants, one-step defects", w.res, w.tol,
                 w.res <= w.tol))
    rows.append(("Milne device reproduces the defect", resM, tolM,
                 resM <= tolM))
    w, ex = row_identities(C)
    rows.append(("row identities, sums", w.res, w.tol, w.res <= w.tol))
    rows.append(("row identities, exact and ulp", ex.res, ex.tol,
                 ex.res <= ex.tol))
    return rows


def main():
    bad = 0
    for order in range(2, 15):
        for name, res, tol, ok in verify(order):
            margin = "" if math.isnan(res) or tol == 0 else \
                f"  margin {tol / max(res, 5e-324):8.1f}x"
            print(f"{'ok  ' if ok else 'FAIL'} order {order:2d}  {name:36s}"
                  f"{res:12.4e} <= {tol:12.4e}{margin}")
            bad += not ok
    print("failures:", bad)
    return 1 if bad else 0


if __name__ == "__main__":
    raise SystemExit(main())
