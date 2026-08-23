"""Measure the worst-case int64 intermediate width of the exact elimination."""
from fractions import Fraction as F
from math import comb
import derive as D

PEAK = {"bits": 0, "where": ""}

def note(x, where):
    b = max(x.numerator.bit_length(), x.denominator.bit_length())
    if b > PEAK["bits"]:
        PEAK["bits"] = b; PEAK["where"] = where
    return x

def solve_many(nodes, rhs_cols, tag):
    """One elimination, many right-hand sides. Returns list of solution vectors."""
    n = len(nodes)
    A = [[note(F(nodes[k])**d, f"{tag}:vandermonde") for k in range(n)] for d in range(n)]
    B = [[note(F(c[d]), f"{tag}:rhs") for c in rhs_cols] for d in range(n)]
    for i in range(n):
        piv = next(r for r in range(i, n) if A[r][i] != 0)
        A[i], A[piv] = A[piv], A[i]; B[i], B[piv] = B[piv], B[i]
        for r in range(i + 1, n):
            if A[r][i] == 0: continue
            fac = note(A[r][i] / A[i][i], f"{tag}:multiplier")
            for c in range(i, n):
                A[r][c] = note(A[r][c] - fac * A[i][c], f"{tag}:eliminate")
            for c in range(len(rhs_cols)):
                B[r][c] = note(B[r][c] - fac * B[i][c], f"{tag}:eliminate-rhs")
    out = [[F(0)]*n for _ in rhs_cols]
    for c in range(len(rhs_cols)):
        for i in reversed(range(n)):
            acc = B[i][c]
            for j in range(i + 1, n):
                acc = note(acc - A[i][j] * out[c][j], f"{tag}:backsub")
            out[c][i] = note(acc / A[i][i], f"{tag}:backsub-divide")
    return out

def rhs_for(moments, n, order):
    return [sum(comb(d, j) * F(n)**(d-j) * moments[j] for j in range(d+1))
            for d in range(order + 1)]

def generate(order):
    PEAK["bits"] = 0; PEAK["where"] = ""
    nodes, half = D.stencil(order); top = nodes[-1]
    m = D.velocity_moments(order + 4)
    p = D.position_moments(order + 2, m)
    for x in m[:order+1] + p[:order+1]:
        note(x, "moments")
    rows_n = nodes + [top + 1]
    bs = solve_many(nodes, [rhs_for(m[:order+1], n, order) for n in rows_n], "b")
    as_ = solve_many(nodes, [rhs_for(p[:order+1], n, order) for n in rows_n], "a")
    return dict(order=order, half=half, nodes=nodes,
                bSummed=bs[:len(nodes)], bPredict=bs[-1],
                aSummed=as_[:len(nodes)], aPredict=as_[-1],
                bCorrect=bs[len(nodes)-1], aCorrect=as_[len(nodes)-1],
                m=m, p=p, bits=PEAK["bits"], where=PEAK["where"])

if __name__ == "__main__":
    spec = {4: 11, 6: 20, 8: 28, 10: 36, 12: 51, 14: 56, 16: 70}
    print(" order | measured | spec | headroom to 63 | worst at")
    for order in list(range(2, 17)):
        T = generate(order)
        s = spec.get(order, "")
        print(f"  {order:4d} | {T['bits']:8d} | {str(s):>4} | {63 - T['bits']:14d} | {T['where']}")
