"""Second derivation path: Lagrange evaluation of the functional.

NO LINEAR SOLVE AT ALL.  A polynomial of degree <= order is its own Lagrange
expansion,  a(u) = sum_k a(k) L_k(u),  so for ANY linear functional Phi

        Phi(a) = sum_k a(k) Phi(L_k)      =>      row_k = Phi(L_k).

The row IS the functional evaluated on the Lagrange basis.  With
Phi = g o E^n this is  row_k = g(L_k(. + n)),  and L_k(u+n) is a product of
(u - (j-n)) over j != k divided by the integer prod(k-j): integer elementary
symmetric functions over a small denominator.
"""
from fractions import Fraction as F
import derive as D

PEAK = {"bits": 0, "where": ""}
def note(x, where):
    b = max(abs(x.numerator).bit_length(), x.denominator.bit_length()) \
        if isinstance(x, F) else abs(x).bit_length()
    if b > PEAK["bits"]:
        PEAK["bits"] = b; PEAK["where"] = where
    return x

def poly_from_roots(roots):
    """Monic integer polynomial coefficients, ascending, from integer roots."""
    c = [1]
    for r in roots:
        new = [0] * (len(c) + 1)
        for i, ci in enumerate(c):
            new[i]     -= r * ci
            new[i + 1] += ci
        c = [note(x, "symmetric-function") for x in new]
    return c

def row(nodes, moments, n):
    out = []
    for k in nodes:
        others = [j for j in nodes if j != k]
        coeffs = poly_from_roots([j - n for j in others])
        denom = 1
        for j in others:
            denom *= (k - j)
        note(denom, "lagrange-denominator")
        acc = F(0)
        for d, c in enumerate(coeffs):
            acc = note(acc + moments[d] * c, "moment-contraction")
        out.append(note(acc / denom, "row-entry"))
    return out

def generate(order):
    PEAK["bits"] = 0; PEAK["where"] = ""
    nodes, half = D.stencil(order); top = nodes[-1]
    m = D.velocity_moments(order + 4)
    p = D.position_moments(order + 2, m)
    for x in m[:order+1] + p[:order+1]:
        note(x, "moments")
    return dict(order=order, half=half, nodes=nodes,
                bSummed=[row(nodes, m, n) for n in nodes],
                aSummed=[row(nodes, p, n) for n in nodes],
                bCorrect=row(nodes, m, top),   aCorrect=row(nodes, p, top),
                bPredict=row(nodes, m, top+1), aPredict=row(nodes, p, top+1),
                m=m, p=p, bits=PEAK["bits"], where=PEAK["where"])

if __name__ == "__main__":
    import bits as G
    print(" order | Lagrange | elimination | spec | headroom | agree")
    spec = {4: 11, 6: 20, 8: 28, 10: 36, 12: 51, 14: 56, 16: 70}
    for order in range(2, 17):
        L = generate(order)
        E = G.generate(order)
        same = (L["bSummed"] == E["bSummed"] and L["aSummed"] == E["aSummed"]
                and L["bPredict"] == E["bPredict"] and L["aPredict"] == E["aPredict"])
        print(f"  {order:4d} | {L['bits']:8d} | {E['bits']:11d} | "
              f"{str(spec.get(order,'')):>4} | {63-L['bits']:8d} | {same}")
