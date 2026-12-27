import os
"""Assemble P_G(q) = (q)_K * prod_j B_j * (q + sum_j (R_j - 1)) exactly, with A_j,B_j from blocks.AB_graph."""
import json, sys
from collections import Counter
from fractions import Fraction
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from blocks import AB_graph, sub, roots_eval
import cypari2
pari = cypari2.Pari(); pari.allocatemem(2 * 10**9)

def poly(c):
    """prod (x - a)^m as a PARI polynomial (built by explicit multiplication)."""
    r = pari("1")
    for a, m in c.items():
        r *= pari("x - %d" % a) ** m
    return r

def assemble(blocks):
    K = sum(m for _, _, m in blocks)
    nverts = 1 + K
    lin = Counter(range(K))           # (q)_K
    terms = []
    for c0, S, m in blocks:
        A, B, n = AB_graph(c0, list(S))
        nverts += m * n
        for a, mu in B.items():
            lin[a] += m * mu          # prod B_j
        common = A & B
        terms.append((sub(A, common), sub(B, common), m))
    D = Counter()
    for a, b, m in terms:
        D |= b                        # lcm of reduced denominators
    lin = sub(lin, D)                 # raises if D does not divide prod B_j
    x = pari("x")
    Dp = poly(D)
    N = x * Dp
    for a, b, m in terms:
        N += m * (poly(a) * poly(sub(D, b)) - Dp)
    return K, nverts, lin, D, N, terms

def P_direct(blocks, q):
    """Exact value of (q)_K prod B (q + sum(R-1)) at integer q via Fractions (no simplification)."""
    K = sum(m for _, _, m in blocks)
    val = Fraction(1)
    for i in range(K): val *= (q - i)
    s = Fraction(q)
    for c0, S, m in blocks:
        A, B, n = AB_graph(c0, list(S))
        a, b = roots_eval(A, q), roots_eval(B, q)
        val *= Fraction(b) ** m
        s += m * (Fraction(a, b) - 1)
    return val * s

if __name__ == "__main__":
    sol = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","solution.json")))
    blocks = sol["blocks"]
    K, nv, lin, D, N, terms = assemble(blocks)
    print("K =", K, " vertices =", nv)
    assert K == 17451 and nv == 328575
    f = pari("Pol(%s)" % sol["f"])
    print("deg D =", sum(D.values()), " deg N =", pari.poldegree(N), " lc(N) =", pari.pollead(N))
    fa = pari.factor(N)
    nonlin = []
    for i in range(pari.matsize(fa)[0]):
        g, e = fa[i, 0], fa[i, 1]
        if pari.poldegree(g) == 1:
            assert pari.pollead(g) == 1
            lin[int(-pari.polcoef(g, 0))] += int(e)
        else:
            nonlin.append((g, e))
    print("non-linear factors of N:", nonlin)
    assert len(nonlin) == 1 and nonlin[0][1] == 1 and nonlin[0][0] == f
    total_deg = sum(lin.values()) + 7
    print("total degree =", total_deg, " min/max linear root =", min(lin), max(lin),
          " all linear roots integers >= 0:", all(isinstance(a, int) and a >= 0 for a in lin))
    assert total_deg == nv
    # cross-check: factored form vs direct formula evaluation at a few integers
    for q in [1000, 20000, 400000]:
        v1 = roots_eval(lin, q) * int(pari.subst(f, "x", q))
        v2 = P_direct(blocks, q)
        assert v2.denominator == 1 and v1 == v2.numerator, q
    print("factored P_G matches direct formula at q in {1000, 20000, 400000}: OK")
    print("P_G(q) = prod (q-a)^m over", len(lin), "distinct integer roots  *  f(q)")
