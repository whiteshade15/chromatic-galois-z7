import os
"""Task 4: Galois group of f is Z/7Z, by several independent arguments (PARI/GP via cypari2)."""
import json
import cypari2
pari = cypari2.Pari()
sol = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","solution.json")))
f = pari("Pol(%s)" % sol["f"])
print("f =", f)
assert pari.polisirreducible(f)
print("[1] irreducible over Q: OK")
# (2) normality: f splits completely over Q[x]/(f)  => splitting field has degree 7 => group of order 7 = Z/7
nf = pari.nfinit(pari.subst(f, "x", "y"))
fa = pari.nffactor(nf, f)
degs = [int(pari.poldegree(fa[i, 0])) for i in range(pari.matsize(fa)[0])]
print("[2] factor degrees of f over Q(alpha):", degs)
assert degs == [1] * 7
print("    -> Q(alpha) is normal of degree 7, Gal = group of order 7 = Z/7Z: OK")
# (3) PARI's polgalois (resolvent method, independent of 2)
g = pari.polgalois(f)
print("[3] polgalois:", g)
assert int(g[0]) == 7
# (4) isomorphic to degree-7 subfield of Q(zeta_29)
h = pari.polsubcyclo(29, 7)
if h.type() == "t_VEC":
    assert len(h) == 1; h = h[0]
iso = pari.nfisisom(f, h)
print("[4] polsubcyclo(29,7) =", h, " nfisisom nonzero:", iso != 0)
assert iso != 0
d = pari.nfdisc(f)
print("    field discriminant =", d, "= 29^6 ?", d == pari(29) ** 6)
# (5) discriminant of f is a square (group inside A7)
D = pari.poldisc(f)
print("[5] poldisc(f) square:", bool(pari.issquare(D)), " factor:", pari.factor(D))
assert pari.issquare(D)
# (6) Frobenius cycle types mod primes
stats = {}
for p in pari.primes(3000):
    p = int(p)
    if int(D) % p == 0:
        continue
    fm = pari.factormod(f, p)
    ct = tuple(sorted(int(pari.poldegree(fm[i, 0])) for i in range(pari.matsize(fm)[0])))
    stats[ct] = stats.get(ct, 0) + 1
print("[6] Frobenius cycle types for unramified p among first 3000 primes:", stats)
assert set(stats) <= {(1,) * 7, (7,)}
# (7) the splitting primes should be exactly p = +-1 mod 29 class of 7th powers: p^4 == 1 mod 29
bad = [int(p) for p in pari.primes(3000) if int(p) != 29 and int(D) % int(p) != 0 and
       ((pow(int(p), 4, 29) == 1) != (int(pari.matsize(pari.factormod(f, int(p)))[0]) == 7))]
print("[7] p splits completely <=> p^4 = 1 mod 29 (subgroup of order 4 of (Z/29)^*, index 7): mismatches =", bad)
assert not bad
print("ALL GALOIS CHECKS OK")
