"""First checker: assemble q + sum m (R-1) exactly and test the septic factor. Needs cypari2."""
import json, os
import cypari2
pari = cypari2.Pari()
d = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "solution.json")))
fc, blocks = d["f"], d["blocks"]
q = pari('q')
K = sum(m for _, _, m in blocks)
g = q
for c0, S, m in blocks:
    R = (q - 1) * (q - 1 - c0) ** (len(S) - 1)
    for p in S:
        R = R / (q - p)
    g += m * (R - 1)
num = pari.numerator(g); den = pari.denominator(g)
print('K (number of blocks)', K)
print('numerator of q + sum(R_j - 1) equals f:', num == pari.Pol(fc, 'q'))
print('denominator', pari.factor(den))
print('vertices', 1 + K + sum(m * (c0 + sum(p - 1 - c0 for p in S)) for c0, S, m in blocks))
fx = pari.Pol(fc)
print('f irreducible', pari.polisirreducible(fx) == 1, '| polgalois', pari.polgalois(fx))
print('field isomorphic to polsubcyclo(29,7):', pari.nfisisom(fx, pari('polsubcyclo(29,7)')) != 0)
print('automorphisms of Q[x]/(f):', len(pari.nfgaloisconj(fx)))
print('roots', [round(float(pari.real(r)), 3) for r in pari.polroots(fx)])
