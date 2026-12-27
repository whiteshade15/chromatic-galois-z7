# A graph whose chromatic polynomial has Galois group Z/7

**Question** (K. Morgan, *Galois groups of chromatic polynomials*, LMS J. Comput. Math. 15 (2012), Problem 2):
is there a graph whose chromatic polynomial has Galois group C(n) for odd n ≥ 5?
Gilmore realised n = 5. Cosme-Álvarez and Zenteno (arXiv:2611.37797, December 2026, §3.1 and Table 1)
list Z/7 and every odd n > 5 as open. The Galois group is that of the whole chromatic polynomial over Q.

**Result.** The graph G described in `solution.json` (328,575 vertices) has chromatic polynomial

P(G, q) = (product of factors q − a, a an integer from 0 to 17450) × f(q),

f(q) = q^7 − 1507 q^6 + 909921 q^5 − 281385035 q^4 + 47292141035 q^3 − 4221090589521 q^2 + 179035412755507 q − 2701261863830401.

f is irreducible, f splits into linear factors over Q[x]/(f), and Q[x]/(f) is the degree-7 subfield of Q(ζ_29).
All other factors are linear, so **Gal(P(G, q)/Q) ≅ Z/7Z**. This answers Problem 2 for n = 7.
It says nothing about n = 9, 11, ….

**Caveat on novelty.** We found no earlier realisation of Z/7 in the sources we read (the two preprints above,
arXiv and web searches, December 2026). Gilmore's 2015 Waikato master's thesis, which realised Z/5,
**could not be read**, so we cannot exclude that it, or other work we missed, already contains this case.

## The graph

`solution.json` has `blocks`, a list of triples `[c0, S, m]`. G is built as follows.
- One apex vertex v.
- For each triple, m copies of a block. Each copy has a new vertex u, a clique K_{c0}, and, for each p in S,
  a clique C_p on p − 1 − c0 vertices. Every vertex of K_{c0} and of each C_p is adjacent to v and u.
  K_{c0} is joined to every C_p of its block, and the C_p of a block are not joined to each other.
- The K = 17,451 vertices u form a clique. v is adjacent to no u.

## Why it works

By Lemma 10 of Qin and Zhang (arXiv:2612.25865, a complete characterisation of chromatic roots),
P(G, q) = (q)_K · Π_j B_j(q) · (q + Σ_j (R_j(q) − 1)). Here A_j and B_j count the extensions of a block when
v and u_j have equal or distinct colours, and R_j = A_j/B_j. The proof is a few lines and is written out in `review/REVIEW.md` §1.
For our blocks B_j is a product of linear factors, and R = (q − 1)(q − 1 − c0)^{|S|−1} / Π_{p∈S}(q − p).
We chose the blocks so that the numerator of q + Σ(R_j − 1) is exactly f, with denominator
(q − 2)(q − 65)(q − 76)(q − 126)(q − 244)(q − 994).

How the blocks were found (`search/`):
- With six simple poles, the residues are forced by f, so finding the blocks is an integer program.
- Every block has R(1) = 0, so f(1) / Π(1 − β) = 1 − K must be an integer. We met this condition by taking
  f to be the characteristic polynomial of 1 + 30γ, with γ in the ring of integers of the field (2, 3 and 5 are inert).
- The integer program was solved through a lattice reformulation: an integer kernel basis, then an integer program with inequalities only.

## Check it

    pip install cypari2
    sh run_checks.sh        # about 3 minutes, no randomness; compare with expected_output.txt

- `verify.py` is the first checker.
- `review/` is a second check written separately by another AI agent, which did not see the first checker.
  - It builds each of the 30 block types from its edge list and computes A and B through chordal elimination orderings.
  - It compares the whole pipeline against brute-force chromatic polynomials of small graphs of the same kind.
  - It assembles P(G, q) exactly: its degree equals the number of vertices, and numerical values agree.
  - It proves the Galois group in several independent ways (normality, isomorphism with the subfield of Q(ζ_29),
    square discriminant, Frobenius cycle types).
- The computations rely on PARI/GP (through cypari2) for factorisation and field isomorphism.

## Credits

Work done by Cyrus White (whiteshade15) with AI assistance (Claude, Anthropic). The search, the proof and both checkers were produced by AI agents.
Construction lemma: Z. Qin and M. Zhang, arXiv:2612.25865. Problem: K. Morgan (2012).
