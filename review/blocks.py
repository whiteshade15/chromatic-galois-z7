import os
"""Independent reviewer code: block graphs, chordality, A(q), B(q) as root multisets.

A block [c0, S] with terminals v ('v') and u ('u'), built literally from ENONCE.md.
Root multiset representation: Counter{a: mult} meaning prod (q - a)^mult.
"""
import json, itertools
from collections import Counter

def build_block(c0, S, tag=""):
    """Return (vertices, adjacency dict of sets) of the block H including terminals 'v','u'.
    Raises if some C_p would have negative size."""
    V = ['v', 'u']
    K = [('K', tag, i) for i in range(c0)]
    Cs = []
    for p in S:
        n = p - 1 - c0
        if n < 0:
            raise ValueError("negative clique size p-1-c0 for p=%d c0=%d" % (p, c0))
        Cs.append([('C', tag, p, i) for i in range(n)])
    interior = K + [x for C in Cs for x in C]
    if len(set(interior)) != len(interior):
        raise ValueError("duplicate S entries produce identical vertex names")
    V += interior
    adj = {x: set() for x in V}
    def e(a, b):
        assert a != b
        adj[a].add(b); adj[b].add(a)
    for x in interior:
        e(x, 'v'); e(x, 'u')
    for a, b in itertools.combinations(K, 2): e(a, b)
    for C in Cs:
        for a, b in itertools.combinations(C, 2): e(a, b)
        for a in K:
            for b in C: e(a, b)
    assert 'u' not in adj['v']
    return V, adj

def plus_edge(V, adj):
    adj2 = {x: set(s) for x, s in adj.items()}
    adj2['v'].add('u'); adj2['u'].add('v')
    return list(V), adj2

def contract(V, adj):
    """identify u into v (simple graph: no loop since v,u nonadjacent; parallel edges merged)."""
    assert 'u' not in adj['v']
    V2 = [x for x in V if x != 'u']
    adj2 = {x: set(s) - {'u'} for x, s in adj.items() if x != 'u'}
    for y in adj['u']:
        adj2['v'].add(y); adj2[y].add('v')
    return V2, adj2

def mcs_order(V, adj):
    """Maximum cardinality search; returns elimination order = reverse of visit order."""
    import heapq
    w = {x: 0 for x in V}
    done = set()
    heap = [(0, i, x) for i, x in enumerate(V)]
    idx = {x: i for i, x in enumerate(V)}
    heapq.heapify(heap)
    visit = []
    while heap:
        negw, _, x = heapq.heappop(heap)
        if x in done or -negw != w[x]:
            continue
        done.add(x); visit.append(x)
        for y in adj[x]:
            if y not in done:
                w[y] += 1
                heapq.heappush(heap, (-w[y], idx[y], y))
    assert len(visit) == len(V)
    return visit[::-1]

def check_peo(order, adj):
    """Golumbic test: order is a perfect elimination ordering iff for each x, with
    N+(x) its later neighbours and p the earliest of them, N+(x)-{p} subset of N+(p).
    Returns list of |N+(x)| if PEO, else None."""
    pos = {x: i for i, x in enumerate(order)}
    later = {x: {y for y in adj[x] if pos[y] > pos[x]} for x in order}
    degs = []
    for x in order:
        L = later[x]
        degs.append(len(L))
        if L:
            p = min(L, key=pos.get)
            if not (L - {p}) <= later[p]:
                return None
    return degs

def chrom_roots_chordal(V, adj):
    order = mcs_order(V, adj)
    degs = check_peo(order, adj)
    if degs is None:
        raise ValueError("not chordal")
    return Counter(degs)  # P = prod (q - d)

def sub(c1, c2):
    r = Counter(c1); r.subtract(c2)
    if any(v < 0 for v in r.values()):
        raise ValueError("division not exact")
    return +r

def AB_graph(c0, S):
    V, adj = build_block(c0, S)
    Va, adja = contract(V, adj)
    Vb, adjb = plus_edge(V, adj)
    PA = chrom_roots_chordal(Va, adja)
    PB = chrom_roots_chordal(Vb, adjb)
    A = sub(PA, Counter({0: 1}))
    B = sub(PB, Counter({0: 1, 1: 1}))
    return A, B, len(V) - 2

def AB_closed(c0, S):
    """Hand-derived: interior I = K_c0 join (disjoint union of cliques C_p); every interior vertex
    is adjacent to both terminals, so A(q)=P(I,q-1), B(q)=P(I,q-2),
    P(I,x)=(x)_{c0} * prod_p (x-c0)_{p-1-c0}."""
    def ff(shift, n):  # (q - shift)_n  roots shift, shift+1, ..., shift+n-1
        return Counter(range(shift, shift + n))
    A = ff(1, c0); B = ff(2, c0)
    for p in S:
        A += ff(1 + c0, p - 1 - c0); B += ff(2 + c0, p - 1 - c0)
    return A, B

def roots_eval(c, q):
    r = 1
    for a, m in c.items():
        r *= (q - a) ** m
    return r

def brute_AB(c0, S, q):
    V, adj = build_block(c0, S)
    inter = [x for x in V if x not in ('v', 'u')]
    def count(cv, cu):
        col = {'v': cv, 'u': cu}
        def rec(i):
            if i == len(inter):
                return 1
            x = inter[i]; tot = 0
            for c in range(q):
                if all(col.get(y) != c for y in adj[x]):
                    col[x] = c; tot += rec(i + 1); del col[x]
            return tot
        return rec(0)
    return count(0, 0), (count(0, 1) if q >= 2 else 0)

if __name__ == "__main__":
    sol = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)),"..","solution.json")))
    types = sorted({(c0, tuple(S)) for c0, S, m in sol["blocks"]})
    assert all(len(set(S)) == len(S) and all(p - 1 - c0 >= 0 for p in S) for c0, S, m in sol["blocks"])
    print("distinct block types:", len(types), "of", len(sol["blocks"]), "triples")
    for c0, S in types:
        A, B, n = AB_graph(c0, list(S))
        A2, B2 = AB_closed(c0, S)
        assert A == A2 and B == B2, (c0, S)
        assert sum(B.values()) == n and sum(A.values()) == n
    print("graph-based (MCS+PEO) A,B == closed form for all types: OK")
    tiny = [(0, [2]), (0, [3]), (1, [3]), (0, [2, 3]), (1, [3, 4]), (2, [4, 5]), (1, [2, 3])]
    for c0, S in tiny:
        A, B, n = AB_graph(c0, S)
        for q in range(1, 7):
            a, b = brute_AB(c0, S, q)
            assert a == roots_eval(A, q), (c0, S, q)
            if q >= 2:
                assert b == roots_eval(B, q), (c0, S, q)
    print("brute-force A,B on tiny blocks q=1..6: OK", tiny)
