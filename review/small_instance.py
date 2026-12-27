import os
"""Task 5: brute-force chromatic polynomial of small analogous instances of G vs the formula pipeline."""
import sys, itertools, random
from fractions import Fraction
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from blocks import build_block
from assemble import assemble, pari
from collections import Counter

def build_G(blocks):
    """Literal construction of G from ENONCE.md."""
    adj = {'v': set()}
    us = []
    j = 0
    for c0, S, m in blocks:
        for _ in range(m):
            V, a = build_block(c0, S, tag=j)
            u = ('u', j); us.append(u)
            ren = lambda x: 'v' if x == 'v' else (u if x == 'u' else x)
            for x in V:
                adj.setdefault(ren(x), set())
                for y in a[x]:
                    adj[ren(x)].add(ren(y))
            j += 1
    for a_, b_ in itertools.combinations(us, 2):
        adj[a_].add(b_); adj[b_].add(a_)
    for x in adj:
        assert x not in adj[x]
        for y in adj[x]: assert x in adj[y]
    assert not (adj['v'] & set(us))
    return adj

def partitions_count(adj):
    """a_k = number of partitions of V into k nonempty independent sets; P(q) = sum a_k (q)_k."""
    V = sorted(adj, key=lambda x: -len(adj[x]))
    idx = {x: i for i, x in enumerate(V)}
    nb = [[idx[y] for y in adj[x]] for x in V]
    n = len(V)
    a = Counter()
    blk = [-1] * n
    def rec(i, k):
        if i == n:
            a[k] += 1; return
        forb = {blk[j] for j in nb[i] if blk[j] >= 0}
        for c in range(k):
            if c not in forb:
                blk[i] = c; rec(i + 1, k); blk[i] = -1
        blk[i] = k; rec(i + 1, k + 1); blk[i] = -1
    rec(0, 0)
    x = pari("x")
    P = pari("0")
    for k, cnt in a.items():
        t = pari("1")
        for i in range(k): t *= (x - i)
        P += cnt * t
    return P, n

def pipeline(blocks):
    K, nv, lin, D, N, terms = assemble(blocks)
    P = N
    x = pari("x")
    for r, m in lin.items(): P *= (x - r) ** m
    return P, nv

if __name__ == "__main__":
    instances = [
        [[0, [2], 2], [1, [3, 4], 1]],
        [[0, [2, 3], 1], [1, [3], 1], [0, [2], 1]],
        [[2, [4, 5], 1], [0, [3], 1]],
        [[1, [3, 4], 1], [0, [2, 4], 1], [0, [2], 1]],
        [[1, [2, 3], 1], [0, [3], 2]],
    ]
    for inst in instances:
        P1, n1 = partitions_count(build_G(inst))
        P2, n2 = pipeline(inst)
        print(inst, "n =", n1, n2, "  equal:", P1 == P2)
        assert n1 == n2 and P1 == P2
    print("small instances: brute force == pipeline  OK")
