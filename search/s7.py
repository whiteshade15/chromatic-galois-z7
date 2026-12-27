import itertools, math, sys, time, random
from fractions import Fraction as F
import numpy as np
from scipy.optimize import linprog
from search import pari, gens, lcm
from latsolve import solve
pari.allocatemem(2*10**9)
cond=int(sys.argv[1]); mult=int(sys.argv[2]); seed=int(sys.argv[3]); amax=int(sys.argv[4]); maxroot=float(sys.argv[5])
random.seed(seed)
nf=pari.nfinit(pari('polsubcyclo(%d,7)'%cond))
emb=nf[4][0]; M=[[float(emb[i,j]) for j in range(7)] for i in range(7)]
GC={}
def lpok(fc,P):
    fev=lambda x: sum(c*x**(7-i) for i,c in enumerate(fc))
    c=[fev(p)/math.prod(p-q for q in P if q!=p) for p in P]
    if P not in GC:
        G=gens(P)
        A=np.array([[float(g[1].get(p,0)) for g in G] for p in P])
        GC[P]=A
    A=GC[P]
    r=linprog(np.ones(A.shape[1]),A_eq=A,b_eq=np.array(c),bounds=(0,None),method='highs')
    return r.status==0
def divsets(n,T,k,minv):
    if k==0:
        if T==0: yield []
        return
    d=minv
    while d*k + k*(k-1)//2 <= T:
        if n%d==0:
            for rest in divsets(n//d,T-d,k-1,d+1): yield [d]+rest
        d+=1
t0=time.time(); st=[0,0,0]
while time.time()-t0<float(sys.argv[6]):
    a=[0]+[random.randint(-amax,amax) for _ in range(6)]
    conj=[sum(M[k][i]*a[i] for i in range(7)) for k in range(7)]
    m=math.floor((32/27-1)/mult-min(conj))+1+random.randint(0,2)
    if 1+mult*(max(conj)+m)>maxroot: continue
    gam=pari.nfbasistoalg(nf,pari.Col(a))+m
    f=pari.charpoly(1+mult*gam)
    if not pari.polisirreducible(f): continue
    fc=[int(v) for v in pari.Vec(f)]
    n=-sum(fc); tr=-fc[1]
    st[0]+=1
    for k,ds in enumerate(divsets(n,tr-6,6,1)):
        if k>3000: break
        P=tuple(d+1 for d in ds); st[1]+=1
        if not lpok(fc,P): continue
        st[2]+=1
        r=solve(fc,P,tries=8,subset=15)
        print('LPOK',fc,P,'ilp',bool(r),flush=True)
        if r: print('FOUND',fc,P,'K',1+n//math.prod(ds),r,flush=True); sys.exit()
print('stats polys,divsets,lpok',st)
