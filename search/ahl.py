import math, random
from fractions import Fraction as F
import numpy as np
from scipy.optimize import linprog
from search import gens, pari, lcm, pulp
from latsolve import residues
def solve2(fc,P,extra=40,seed=0,tl=60,verbose=False):
    rnd=random.Random(seed)
    c=residues(fc,P); G=gens(P)
    A=np.array([[float(g[1].get(p,0)) for g in G] for p in P]); b=np.array([float(x) for x in c])
    sing=[i for i,g in enumerate(G) if g[0][0]==0 and len(g[0][1])==1]
    for t in range(6):
        cost=np.array([g[2]+1 for g in G],float)*np.array([rnd.uniform(0.5,2) for _ in G])
        r=linprog(cost,A_eq=A,b_eq=b,bounds=(0,None),method='highs')
        if r.status!=0: return None
        supp=[i for i in range(len(G)) if r.x[i]>1e-9]
        # small-denominator generators preferred
        small=sorted(range(len(G)),key=lambda i:(max(v.denominator for v in G[i][1].values()),G[i][2]))[:extra]
        # lattice-complete subset
        Lall=c[0].denominator
        for k,p in enumerate(P):
            for g in G:
                if p in g[1]: Lall=lcm(Lall,g[1][p].denominator)
            Lall=lcm(Lall,c[k].denominator)
        col=lambda i: [int(G[i][1].get(p,0)*Lall) for p in P]
        full=pari.matdet(pari.mathnf(pari.matrix(len(P),len(G),[col(j)[k] for k in range(len(P)) for j in range(len(G))])))
        base=sorted(set(supp)|set(sing))
        order=list(range(len(G))); rnd.shuffle(order); order.sort(key=lambda i:G[i][2])
        cur=list(base)
        def detof(ix):
            H=pari.mathnf(pari.matrix(len(P),len(ix),[col(j)[k] for k in range(len(P)) for j in ix]))
            return pari.matdet(H) if pari.matsize(H)[1]==len(P) else 0
        d=detof(cur)
        for i in order:
            if d==full: break
            if i in cur: continue
            d2=detof(cur+[i])
            if d2!=0 and (d==0 or abs(d2)<abs(d)): cur.append(i); d=d2
        S=sorted(set(cur)|set(rnd.sample(range(len(G)),min(extra,len(G)))))
        nS=len(S)
        Ls=[]
        for k,p in enumerate(P):
            L=c[k].denominator
            for i in S:
                if p in G[i][1]: L=lcm(L,G[i][1][p].denominator)
            Ls.append(L)
        Ai=pari.matrix(len(P),nS,[int(G[S[j]][1].get(p,0)*Ls[k]) for k,p in enumerate(P) for j in range(nS)])
        ci=pari.Col([int(c[k]*Ls[k]) for k in range(len(P))])
        n0=pari.matsolvemod(Ai,0,ci)
        if n0==0:
            if verbose: print('c not in lattice of S'); 
            continue
        Kb=pari.qflll(pari.matkerint(Ai)) 
        Kb=pari.matkerint(Ai)*0+Kb if False else Kb
        KB=pari.matkerint(Ai)*pari.qflll(pari.matkerint(Ai))
        kd=pari.matsize(KB)[1]
        x0=[int(v) for v in n0]
        KBm=[[int(KB[i,j]) for j in range(kd)] for i in range(nS)]
        # inequality ILP in lambda: x0 + KB lambda >= 0
        prob=pulp.LpProblem('a',pulp.LpMinimize)
        lam=[pulp.LpVariable('l%d'%j,cat='Integer') for j in range(kd)]
        xs=[x0[i]+pulp.lpSum(KBm[i][j]*lam[j] for j in range(kd) if KBm[i][j]) for i in range(nS)]
        prob+=pulp.lpSum(xs[i]*(G[S[i]][2]+1) for i in range(nS))
        for i in range(nS): prob+= xs[i]>=0
        prob.solve(pulp.PULP_CBC_CMD(msg=0,timeLimit=tl))
        st=pulp.LpStatus[prob.status]
        if verbose: print('S',nS,'kd',kd,st)
        if st=='Optimal':
            lv=[int(round(l.value() or 0)) for l in lam]
            nint=[x0[i]+sum(KBm[i][j]*lv[j] for j in range(kd)) for i in range(nS)]
            if min(nint)<0: continue
            for k,p in enumerate(P):
                assert sum(nint[j]*G[S[j]][1].get(p,0) for j in range(nS))==c[k]
            return [(G[S[j]][0],nint[j]) for j in range(nS) if nint[j]>0]
    return None
if __name__=='__main__':
    for fc,P in [([1, -277, 28857, -1513925, 43775243, -701869719, 5798500027, -19134880399],(2, 10, 17, 19, 55, 174)),
                 ([1, -469, 92181, -9777113, 597828227, -20663446143, 358622115559, -2145900688339],(4, 25, 42, 52, 109, 237))]:
        print(solve2(fc,P,verbose=True))
