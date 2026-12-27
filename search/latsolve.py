import math, random, itertools
from fractions import Fraction as F
import numpy as np
from scipy.optimize import linprog
from search import gens, pari, lcm
def residues(fc,P):
    d=len(fc)-1
    fev=lambda x: sum(c*x**(d-i) for i,c in enumerate(fc))
    return [F(fev(p),math.prod(p-q for q in P if q!=p)) for p in P]
def solve(fc,P,tries=40,subset=25,seed=0,verbose=False):
    rnd=random.Random(seed)
    c=residues(fc,P)
    G=gens(P)
    A=np.array([[float(g[1].get(p,0)) for g in G] for p in P]); b=np.array([float(x) for x in c])
    # integer scaled matrix
    Ls=[]
    for k,p in enumerate(P):
        L=c[k].denominator
        for g in G:
            if p in g[1]: L=lcm(L,g[1][p].denominator)
        Ls.append(L)
    for t in range(tries):
        cost=np.array([g[2]+1 for g in G],float)*np.array([rnd.uniform(0.5,2) for _ in G])
        r=linprog(cost,A_eq=A,b_eq=b,bounds=(0,None),method='highs')
        if r.status!=0: return None
        supp=[i for i in range(len(G)) if r.x[i]>1e-9]
        extra=rnd.sample(range(len(G)),min(subset,len(G)))
        sing=[i for i,g in enumerate(G) if g[0][0]==0 and len(g[0][1])==1]
        S=sorted(set(supp)|set(extra)|set(sing))
        # interior LP on S: maximize t s.t. x_g>=t
        nS=len(S)
        AS=A[:,S]
        # variables x (nS), t ; minimize -t ; x - t >=0
        Aub=np.hstack([-np.eye(nS),np.ones((nS,1))]); bub=np.zeros(nS)
        Aeq=np.hstack([AS,np.zeros((len(P),1))])
        r2=linprog(np.r_[np.zeros(nS),-1],A_ub=Aub,b_ub=bub,A_eq=Aeq,b_eq=b,bounds=(0,None),method='highs')
        if r2.status!=0: continue
        xs=r2.x[:nS]; tt=r2.x[-1]
        Ai=pari.matrix(len(P),nS,[int(G[S[j]][1].get(p,0)*Ls[k]) for k,p in enumerate(P) for j in range(nS)])
        ci=pari.Col([int(c[k]*Ls[k]) for k in range(len(P))])
        # particular solution: matsolvemod with modulus 0
        n0=pari.matsolvemod(Ai,0,ci)
        if n0==0:
            if verbose: print('not in lattice of subset'); 
            continue
        Kb=pari.matkerint(Ai)
        kd=pari.matsize(Kb)[1]
        n0v=np.array([int(x) for x in n0],float)
        if kd==0:
            cand=[n0v]
        else:
            KB=np.array([[int(Kb[i,j]) for j in range(kd)] for i in range(nS)],float)
            cand=[]
            for rep in range(30):
                target=xs*(1+0.0*rep)
                k,*_=np.linalg.lstsq(KB,target-n0v,rcond=None)
                kr=np.round(k+ (np.array([rnd.uniform(-0.5,0.5) for _ in k]) if rep else 0))
                cand.append(n0v+KB@kr)
        for nvec in cand:
            if (nvec>=-1e-9).all():
                nint=[int(round(x)) for x in nvec]
                # verify exactly
                for k,p in enumerate(P):
                    assert sum(nint[j]*G[S[j]][1].get(p,0) for j in range(nS))==c[k]
                return [(G[S[j]][0],nint[j]) for j in range(nS) if nint[j]>0]
        if verbose: print('try',t,'S',nS,'t*',round(tt,3),'kerdim',kd,'min',min(min(v) for v in cand))
    return None
if __name__=='__main__':
    fc=[1, -205, 16221, -651545, 14368643, -172706439, 1032526879, -2334539539]; P=(2, 9, 10, 19, 28, 137)
    print(solve(fc,P,verbose=True))
