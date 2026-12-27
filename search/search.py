import itertools, sys, math
from fractions import Fraction as F
import cypari2, pulp
pari=cypari2.Pari()
def lcm(a,b): return a*b//math.gcd(a,b)
def gens(poles):
    G=[]
    mx=max(poles)
    for c0 in range(0,mx-1):
        avail=[p for p in poles if p>c0+1]
        for r in range(1,len(avail)+1):
            for S in itertools.combinations(avail,r):
                res={}
                for p in S:
                    v=F((p-1)*(p-1-c0)**(len(S)-1))
                    for p2 in S:
                        if p2!=p: v/= (p-p2)
                    res[p]=v
                size=c0+sum(p-1-c0 for p in S)
                G.append(((c0,S),res,size))
    return G
def solve(fcoef,poles):
    # fcoef: list high->low ints of monic deg-7 poly
    def fev(x): 
        v=0
        for a in fcoef: v=v*x+a
        return v
    c={}
    for p in poles:
        d=1
        for p2 in poles:
            if p2!=p: d*=(p-p2)
        c[p]=F(fev(p),d)
    G=gens(poles)
    prob=pulp.LpProblem('x',pulp.LpMinimize)
    n=[pulp.LpVariable('n%d'%i,lowBound=0,cat='Integer') for i in range(len(G))]
    prob+=pulp.lpSum(n[i]*(G[i][2]+1) for i in range(len(G)))
    for p in poles:
        L=c[p].denominator
        for g in G:
            if p in g[1]: L=lcm(L,g[1][p].denominator)
        prob+= pulp.lpSum(n[i]*int(G[i][1][p]*L) for i in range(len(G)) if p in G[i][1])==int(c[p]*L)
    st=prob.solve(pulp.PULP_CBC_CMD(msg=0,timeLimit=60))
    if pulp.LpStatus[prob.status]!='Optimal': return None
    sol=[(G[i][0],int(round(n[i].value()))) for i in range(len(G)) if n[i].value() and round(n[i].value())>0]
    return c,sol
if __name__=='__main__':
    h=pari('polsubcyclo(29,7)')
    for s in range(4,9):
        f=pari.subst(h,'x',pari('x-%d'%s))
        coef=[int(x) for x in pari.Vec(f)]
        roots=sorted(float(pari.real(r)) for r in pari.polroots(f))
        tr=-coef[1]
        print('s',s,'tr',tr,'roots',[round(r,2) for r in roots],flush=True)
        if roots[0]<=32/27: continue
        hi=int(roots[-1])+4
        cnt=0
        for P in itertools.combinations(range(2,hi+1),6):
            if sum(P)!=tr: continue
            r=solve(coef,P)
            cnt+=1
            if r:
                c,sol=r
                print('FOUND',s,P,{k:str(v) for k,v in c.items()},sol,flush=True); sys.exit()
        print('tried',cnt,flush=True)
