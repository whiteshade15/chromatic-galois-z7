from ahl import solve2
from search import pari
pari.allocatemem(3*10**9)
fc,P=([1, -1507, 909921, -281385035, 47292141035, -4221090589521, 179035412755507, -2701261863830401],(2, 65, 76, 126, 244, 994))
for sd in range(4):
    r=solve2(fc,P,extra=10,seed=sd,tl=120,verbose=True)
    print('RESULT',r,flush=True)
    if r: break
