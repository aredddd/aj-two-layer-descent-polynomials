import random
from show import Phi
from core import *
rng=random.Random(21)
def subsW(P,mode):
    R={}
    for (a,k,c),v in P.items():
        if mode=='ar':   # sigma = alpha*r : vars (r,alpha,t)
            key=(a+k,k,c); R[key]=R.get(key,0)+v
        elif mode=='bt': # sigma = beta*t : vars (r,beta,t)
            key=(a,k,c+k); R[key]=R.get(key,0)+v
    return R
def subs4(P):
    # sigma = alpha r + beta t : vars (r,alpha,beta,t)
    from math import comb
    R={}
    for (a,k,c),v in P.items():
        for j in range(k+1):
            key=(a+j,j,k-j,c+k-j); R[key]=R.get(key,0)+v*comb(k,j)
    return R
for sh in [(2,2),(3,2),(2,3),(3,3),(4,2),(2,4),(4,3),(3,4),(4,4),(5,4),(4,5),(5,5)]:
    P=Phi(*sh)
    print(sh,"3var (r,alpha,t) fails:",len(stable_test(subsW(P,'ar'),200,rng)),
          " 3var (r,beta,t):",len(stable_test(subsW(P,'bt'),200,rng)),
          " 4var (r,alpha,beta,t):",len(stable_test(subs4(P),200,rng)),flush=True)
