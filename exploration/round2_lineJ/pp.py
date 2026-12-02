from lib import *
import random,sys
from ref_lib import Q_from_H
rng=random.Random(11)
def comb2(P,Q):
    R={k+(0,):c for k,c in P.items()}
    for k,c in Q.items(): R[k+(1,)]=R.get(k+(1,),0)+c
    return R
def mono(P,a,b): return {(i+a,j+b):c for (i,j),c in P.items()}
if __name__=="__main__":
    print("exact univariate: t^2 D_{n,n} interlaces D_{n+1,n+1} (Wronskian semidefinite):")
    print([ (n,interlace(pmul([0,0,1],gen.Dp(n,n)),gen.Dp(n+1,n+1))) for n in range(1,13)])
    N=int(sys.argv[1]) if len(sys.argv)>1 else 8
    for n in range(1,N+1):
        T=500 if n<=6 else 200
        f=stable_fails(comb2(mono(gen.F(n,n),1,1),gen.F(n+1,n+1)),T,rng)
        print("n=%d: r t F_n + z F_{n+1} stability fails %d/%d"%(n,len(f),T),flush=True)
