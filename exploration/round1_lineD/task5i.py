import random
from core import *
rng=random.Random(51)
def comb(P,Q):  # P + z Q
    R={(a,b,0):c for (a,b),c in P.items()}
    for (a,b),c in Q.items(): R[(a,b,1)]=c
    return R
def sh(P,ds,dt): return {(a+ds,b+dt):c for (a,b),c in P.items()}
N=6
if __name__!="__main__": N=0
F={(m,n):F2(m,n) for m in range(1,N+2) for n in range(1,N+2)}
print("fails/200 for: [F_mn + z F_m+1,n | F_m+1,n + z F_mn | F_mn + z F_m,n+1 | F_m,n+1 + z F_mn | s-shifted: sF_mn + zF_m+1,n | F_m+1,n + z s F_mn | tF_mn+zF_m,n+1 | F_m,n+1 + z t F_mn]")
for m in range(1,N+1):
    for n in range(1,N+1):
        if m+n>10: continue
        A=F[(m,n)]; B=F[(m+1,n)]; C=F[(m,n+1)]
        tests=[comb(A,B),comb(B,A),comb(A,C),comb(C,A),comb(sh(A,1,0),B),comb(B,sh(A,1,0)),comb(sh(A,0,1),C),comb(C,sh(A,0,1))]
        res=[len(stable_test(T,200,rng)) for T in tests]
        print((m,n),res,flush=True)
