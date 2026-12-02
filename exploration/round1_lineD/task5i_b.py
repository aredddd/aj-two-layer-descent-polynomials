import random
from core import *
from task5i import comb, sh
rng=random.Random(99)
N=6
F={(m,n):F2(m,n) for m in range(1,N+2) for n in range(1,N+2)}
print("A: sF_mn + z F_{m+1,n} (m>=n) ; B: F_{m,n+1} + z F_mn (n>=m) ; 600 trials each")
for m in range(1,N+1):
    for n in range(1,N+1):
        if m+n>10: continue
        if m>=n:
            T=comb(sh(F[(m,n)],1,0),F[(m+1,n)]); fl=stable_test(T,600,rng)
            print("A",(m,n),len(fl),fl[:1],flush=True)
        if n>=m:
            T=comb(F[(m,n+1)],F[(m,n)]); fl=stable_test(T,600,rng)
            print("B",(m,n),len(fl),fl[:1],flush=True)
