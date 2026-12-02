from t4c import dmul,dadd
from kl import *
import random
rng=random.Random(77)
for n in range(2,8):
    A=gen.F(n,n); Bn=gen.F(n+1,n+1); f=0; ex=None; T=60 if n<7 else 30
    for _ in range(T):
        a,b,c=[rng.choice([0,Fr(rng.randint(1,50),rng.randint(1,50)),Fr(rng.randint(1,50),rng.randint(1,50))*rng.choice([Fr(1,1000),1,1000])]) for _ in range(3)]
        M={(0,1):a,(1,0):b,(0,0):-c}; M={k:v for k,v in M.items() if v}
        if not M: continue
        Pd=dadd(Bn,dmul(M,A),1)
        ff=stable_fails(Pd,40,rng)
        if ff: f+=1; ex=ex or (a,b,c)
    print("n=%d F_{n+1}+(a t+b r-c)F_n, random a,b,c>=0: unstable %d/%d %s"%(n,f,T,ex or ""),flush=True)
