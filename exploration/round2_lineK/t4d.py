from t4c import dmul,dadd
from kl import *
import random,sys
rng=random.Random(5)
Ms={'t':({(0,1):1},1),'r':({(1,0):1},1),'t(1-r)':({(0,1):1,(1,1):-1},1),'(t-1)(1-r)':({(0,1):1,(1,1):-1,(0,0):-1,(1,0):1},1),'1':({(0,0):1},-1),'1-r':({(0,0):1,(1,0):-1},-1),'t-r':({(0,1):1,(1,0):-1},-1),
    'rt':({(1,1):1},1),'r+t':({(1,0):1,(0,1):1},1),'1-t':({(0,0):1,(0,1):-1},-1),'(1-r)(1-t)... sign+':({(0,0):1,(1,0):-1,(0,1):-1,(1,1):1},1)}
lams=[Fr(1,10**6),Fr(1,1000),Fr(1,30),Fr(1,5),Fr(1,2),1,2,7,40,300,10**4,10**7]
for n in range(2,8):
    A=gen.F(n,n); Bn=gen.F(n+1,n+1)
    for nm,(M,sg) in Ms.items():
        MA=dmul(M,A); f=0; ex=None
        for lam in lams:
            for sc in (1,):
                Pd=dadd(Bn,MA,sg*lam*sc)
                ff=stable_fails(Pd,60 if n<7 else 25,rng)
                if ff: f+=1; ex=ex or (sg*lam,ff[0])
        print("n=%d  F_{n+1} %s lam*(%s)F_n, lam>0: unstable for %d/%d lam %s"%(n,'+' if sg>0 else '-',nm,f,len(lams),("first: lam=%s line A=%s B=%s"%(ex[0],[str(x) for x in ex[1][0]],[str(x) for x in ex[1][1]])) if ex else ""),flush=True)
