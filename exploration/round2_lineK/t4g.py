from t4c import dmul,dadd
from kl import *
import random
rng=random.Random(2024)
Ms={'-1':{(0,0):-1},'+t':{(0,1):1},'+r':{(1,0):1},'+(r+t)':{(1,0):1,(0,1):1}}
for n in (2,3,4):
    A=gen.F(n,n); Bn=gen.F(n+1,n+1)
    for nm,M in Ms.items():
        MA=dmul(M,A); bad=[]; tot=0
        for lam in [Fr(1,100),Fr(1,10),Fr(1,3),Fr(36,41),1,2,5,20,100,3000]:
            N=1500 if n==2 else (600 if n==3 else 250)
            ff=stable_fails(dadd(Bn,MA,lam),N,rng); tot+=N
            if ff: bad.append((lam,len(ff),ff[0]))
        s=""
        if bad:
            lam,c,(Aa,Bb)=bad[0]
            pol=line_restrict(dadd(Bn,MA,lam),Aa,Bb)
            s="; ".join("lam=%s:%d"%(b[0],b[1]) for b in bad)+" | e.g. lam=%s line (r,t)=(%s,%s)+u(%s,%s): %d real roots of deg %d"%(lam,Aa[0],Aa[1],Bb[0],Bb[1],n_real(pol),len(pol)-1)
        print("n=%d F_{n+1} %s*lam*F_n: failing lines by lam (of %d lines total): %s"%(n,nm,tot,s or "none"),flush=True)
