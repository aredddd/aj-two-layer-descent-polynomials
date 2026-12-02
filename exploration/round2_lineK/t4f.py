from t4c import dmul,dadd
from kl import *
import random
rng=random.Random(123)
Ms={'-1':{(0,0):-1},'+t':{(0,1):1},'+r':{(1,0):1},'+(r+t)':{(1,0):1,(0,1):1},'+t(1-r)':{(0,1):1,(1,1):-1}}
for n in range(2,7):
    A=gen.F(n,n); Bn=gen.F(n+1,n+1)
    for nm,M in Ms.items():
        MA=dmul(M,A); bad=[]
        for i in range(48):
            lam=Fr(int(10**(rng.uniform(-3,4))*1000)+1,1000)
            ff=stable_fails(dadd(Bn,MA,lam),50,rng)
            if ff: bad.append((lam,ff[0]))
        s=""
        if bad:
            lam,(Aa,Bb)=bad[0]
            pol=line_restrict(dadd(Bn,MA,lam),Aa,Bb)
            s="lam range of fails [%.3g, %.3g]; e.g. lam=%s line (r,t)=(%s,%s)+u(%s,%s): real roots %d of deg %d"%(min(float(b[0]) for b in bad),max(float(b[0]) for b in bad),lam,Aa[0],Aa[1],Bb[0],Bb[1],n_real(pol),len(pol)-1)
        print("n=%d F_{n+1} %s*lam*F_n: fails %d/48  %s"%(n,nm,len(bad),s),flush=True)
