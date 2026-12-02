"""bivariate lifts of the level interlacings: is F_{n+1} + lam*M*F_n stable?  M in {(1-r), t(1-r), 1, t, r, (t-1)(1-r), (1-r)(1-t) ...}"""
from kl import *
import random
rng=random.Random(11)
def dmul(A,Bd):
    o={}
    for (a,b),x in A.items():
        for (c,d),y in Bd.items():
            o[(a+c,b+d)]=o.get((a+c,b+d),0)+x*y
    return o
def dadd(A,Bd,lam):
    o=dict(A)
    for k,v in Bd.items(): o[k]=o.get(k,0)+lam*v
    return {k:v for k,v in o.items() if v}
Ms={'1-r':{(0,0):1,(1,0):-1},'t(1-r)':{(0,1):1,(1,1):-1},'1':{(0,0):1},'t':{(0,1):1},'r':{(1,0):1},'(t-1)(1-r)':{(0,1):1,(1,1):-1,(0,0):-1,(1,0):1},'(1-r)(r-t)... skip':None,
    'r(1-r)':{(1,0):1,(2,0):-1},'t-r':{(0,1):1,(1,0):-1},'(1-r)^2':{(0,0):1,(1,0):-2,(2,0):1}}
if __name__=="__main__":
  for n in range(2,7):
      A=gen.F(n,n); Bn=gen.F(n+1,n+1)
      for nm,M in Ms.items():
          if M is None: continue
          MA=dmul(M,A); res=[]
          for sgn in (1,-1):
              f=0;ex=None
              for _ in range(12):
                  lam=sgn*Fr(rng.randint(1,60),rng.randint(1,60))
                  Pd=dadd(Bn,MA,lam)
                  ff=stable_fails(Pd,40,rng)
                  if ff: f+=1; ex=ex or (lam,ff[0])
              res.append(f)
          print("n=%d  F_{n+1}+lam*(%s)F_n : unstable for %d/12 lam>0, %d/12 lam<0"%(n,nm,res[0],res[1]),flush=True)
