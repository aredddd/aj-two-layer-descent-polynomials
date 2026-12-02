from hl import *
from stab import *
from state import Pi
import random
rng=random.Random(7)
ENC={ # state -> exponents of (v1,v2) per level
 'E1 G=g B=gb':{'E':(0,0),'G':(1,0),'B':(1,1)},
 'E=e G=1 B=b':{'E':(1,0),'G':(0,0),'B':(0,1)},
 'E=e G=1 B=eb':{'E':(1,0),'G':(0,0),'B':(1,1)},
 'E=e G=g B=1':{'E':(1,0),'G':(0,1),'B':(0,0)},
 'E=1 G=1 B=b (only b)':{'E':(0,),'G':(0,),'B':(1,)},
 'E=1 G=g B=g (has-y only)':{'E':(0,),'G':(1,),'B':(1,)},
 'E=1 G=g B=1':{'E':(0,),'G':(1,),'B':(0,)},
}
def mv(n,k,enc,xc=False,glob=True):
    o={}
    for key,c in Pi(n,k).items():
        e=[]
        for s,a,d in key:
            e+=list(ENC[enc][s])
            if xc: e.append(a)
        if glob: e.append(sum(d for s,a,d in key))
        e=tuple(e); o[e]=o.get(e,0)+c
    return o
for xc in (False,True):
    for enc in ENC:
        tot=[]
        for n,k in ((2,2),(3,2),(4,2),(2,3),(3,3),(4,3)):
            P=mv(n,k,enc,xc); tot.append(fails(P,150,rng)[0])
        print("x-count per level: %-5s  enc %-26s (+global rho): fails/150 for (n,k)=(2,2),(3,2),(4,2),(2,3),(3,3),(4,3): %s"%(xc,enc,tot),flush=True)
