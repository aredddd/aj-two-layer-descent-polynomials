"""Third move in the unified family: add LARGEST y (q->q+1). Where does f<<g<<tf hold?"""
from lib import *
from udp import Udp
NM=11
ok=[];bad=[]
for p in range(1,NM):
    for c in range(-3,p+1):
        for q in range(max(c,1),NM+1):
            if p+(q-c+2)>NM: continue
            f=Udp(p,c,q);g=Udp(p,c,q+1)
            (ok if interl(f,g) and interl(g,[0]+f) else bad).append((p,c,q))
print('ok',len(ok),'bad',len(bad))
print('all ok have p<=q:',all(p<=q for p,c,q in ok),' ok with p>q:',[x for x in ok if x[0]>x[2]])
print('bad with p<=q:',[x for x in bad if x[0]<=x[2]])
print('bad:',bad)
