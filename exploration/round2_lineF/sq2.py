from lib import *
from udp import Udp
NM=11;c1=Counter();ex={}
for p in range(1,NM):
    for c in range(-3,p+1):
        for q in range(max(c,1),NM+1):
            if p+1+(q-c+2)>NM: continue
            g1=Udp(p+1,c,q);g2=Udp(p,c-1,q);f=Udp(p,c,q);h=Udp(p+1,c-1,q)
            r=('g1<<g2' if interl(g1,g2) else '')+('g2<<g1' if interl(g2,g1) else '') or 'none'
            c1[r]+=1;ex.setdefault(r,[]).append((p,c,q))
            c1['tf<<h' if interl([0]+f,h) else 'not tf<<h']+=1
print(dict(c1));print({k:v[:8] for k,v in ex.items()})
