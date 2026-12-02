"""Task 4(iv): split valid words by letter after largest x (x/y/e) and by last-letter type (x/y)."""
import itertools,sys
from mine import load,parts,STATS
from pl import relation,real_rooted
ia,il=STATS.index('aftX'),STATS.index('last')
shapes=[(m,n) for m in range(2,7) for n in range(2,7)]
for s in shapes:
    P=parts(load(*s),(ia,il),0)
    ks=sorted(P)
    rr={k:real_rooted(P[k]) for k in ks}
    rel=' '.join('%s%s~%s%s:%s'%(a[0],a[1],b[0],b[1],relation(P[a],P[b])) for a,b in itertools.combinations(ks,2))
    print(s,'parts(aftX,last):',{k[0]+k[1]:('RR' if rr[k] else 'NOT-RR') for k in ks},rel)
    for k in ks:
        if not rr[k]: print('     NOT RR:',k,P[k])
