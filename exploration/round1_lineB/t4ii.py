"""Task 4(ii): H_j of the same shape (all j, from hw.H_poly): real-rooted? interlace? common interlacer?"""
from hw import H_poly
from pl import relation, real_rooted
import itertools
for m in range(1,8):
    for n in range(1,8):
        if m+n>13: continue
        Hd=H_poly((m,n)); J=max(j for (_,j) in Hd)
        H=[[Hd.get((i,j),0) for i in range(max(i for (i,_) in Hd)+1)] for j in range(J+1)]
        from pl import trim
        H=[trim(h) for h in H]
        rr=[real_rooted(h) for h in H]
        rels=' '.join('H%d:H%d=%s'%(a,b,relation(H[a],H[b])) for a,b in itertools.combinations(range(J+1),2) if rr[a] and rr[b])
        print((m,n),'RR:',''.join('Y' if x else 'N' for x in rr),rels[:150])
