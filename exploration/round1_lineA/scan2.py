"""For ternary homogeneous K: find all hyperbolicity directions on a projective grid (cube faces, step 1/G).
Test: lines through e, x = p + lam*q, many lam (exact Sturm)."""
from cand import *
import itertools,sys
G=6
def dirs():
    out=set()
    rngv=[F(i,G) for i in range(-G,G+1)]
    for ax in range(3):
        for a in rngv:
            for b in rngv:
                e=[a,b]; e.insert(ax,F(1)); out.add(tuple(e))
    return sorted(out)
LAMS=[F(0)]+[s*F(a,b) for s in (1,-1) for (a,b) in [(1,16),(1,7),(1,4),(2,5),(3,5),(4,5),(1,1),(5,4),(3,2),(2,1),(3,1),(5,1),(9,1),(20,1),(77,1),(1,40)]]
def is_hyp(K,e,extra=False):
    if sum(c*e[0]**k[0]*e[1]**k[1]*e[2]**k[2] for k,c in K.items())==0: return False
    ax=max(range(3),key=lambda i:abs(e[i]))
    basis=[tuple(F(1) if i==j else F(0) for i in range(3)) for j in range(3) if j!=ax]
    p,q=basis
    if not rr_line(K,q,e): return False
    for lam in LAMS:
        x=[p[i]+lam*q[i] for i in range(3)]
        if not rr_line(K,x,e): return False
    if extra:
        rng=random.Random(7)
        for _ in range(150):
            x=[rq(rng,-9,9,16) for _ in range(3)]
            if not rr_line(K,x,e): return False
    return True
if __name__=="__main__":
    names=sys.argv[1:] or None
    DS=dirs()
    for (m,n) in SHAPES:
        C=candidates(m,n)
        for nm,K in C.items():
            if names and nm not in names: continue
            good=[e for e in DS if is_hyp(K,e)]
            good=[e for e in good if is_hyp(K,e,True)]
            print((m,n),nm,len(good),[",".join(str(x) for x in e) for e in good][:12]); sys.stdout.flush()
