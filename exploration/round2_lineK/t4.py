from kl import *
from ref_lib import der, real_root_separators
def rel(f,g):
    """'<<' if f<<g, '>>' if g<<f, '=' proportional, 'x' otherwise (exact)"""
    f=strip0(list(f)); g=strip0(list(g))
    if len(f)>1 and not real_rooted(f): return 'x'
    if len(g)>1 and not real_rooted(g): return 'x'
    if f[-1]<0: f=[-c for c in f]
    if g[-1]<0: g=[-c for c in g]
    W=trim(padd(pmul(f,der(g)),pmul(der(f),g),-1))
    if not any(W): return '='
    k,pts=real_root_separators(W)
    s=set(sign(ev(W,x)) for x in pts)
    if len(s)!=1: return 'x'
    return '<<' if s=={1} else '>>'
if __name__=="__main__":
    import sys
    NM=int(sys.argv[1])
    ks=[Fr(a,b) for a,b in [(0,1),(1,7),(1,2),(1,1),(3,2),(2,1),(3,1),(5,1),(17,3),(10,1),(50,1),(1000,1)]]
    negs=[Fr(a,b) for a,b in [(-1,9),(-1,2),(-8,9),(-1,1),(-10,9),(-3,2),(-2,1),(-5,2),(-3,1),(-7,1),(-100,3)]]
    def tally(name,pairs):
        from collections import Counter
        c=Counter(); bad=None
        for lab,f,g in pairs:
            r=rel(f,g); c[r]+=1
            if r=='x' and bad is None: bad=lab
        print("  %-42s %s%s"%(name,dict(c),"  first fail "+str(bad) if bad else ""),flush=True)
    for n in range(2,NM+1):
        p=P(n); q=P(n+1)
        print("n=%d"%n)
        tally("RR in t, k>=0 (as rel(p,p'))",[(k,at_k(p,k),der(at_k(p,k))) for k in ks])
        tally("RR in t, k<0",[(k,at_k(p,k),der(at_k(p,k))) for k in negs])
        tally("p_n(k) vs p_n(k+1)",[(k,at_k(p,k),at_k(p,k+1)) for k in ks])
        tally("p_n(k) vs p_n(k+1/3)",[(k,at_k(p,k),at_k(p,k+Fr(1,3))) for k in ks])
        tally("p_n(k) vs p_n(k+5)",[(k,at_k(p,k),at_k(p,k+5)) for k in ks])
        tally("p_n(k) vs p_n(k+1), k<0",[(k,at_k(p,k),at_k(p,k+1)) for k in negs])
        tally("p_n(k) vs p_{n+1}(k)",[(k,at_k(p,k),at_k(q,k)) for k in ks])
        tally("p_n(k) vs p_{n+1}(k-1)",[(k,at_k(p,k),at_k(q,k-1)) for k in ks if k>=1])
        tally("p_n(k) vs p_{n+1}(k+1)",[(k,at_k(p,k),at_k(q,k+1)) for k in ks])
        tally("p_n(k+1) vs p_{n+1}(k)",[(k,at_k(p,k+1),at_k(q,k)) for k in ks])
        tally("t p_n(k) vs p_{n+1}(k)",[(k,[0]+at_k(p,k),at_k(q,k)) for k in ks])
        tally("(t-1) p_n(k) vs p_{n+1}(k)",[(k,padd([0]+at_k(p,k),at_k(p,k),-1),at_k(q,k)) for k in ks])
        tally("k p_n(k) [m=n+1 level] vs p_{n+1}(k)",[(k,at_k(p,k),at_k(q,k)) for k in ks[1:]])
        ts=[Fr(a,b) for a,b in [(1,9),(1,2),(1,1),(2,1),(7,1),(100,1)]]
        tn=[Fr(a,b) for a,b in [(-1,50),(-1,9),(-1,2),(-1,1),(-2,1),(-7,1),(-100,1)]]
        tally("RR in k, t>0",[(t,at_t(p,t),der(at_t(p,t))) for t in ts])
        tally("RR in k, t<0",[(t,at_t(p,t),der(at_t(p,t))) for t in tn])
