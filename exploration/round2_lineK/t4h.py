"""Exact all-real-k certificate: Res_t(p_n(k,.),p_{n+1}(k,.)) has no root k>0  => (with one sample k) p_n(k)<<p_{n+1}(k) for ALL real k>0.
Same for Res_t(p_n(k,t), d/dk p_n(k,t))?? (not done). Also disc-free: interlacing strict at sample."""
from t4 import *
from ref_lib import det, interpolate, sturm, sqfree_part
import sys,time
def sylv(f,g):
    m=len(f)-1; n=len(g)-1; N=m+n
    M=[[Fr(0)]*N for _ in range(N)]
    for i in range(n):
        for j,c in enumerate(reversed(f)): M[i][i+j]=Fr(c)
    for i in range(m):
        for j,c in enumerate(reversed(g)): M[n+i][i+j]=Fr(c)
    return M
def pos_roots(R):
    R=strip0(clr(R)); R,v=lowstrip(R)
    sf=sqfree_part(R); seq=sturm(sf)
    V0=var([sign(ev(q,0)) for q in seq]); Vinf=var([sign(q[-1]) for q in seq if any(q)])
    return V0-Vinf, v, len(R)-1
for n in range(int(sys.argv[2]) if len(sys.argv)>2 else 2,int(sys.argv[1])+1):
    t0=time.time()
    p=P(n); q=P(n+1)
    for nm,A,Bq in (("Res_t(p_n,p_{n+1})",p,q),):
        deg=2*n*n+2
        xs=[Fr(i) for i in range(1,deg+2)]
        vals=[det(sylv(strip0(at_k(A,k)),strip0(at_k(Bq,k)))) for k in xs]
        R=interpolate(xs,vals); R=strip0(R)
        npos,v,d=pos_roots(R)
        samp=rel(at_k(A,1),at_k(Bq,1))
        print("n=%d %s: degree in k %d (after removing k^%d), #roots k>0: %d ; sample k=1: %s  => p_n(k)<<p_{n+1}(k) for all real k>0: %s  %.0fs"%(n,nm,d,v,npos,samp,npos==0 and samp=='<<',time.time()-t0),flush=True)
