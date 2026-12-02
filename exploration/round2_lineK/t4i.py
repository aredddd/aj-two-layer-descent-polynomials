from t4h import sylv,pos_roots
from t4 import *
from ref_lib import det, interpolate
import sys,time
for n in range(3,int(sys.argv[1])+1):
    t0=time.time(); p=P(n)
    deg=2*(n-1)*(n-1)+2
    xs=[Fr(i) for i in range(0,deg+1)]
    vals=[det(sylv(strip0(at_k(p,k)),strip0(at_k(p,k+1)))) for k in xs]
    R=strip0(interpolate(xs,vals)); npos,v,d=pos_roots(R)
    samp=rel(at_k(p,1),at_k(p,0))
    print("n=%d Res_t(p_n(k),p_n(k+1)): deg %d, k^%d factor, #roots k>0: %d, R(0)!=0: %s ; sample: p_n(1)%sp_n(0) => p_n(k+1)<<p_n(k) all real k>=0: %s %.0fs"%(n,d,v,npos,v==0,samp,npos==0 and v==0 and samp=='<<',time.time()-t0),flush=True)
