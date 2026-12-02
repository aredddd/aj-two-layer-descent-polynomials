from t4 import *
import sys,time
lo,hi=int(sys.argv[1]),int(sys.argv[2])
ks=[Fr(x) for x in range(0,9)]+[Fr(1,5),Fr(1,2),Fr(7,3),Fr(25),Fr(400)]
for n in range(lo,hi+1):
    t0=time.time()
    p=P(n); q=P(n+1)
    A=[rel(at_k(p,k),at_k(q,k)) for k in ks]            # want <<
    Bq=[rel(at_k(q,k),[0]+at_k(p,k)) for k in ks]       # want <<
    C=[rel(at_k(p,k+1),at_k(p,k)) for k in ks]          # want <<
    Dk=[rel(at_k(p,k+Fr(1,50)),at_k(p,k)) for k in ks]
    print("n=%d  p_n(k)<<p_{n+1}(k): %s | p_{n+1}(k)<<t p_n(k): %s | p_n(k+1)<<p_n(k): %s | p_n(k+1/50)<<p_n(k): %s  %.0fs"%(n,all(x=='<<' for x in A),all(x=='<<' for x in Bq),all(x=='<<' for x in C),all(x=='<<' for x in Dk),time.time()-t0),flush=True)
