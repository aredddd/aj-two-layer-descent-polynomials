"""Referee certificates with 'Delta has no real root' proved by the referee's own Descartes/Vincent bisection
(used where the Sturm chain of Delta is too slow). Then one exact sample (Sturm) of the degree-d slice."""
import sys,time
from ref_lib import *
def taylor1(p):
    """coefficients of p(x+1), integer list low->high (binomial/Horner scheme)"""
    q=list(p); n=len(q)
    for i in range(n-1):
        for j in range(n-2,i-1,-1): q[j]+=q[j+1]
    return q
assert taylor1([0,0,1])==[1,2,1] and taylor1([5,-3,0,2])==[4,3,6,2]
def sv(p):
    s=[c for c in p if c]; return sum(1 for a,b in zip(s,s[1:]) if (a>0)!=(b>0))
def no_root_in_pos(p,limit=10**6):
    """True iff proved no root in (0,inf). Raises if a root is detected or limit exceeded."""
    todo=[list(p)]; nodes=0
    while todo:
        q=todo.pop(); nodes+=1
        if nodes>limit: raise RuntimeError("limit")
        if q[0]==0: return False
        v=sv(q)
        if v==0: continue
        if v==1: return False
        a=taylor1(q)                # (1,inf)
        if a[0]==0: return False    # root at 1
        todo.append(a)
        todo.append(taylor1(q[::-1]))   # (0,1) via x -> 1/(1+x)
    return True
def certify_family_desc(coefs,label):
    t0=time.time(); d=len(coefs)-1; degbound=d*(d-1)
    assert len(trim(coefs[-1]))==1 and coefs[-1][0]!=0
    assert all(len(trim(c))-1<=d-k for k,c in enumerate(coefs))
    at=lambda s:[ev(c,Fr(s)) for c in coefs]
    xs=[Fr(i) for i in range(-(degbound//2)-2,degbound-degbound//2+2)]
    ys=[sylvester_disc(at(x)) for x in xs]
    Delta=interpolate(xs[:degbound+1],ys[:degbound+1])
    assert all(ev(Delta,x)==y for x,y in zip(xs,ys)) and any(Delta)
    t1=time.time()
    ip=to_int(Delta)
    ok=ip[0]!=0 and no_root_in_pos(ip) and no_root_in_pos([c*(-1)**i for i,c in enumerate(ip)])
    ok=ok and all_real_simple(at(0))
    print(label,"CERTIFIED" if ok else "NOT CERTIFIED","deg_u=%d deg Delta=%d, Delta has no real root (Descartes), sample s=0 has d simple real roots (interp %.1fs total %.1fs)"%(d,len(Delta)-1,t1-t0,time.time()-t0),flush=True)
    return ok
if __name__=="__main__":
    # self-test of the Descartes prover against Sturm
    import random
    rng=random.Random(11); n=0
    for _ in range(400):
        p=[1]
        for _2 in range(rng.randint(1,5)):
            if rng.random()<.8:
                b=rng.randint(-6,6); f=[rng.randint(b*b//4+1,b*b//4+6),b,1]
            else: f=[rng.randint(-5,5),1]
            q=[0]*(len(p)+len(f)-1)
            for i,x in enumerate(p):
                for j,y in enumerate(f): q[i+j]+=x*y
            p=q
        mine=p[0]!=0 and no_root_in_pos(p) and no_root_in_pos([c*(-1)**i for i,c in enumerate(p)])
        assert mine==(n_real(p)==0); n+=mine
    print("Descartes prover self-test ok (%d/400 rootless)"%n)
    which=sys.argv[1]; lo=int(sys.argv[2]); hi=int(sys.argv[3])
    for k in range(lo,hi+1):
        if which=='A':
            Q=Q_from_H(H_tuw(k,k)); d=2*k-1
            coefs=[[Fr(0)]*(d+1) for _ in range(d+1)]
            for (i,j,kk),c in Q.items(): coefs[kk-1][i]+=c
            certify_family_desc([trim(c) for c in coefs],"A: Q_{%d,%d}(s,1,r)/r"%(k,k))
        else:
            P=F_rt(k,k); d=max(i+j for i,j in P)
            coefs=[[Fr(0)]*(d+1) for _ in range(d+1)]
            for (i,j),c in P.items():
                for p in range(i+1): coefs[p+j][i-p]+=c*comb(i,p)
            certify_family_desc([trim(c) for c in coefs],"B/D: F_{%d,%d}(r,t)"%(k,k))
