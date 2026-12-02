from hl import *
from stab import *
from stab2 import mv
from closed import spec
from ref_lib import real_rooted, n_real
import gen, random
sys.path.insert(0,'../round2/lineJ')
from lib import interlace
rng=random.Random(99)
# (1) explicit counterexample for the per-level u_c version at (n,k)=(3,4)
for mode in ('b','bR'):
    P=mv(3,4,mode); f=0; ex=None
    for _ in range(4000):
        nv=len(next(iter(P)))
        A=[Fr(rng.randint(-6,6)) for _ in range(nv)]; B=[Fr(rng.randint(1,4)) for _ in range(nv)]
        p=line(P,A,B)
        if not real_rooted(p):
            f+=1
            if ex is None: ex=(A,B,p)
    print("per-level mode %s (n,k)=(3,4): %d/4000 failing integer lines; first:"%(mode,f), ex and ([int(x) for x in ex[0]],[int(x) for x in ex[1]],"deg",len(ex[2])-1,"real roots",n_real(ex[2])))
# (2) removal of the pair (x_{n+1},y_{n+1}) from a valid word: how often invalid
for n in range(2,6):
    ws=valid_words(n); bad=0
    for w in ws:
        v=[a if a<n-1 else a-1 for a in w if a not in (n-1,2*n-1)]   # drop x_n,y_n ; relabel to shape (n-1,n-1)
        m=n-1
        if any(a<m and b>=m and b-m<a for a,b in zip(v,v[1:])): bad+=1
    print("n=%d: valid words %d ; with INVALID parent after deleting x_n,y_n: %d"%(n,len(ws),bad))
# (3) half-level polynomials: real-rootedness / interlacing in the non-level variable, and in the level variable
for n in range(2,11):
    P=gen.F(n,n)
    p=level_poly(P,0,n); Pm=level_poly(P,1,n+1)
    rr_t=all(real_rooted(spec(p,0,k)) for k in list(range(0,12))+[Fr(1,3),Fr(7,2),50])
    il_t=all(interlace(spec(p,0,k),spec(p,0,k+1)) for k in range(0,10))
    rr_r=all(real_rooted(spec(Pm,0,l)) for l in list(range(0,12))+[50])
    il_r=all(interlace(spec(Pm,0,l),spec(Pm,0,l+1)) for l in range(0,10))
    rr_k=[real_rooted(spec(p,1,t)) for t in (Fr(1,10),1,10)]
    rr_L=[real_rooted(spec(Pm,1,r)) for r in (0,Fr(1,10),1,10)]
    print("n=%2d: p_n(k,.) RR in t (k=0..11,1/3,7/2,50): %s ; p_n(k,.)~p_n(k+1,.) interlace k<10: %s | P_n(L,.) RR in r: %s ; consecutive L interlace: %s | RR in k at t=.1,1,10: %s | RR in L at r=0,.1,1,10: %s"%(n,rr_t,il_t,rr_r,il_r,rr_k,rr_L),flush=True)
# (4) across the diagonal: p_n(k,t) vs p_{n+1}(k,t) in t
for n in range(2,10):
    a=level_poly(gen.F(n,n),0,n); b=level_poly(gen.F(n+1,n+1),0,n+1)
    print("n=%d->%d: interlace p_n(k,.) with p_{n+1}(k,.) for k=0..5:"%(n,n+1),[interlace(spec(a,0,k),spec(b,0,k)) for k in range(6)])
# (5) 'free extra x multiplies by k' -- precise normalisation: phat_m(k) := [r^k] W_m/(1-r)^(m+1), W_{m+1}=E_{m+1}W_m
for n in (2,3,4):
    W=dict(gen.F(n,n))
    for m in range(n,n+3):
        c=m+1; W2={}
        for (i,j),v in W.items():
            W2[(i+1,j)]=W2.get((i+1,j),0)+v*(c-i); 
            if i: W2[(i,j)]=W2.get((i,j),0)+v*i
        W2={kk:v for kk,v in W2.items() if v}
        assert W2=={kk:v for kk,v in gen.Theta_t(m+1,n).items() if v},(n,m)
        a=level_poly(W,0,m+1); b=level_poly(W2,0,m+2)
        ka={}
        for (e,o),v in a.items(): ka[(e+1,o)]=v
        assert ka==b,(n,m)
        W=W2
print("phat_{m+1}(k,t) = k * phat_m(k,t) with phat_m=[r^k]W_m/(1-r)^(m+1): checked n=2,3,4, m=n..n+2 (W from lineJ Theta_t)")
# (6) relation with r=t: sum_{k+l=K} q_n(k,l) = [t^K] D_n(t)/(1-t)^(2n)
for n in (2,3,4,5):
    P=gen.F(n,n); D={}
    for (i,j),v in P.items(): D[i+j]=D.get(i+j,0)+v
    for K in range(0,6):
        lhs=sum(sum(v*comb(k-i+n-1,n-1)*comb(K-k-j+n-1,n-1) for (i,j),v in P.items() if k>=i and K-k>=j) for k in range(K+1))
        rhs=sum(v*comb(K-d+2*n-1,2*n-1) for d,v in D.items() if K>=d)
        assert lhs==rhs
print("sum_{k+l=K} q_n(k,l) = [t^K] D_n/(1-t)^(2n): n<=5, K<=5 OK")
