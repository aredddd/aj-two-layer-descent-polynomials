"""Rigorous stability certificate for a bivariate polynomial P(x,y) with nonnegative coefficients.
Criterion: P (total degree d) is stable  <=>  p_a(u)=P(a+u,u) has d real roots for every real a
(hyperbolicity of the homogenization w.r.t. e=(1,1,0) + Garding; see report).
Certificate: Disc_u(p_a)=:Delta(a) in Q[a] computed exactly (evaluation + interpolation); real roots of Delta
isolated by Sturm; one rational sample per complementary interval tested by Sturm."""
import sys, time
from fractions import Fraction as Fr
from rr import count_real_roots, trim, pder, pmod
def diag_poly(P,a):
    """coeff list in u of P(a+u,u); P dict {(i,j):c}"""
    dx=max(i for i,j in P)
    pw=[[Fr(1)]]
    for _ in range(dx):
        p=pw[-1]; q=[Fr(0)]*(len(p)+1)
        for k,x in enumerate(p): q[k]+=x*a; q[k+1]+=x
        pw.append(q)
    d=max(i+j for i,j in P)
    tot=[Fr(0)]*(d+1)
    for (i,j),c in P.items():
        for k,x in enumerate(pw[i]): tot[k+j]+=c*x
    return tot
def resultant(f,g):
    """resultant of polys (coeff lists low->high) over Q by Euclid"""
    f=trim(list(f)); g=trim(list(g))
    res=Fr(1)
    while True:
        m=len(f)-1; n=len(g)-1
        if n<0 or (n==0 and g[0]==0): return Fr(0)
        if n==0: return res*g[0]**m
        r=trim(pmod(f,g)); k=len(r)-1
        if not any(r): return Fr(0)
        res*=(-1)**(m*n)*g[-1]**(m-k)
        f,g=g,r
def disc_val(p):
    return resultant(p,pder(p))
def interpolate(xs,ys):
    """Newton interpolation -> coefficient list"""
    n=len(xs); c=list(ys)
    for j in range(1,n):
        for i in range(n-1,j-1,-1):
            c[i]=(c[i]-c[i-1])/(xs[i]-xs[i-j])
    poly=[Fr(0)]
    for i in range(n-1,-1,-1):
        new=[Fr(0)]*(len(poly)+1)
        for k,x in enumerate(poly): new[k+1]+=x; new[k]-=x*xs[i]
        new[0]+=c[i]; poly=new
    return trim(poly)
def sqfree(p):
    a,b=p,trim(pder(p))
    while any(b): a,b=b,trim(pmod(a,b))
    g=a
    if len(g)==1: return p
    q=[Fr(0)]*(len(p)-len(g)+1); r=list(p)
    while len(r)>=len(g) and any(r):
        c=r[-1]/g[-1]; dd=len(r)-len(g); q[dd]=c
        for i in range(len(g)): r[i+dd]-=c*g[i]
        r.pop()
    return trim(q)
def sturm_chain(p):
    seq=[p,trim(pder(p))]
    while len(seq[-1])>1:
        seq.append([-x for x in trim(pmod(seq[-2],seq[-1]))])
    return seq
def ev(p,x):
    r=Fr(0)
    for c in reversed(p): r=r*x+c
    return r
def var_at(seq,x):
    s=[v for v in (ev(q,x) for q in seq) if v!=0]
    return sum(1 for u,v in zip(s,s[1:]) if (u>0)!=(v>0))
def isolate(p):
    """isolating points: returns list of rationals c_0<c_1<..<c_k such that p has no root at c_i and exactly one
    real root in each (c_i,c_{i+1}), none outside [c_0,c_k]. p squarefree."""
    seq=sturm_chain(p)
    B=1+max(abs(c/p[-1]) for c in p[:-1])
    B=Fr(int(B)+1)
    def cnt(lo,hi): return var_at(seq,lo)-var_at(seq,hi)
    out=[]
    def rec(lo,hi,k):
        if k==0: return
        if k==1: out.append((lo,hi)); return
        mid=(lo+hi)/2
        while ev(p,mid)==0: mid+=(hi-lo)/Fr(1<<20)+Fr(1,10**9)
        kl=cnt(lo,mid); rec(lo,mid,kl); rec(mid,hi,k-kl)
    tot=cnt(-B,B); rec(-B,B,tot)
    out.sort()
    pts=[-B]+[iv[1] for iv in out]
    if out: pts[-1]=B
    return pts,tot
def certify(P,verbose=True,label=""):
    t0=time.time()
    assert all(c>=0 for c in P.values())
    d=max(i+j for i,j in P)
    top=sum(c for (i,j),c in P.items() if i+j==d); assert top>0
    D=d*(d-1)
    xs=[Fr(k) for k in range(-(D//2)-1,D-(D//2)+2)]
    ys=[disc_val(diag_poly(P,x)) for x in xs]
    Delta=interpolate(xs[:D+1],ys[:D+1])
    assert all(ev(Delta,x)==y for x,y in zip(xs[D+1:],ys[D+1:])), "interpolation degree check failed"
    if not any(Delta):
        return False,"discriminant identically zero"
    sf=sqfree(Delta)
    pts,nroots=isolate(sf) if len(sf)>1 else ([Fr(0)],0)
    samples=[pts[0]-1]+[(pts[i]+pts[i+1])/2 for i in range(len(pts)-1)]+[pts[-1]+1] if nroots else [Fr(0)]
    # each open interval of R minus roots of Delta contains at least one sample: intervals between consecutive roots
    # contain an isolating point c_i; we test the isolating points themselves plus outer points
    samples=sorted(set(([pts[0]-1]+pts+[pts[-1]+1]) if nroots else [Fr(0)]))
    ok=True
    for a in samples:
        p=trim(diag_poly(P,a))
        r,n=count_real_roots(p)
        if not (len(p)-1==d and n==d and r==d): ok=False; bad=a; break
    msg="deg=%d discdeg=%d sqfree deg=%d real roots of disc=%d samples=%d time=%.1fs"%(d,len(Delta)-1,len(sf)-1,nroots,len(samples),time.time()-t0)
    if verbose: print(label,"STABLE (certified)" if ok else "NOT real-rooted at a=%s"%bad,msg,flush=True)
    return ok,msg
if __name__=="__main__":
    # sanity: a stable and a non-stable example
    print(certify({(1,0):1,(0,1):1,(1,1):1,(0,0):1},label="(1+x)(1+y)... "))
    print(certify({(0,0):1,(1,1):1},label="1+xy (not stable)"))
    print(certify({(1,0):1,(2,0):1,(0,2):3,(1,1):8,(1,2):1,(2,1):1},label="G_{3,2}(r,t,t) plain (expected NOT)"))
