"""EXACT certificate of real stability for a bivariate real polynomial P(r,t) = sum c[a,b] r^a t^b.
Criterion (root-continuity argument):  P is nonvanishing on H x H  if
 (0) the t-coefficients of P (polys in r) have no common factor (no real r0 with P(r0,.)==0);
 (1) the leading coefficient of P in r, P_d(t), has only real zeros;
 (2) for EVERY real r0 the polynomial t -> P(r0,t) has only real zeros;
 (3) at t0 = i all zeros r of P(r,i) lie in the open lower half-plane (Hermite-Biehler).
(2) is certified exactly: Pi(r0) := L(r0)*Syl(r0), L = top t-coefficient, Syl = Sylvester determinant of (P, dP/dt) in t (formal degree).
 On each component of R minus zeros(Pi) the number of real t-roots is constant; we isolate the real zeros of Pi, pick one rational sample in
 every component (verified by Sturm counts), and Sturm-test each sample; closedness of real-rootedness covers the zeros of Pi."""
import sys
from fractions import Fraction as F
from pl import *
def coeffs_t(P):
    """list over b of polys in r"""
    D=max(b for a,b in P); d=max(a for a,b in P)
    C=[[F(0)]*(d+1) for _ in range(D+1)]
    for (a,b),c in P.items(): C[b][a]+=c
    return [trim(c) for c in C]
def at_r(P,r0):
    D=max(b for a,b in P); q=[F(0)]*(D+1)
    for (a,b),c in P.items(): q[b]+=c*F(r0)**a
    return q
def det(M):
    M=[row[:] for row in M]; n=len(M); d=F(1)
    for i in range(n):
        p=next((k for k in range(i,n) if M[k][i]!=0),None)
        if p is None: return F(0)
        if p!=i: M[i],M[p]=M[p],M[i]; d=-d
        d*=M[i][i]
        for k in range(i+1,n):
            if M[k][i]!=0:
                f=M[k][i]/M[i][i]
                for j in range(i,n): M[k][j]-=f*M[i][j]
    return d
def sylv(q):
    """Sylvester determinant of q (formal degree D=len(q)-1) and q' (formal degree D-1)"""
    D=len(q)-1; dq=[i*q[i] for i in range(1,D+1)]
    n=2*D-1; M=[]
    for i in range(D-1): M.append([F(0)]*i+list(reversed(q))+[F(0)]*(n-i-D-1))
    for i in range(D): M.append([F(0)]*i+list(reversed(dq))+[F(0)]*(n-i-D))
    return det(M)
def interpolate(xs,ys):
    """Newton interpolation -> coefficient list"""
    n=len(xs); c=list(ys)
    for j in range(1,n):
        for i in range(n-1,j-1,-1): c[i]=(c[i]-c[i-1])/(xs[i]-xs[i-j])
    p=[c[-1]]
    for i in range(n-2,-1,-1): p=padd(pmul(p,[-xs[i],F(1)]),[c[i]])
    return p
def certify(P,verbose=True):
    P={k:F(v) for k,v in P.items() if v}
    C=coeffs_t(P); D=len(C)-1; d=max(a for a,b in P)
    # (0)
    g=C[0]
    for c in C[1:]: g=pgcd(g,c) if any(c) else g
    if len(trim(g))>1: return False,'(0) common r-factor'
    # (1)
    lead_r=trim([sum(c for (a,b),c in P.items() if a==d and b==k) for k in range(D+1)])
    if not real_rooted(lead_r): return False,'(1) leading r-coefficient not real-rooted'
    # (2)
    L=C[D]
    degS=(2*D-1)*d
    xs=[F(k) for k in range(-(degS//2),degS-(degS//2)+1)]
    ys=[sylv(at_r(P,x)) for x in xs]
    S=interpolate(xs,ys)
    assert all(peval(S,x)==y for x,y in zip(xs,ys))
    if iszero(S): return False,'(2) discriminant identically zero (not handled)'
    Pi=sqfree(pmul(L,S))
    seq=sturm(Pi) if len(Pi)>1 else None
    ivs=isolate(Pi)
    # refine so that isolating intervals are strictly separated, then choose samples
    samples=[]
    if not ivs: samples=[F(0)]
    else:
        ivs=[list(x) for x in ivs]
        def shrink(iv):
            a,b=iv; mid=(a+b)/2
            if count_in(seq,a,mid)==1: iv[1]=mid
            else: iv[0]=mid
        changed=True
        while changed:
            changed=False
            for j in range(len(ivs)-1):
                if not ivs[j][1]<ivs[j+1][0]: shrink(ivs[j]); shrink(ivs[j+1]); changed=True
        samples=[ivs[0][0]-1]+[(ivs[j][1]+ivs[j+1][0])/2 for j in range(len(ivs)-1)]+[ivs[-1][1]+1]
        # verification of the sample set: Pi nonzero at samples, exactly one root between consecutive samples, none outside
        assert all(peval(Pi,s)!=0 for s in samples)
        assert all(count_in(seq,samples[j],samples[j+1])==1 for j in range(len(samples)-1))
        assert var_inf(seq,-1)-var_at(seq,samples[0])==0 and var_at(seq,samples[-1])-var_inf(seq,1)==0
    for s in samples:
        q=trim(at_r(P,s))
        if not real_rooted(q): return False,'(2) P(r0,t) not real-rooted at r0=%s'%s
    # (3) Hermite-Biehler at t0=i :  P(r,i) = p(r) + i q(r)
    p=[F(0)]*(d+1); q=[F(0)]*(d+1)
    for (a,b),c in P.items():
        k=b%4
        if k==0: p[a]+=c
        elif k==1: q[a]+=c
        elif k==2: p[a]-=c
        else: q[a]-=c
    p=trim(p); q=trim(q)
    if max(len(p),len(q))-1!=d: return False,'(3) degree drop at t=i'
    if len(pgcd(p,q))>1: return False,'(3) p,q not coprime'
    ok,lab=merged(p,q)
    if not ok or len(lab)!=len(p)+len(q)-2 or any(u==v for u,v in zip(lab,lab[1:])): return False,'(3) p,q do not strictly interlace'
    x0=F(0); w=peval(pder(q),x0)*peval(p,x0)-peval(q,x0)*peval(pder(p),x0)
    if not w<0: return False,'(3) Wronskian sign %s: zeros in upper half plane'%w
    return True,'deg_r=%d deg_t=%d deg Pi=%d, %d real zeros of Pi, %d samples all real-rooted'%(d,D,len(Pi)-1,len(ivs),len(samples))
if __name__=="__main__":
    from wflow import Fdiag
    # sanity: known stable / unstable examples
    print('sanity r+3t+rt :',certify({(1,0):1,(0,1):3,(1,1):1}))
    print('sanity (3,2) Fx+Fy = t^2(3+r)+t(8r+r^2)+r+r^2 (known NOT stable):',certify({(0,2):3,(1,2):1,(1,1):8,(2,1):1,(1,0):1,(2,0):1}))
    print('sanity 1+rt (not stable):',certify({(0,0):1,(1,1):1}))
    print('sanity 1-rt (stable):',certify({(0,0):1,(1,1):-1}))
    print('sanity r^2+t^2+1 (not stable):',certify({(0,0):1,(2,0):1,(0,2):1}))
    print('sanity (r+t)^2-1... (r+t+1)(r+2t+3) stable:',certify({(2,0):1,(1,1):3,(0,2):2,(1,0):4,(0,1):5,(0,0):3}))
    print('sanity r-t (not stable? r=t in H vanishes):',certify({(1,0):1,(0,1):-1}))
    N=int(sys.argv[1]) if len(sys.argv)>1 else 5
    for n in range(2,N+1):
        P=Fdiag(n)
        print('F_{%d,%d}(r,t):'%(n,n),certify(P)); sys.stdout.flush()
