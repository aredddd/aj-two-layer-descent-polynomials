"""Property Q for k_{m,n}(t',w)=K_{m,n}(1+w,t'+w,w):  for every t' in H,  0 is NOT in the convex hull of
{w-zeros of k(t',.)} U {-1,-t'}.   (Preserved by (1+w)(t'+w)d/dw by Gauss-Lucas; implies k(t',0)!=0, i.e. D real-rooted.)
(1) exact necessary test: k(t', lam*t'+mu) real-rooted in t' for lam,mu>=0  (zeros avoid the sector 0<=arg w<=arg t')
(2) floating-point test of the hull condition via Durand-Kerner roots."""
import sys, random, cmath, math
from ktilde2 import *
rng=random.Random(9)
def roots(coefs):
    # coefs low->high complex ; Durand-Kerner
    c=[x/coefs[-1] for x in coefs]; n=len(c)-1
    z=[(0.4+0.9j)**k*(1+abs(c[0])**(1.0/n)) for k in range(n)]
    for it in range(4000):
        mx=0
        for i in range(n):
            p=0
            for x in reversed(c): p=p*z[i]+x
            q=1
            for j in range(n):
                if j!=i: q*=(z[i]-z[j])
            if q==0: q=1e-30
            dz=p/q; z[i]-=dz; mx=max(mx,abs(dz))
        if mx<1e-13: break
    return z
def hull_margin(pts):
    """max angular gap between consecutive arguments minus pi ( >0 iff strictly in an open half-plane )"""
    a=sorted(cmath.phase(p) for p in pts)
    gaps=[a[i+1]-a[i] for i in range(len(a)-1)]+[a[0]+2*math.pi-a[-1]]
    return max(gaps)-math.pi
def rnd():
    u=rng.random()
    if u<.2: return Fr(0)
    if u<.4: return Fr(1,rng.randint(10,2000))
    if u<.8: return Fr(rng.randint(1,12),rng.randint(1,5))
    return Fr(rng.randint(20,3000))
for (m,n) in [(1,1),(2,2),(3,3),(4,4),(5,5),(6,6),(2,3),(2,5),(3,4),(3,6),(4,6)]:
    kfull=ktil(m,n)
    k,e=reduce_k(kfull)
    dg=max(i+j for i,j in k)
    # (1) exact
    bad=0
    for _ in range(300):
        lam,mu=rnd(),rnd()
        dw=max(j for i,j in k)
        # substitute w=lam*t+mu
        pw=[[Fr(1)]]
        for _2 in range(dw):
            p=pw[-1]; q=[Fr(0)]*(len(p)+1)
            for a,x in enumerate(p): q[a]+=x*mu; q[a+1]+=x*lam
            pw.append(q)
        tot=[Fr(0)]*(dg+dw+2)
        for (i,j),c in k.items():
            for a,x in enumerate(pw[j]): tot[a+i]+=c*x
        tot=trim(tot)
        if len(tot)>1:
            r,d=count_real_roots(tot)
            if r!=d: bad+=1
    # (2) numeric hull
    worst=9; nb=0
    if max(j for i,j in k)>=1:
        for _ in range(400):
            u=rng.random()
            mod=math.exp(rng.uniform(-4,4)); th=rng.uniform(0.002,math.pi-0.002) if u<.7 else (rng.choice([1e-3,1e-2,math.pi-1e-2,math.pi-1e-3]))
            tp=cmath.rect(mod,th)
            dw=max(j for i,j in k)
            co=[0j]*(dw+1)
            for (i,j),c in k.items(): co[j]+=c*tp**i
            while abs(co[-1])==0: co.pop()
            zs=roots(co) if len(co)>1 else []
            mg=hull_margin(zs+[-1+0j,-tp])
            worst=min(worst,mg); nb+=(mg<=1e-9)
    print((m,n),"cofactor degree",dg,"| exact sector test fails/300:",bad,"| hull condition violated in",nb,"of 400 samples, min margin %.4f rad"%worst,flush=True)
