from fractions import Fraction as F
def interp(xs,ys):
    n=len(xs); res=[F(0)]*n
    for i in range(n):
        num=[F(1)]; den=F(1)
        for j in range(n):
            if j!=i:
                num=[F(0)]+num
                for r in range(len(num)-1): num[r]-=xs[j]*num[r+1]
                den*=xs[i]-xs[j]
        for r in range(n): res[r]+=ys[i]*num[r]/den
    while len(res)>1 and res[-1]==0: res.pop()
    return res
def ev(p,x):
    r=F(0)
    for c in reversed(p): r=r*x+c
    return r
def rat_roots(p):
    """strip rational linear factors; return list of roots and residual"""
    from math import gcd
    p=list(p); roots=[]
    while True:
        # clear denominators
        l=1
        for c in p: l=l*c.denominator//gcd(l,c.denominator)
        ip=[int(c*l) for c in p]
        if len(ip)<=1: break
        found=False
        if ip[0]==0: r=F(0); found=True
        else:
            a0=abs(ip[0]); an=abs(ip[-1])
            if a0>10**12 or an>10**12: break
            ds=lambda v:[d for d in range(1,min(v,2000)+1) if v%d==0]
            for pn in ds(a0):
                for qn in ds(an):
                    for s in (1,-1):
                        r=F(s*pn,qn)
                        if ev(p,r)==0: found=True; break
                    if found: break
                if found: break
        if not found: break
        roots.append(r)
        # divide by (x-r)
        q=[F(0)]*(len(p)-1); carry=F(0)
        for i in range(len(p)-1,0,-1):
            carry=p[i]+carry*r; q[i-1]=carry
        p=q
    return roots,p
