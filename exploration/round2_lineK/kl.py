import sys,os,pickle
HERE=os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0,os.path.join(HERE,'../lineJ'))
from lib import *
import gen
from pk import pkt, gb
from math import comb,factorial,gcd
from itertools import permutations
def brute(n):
    """F_{n,n}(r,t) from the definition"""
    out={}
    L=[('x',i) for i in range(1,n+1)]+[('y',i) for i in range(1,n+1)]
    for w in permutations(L):
        pos={l:i for i,l in enumerate(w)}
        if any(pos[('x',i)]>pos[('y',i)] for i in range(1,n+1)): continue
        ok=True;a=b=0
        for u,v in zip(w,w[1:]):
            if u[0]=='x' and v[0]=='y' and v[1]<u[1]: ok=False;break
            if u[0]=='x' and v[0]=='x' and v[1]<u[1]: a+=1
            elif (u[0]=='y' and v[0]=='x') or (u[0]=='y' and v[0]=='y' and v[1]<u[1]): b+=1
        if ok: out[(a,b)]=out.get((a,b),0)+1
    return out
_c={}
def P(n):
    """p_n(k,t) as dict {(i,j)}: coeff of k^i t^j"""
    if n not in _c:
        fn=os.path.join(HERE,'pk_%d.pkl'%n)
        if os.path.exists(fn): _c[n]=pickle.load(open(fn,'rb'))
        else:
            _c[n]=pkt(n,d=n-1) if n>1 else {(0,0):Fr(1)}
            pickle.dump(_c[n],open(fn,'wb'))
    return _c[n]
def at_k(p,k):
    J=max(j for i,j in p)
    return [sum(c*Fr(k)**i for (i,j),c in p.items() if j==jj) for jj in range(J+1)]
def at_t(p,t):
    I=max(i for i,j in p)
    return [sum(c*Fr(t)**j for (i,j),c in p.items() if i==ii) for ii in range(I+1)]
def kcoef(p):
    """list over i of t-poly (coef of k^i)"""
    I=max(i for i,j in p);J=max(j for i,j in p)
    return [[p.get((i,j),Fr(0)) for j in range(J+1)] for i in range(I+1)]
def clr(pol):
    """clear denominators, strip content -> int list"""
    pol=[Fr(c) for c in pol]
    l=1
    for c in pol: l=l*c.denominator//gcd(l,c.denominator)
    q=[int(c*l) for c in pol]; g=0
    for c in q: g=gcd(g,c)
    return [c//g for c in q] if g else q
def strip0(pol):
    pol=list(pol)
    while len(pol)>1 and pol[-1]==0: pol.pop()
    return pol
def lowstrip(pol):
    v=0
    while v<len(pol)-1 and pol[v]==0: v+=1
    return pol[v:],v
# ---- factor patterns mod p
def _pm(a,b,f,p):
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b): r[i+j]=(r[i+j]+x*y)%p
    return _mod(r,f,p)
def _mod(r,f,p):
    r=r[:];d=len(f)-1;inv=pow(f[-1],p-2,p)
    while len(r)>d:
        c=r[-1]*inv%p
        if c:
            for i in range(d+1): r[len(r)-1-d+i]=(r[len(r)-1-d+i]-c*f[i])%p
        r.pop()
    while len(r)>1 and r[-1]==0: r.pop()
    return r
def _gcd(a,b,p):
    while any(b):
        while len(b)>1 and b[-1]==0:b.pop()
        a,b=b,_mod(a,b,p) if len(a)>=len(b) else a
        if len(b)==1 and b[0]==0: break
    return a
def _powx(e,f,p):
    res=[1];base=[0,1]
    while e:
        if e&1: res=_pm(res,base,f,p)
        base=_pm(base,base,f,p); e>>=1
    return res
def _div(a,b,p):
    a=a[:];q=[0]*(len(a)-len(b)+1);inv=pow(b[-1],p-2,p)
    for i in range(len(q)-1,-1,-1):
        c=a[i+len(b)-1]*inv%p;q[i]=c
        for j in range(len(b)): a[i+j]=(a[i+j]-c*b[j])%p
    return q
def ddf(f,p):
    """degree pattern of squarefree f mod p, or None if not squarefree/degree drops"""
    f=[c%p for c in f]
    if f[-1]==0: return None
    df=[(i*c)%p for i,c in enumerate(f)][1:]
    while len(df)>1 and df[-1]==0: df.pop()
    if not any(df): return None
    g=_gcd(f[:],df[:],p)
    if len(g)>1: return None
    pat=[];h=[0,1];d=0;f=f[:]
    while len(f)-1>=2*(d+1):
        d+=1
        # h = h^p mod f
        res=[1];base=h;e=p
        while e:
            if e&1: res=_pm(res,base,f,p)
            base=_pm(base,base,f,p); e>>=1
        h=res
        t=h[:]+[0]*(2-len(h)) ; t[1]=(t[1]-1)%p
        while len(t)>1 and t[-1]==0:t.pop()
        g=_gcd(f[:],t,p) if any(t) else f[:]
        dg=len(g)-1
        if dg>0:
            pat+= [d]*(dg//d)
            f=_div(f,g,p); h=_mod(h,f,p) if len(f)>1 else [0]
    if len(f)>1: pat.append(len(f)-1)
    return sorted(pat)
def possible_degs(f):
    """set of possible degrees of a proper factor over Q, using patterns mod primes (f int list). empty => irreducible"""
    n=len(f)-1; poss=set(range(1,n))
    for p in [3,5,7,11,13,17,19,23,29,31,37,41,43,47,53,59,61,67,71,73,79,83,89,97,101,103,107,109,113,127,131]:
        pat=ddf(f,p)
        if pat is None: continue
        s={0}
        for d in pat: s|={x+d for x in s}
        poss&=s
        if not poss: break
    return poss
def rat_roots(f):
    """rational roots of int poly via Sturm isolation is overkill; use divisor search when small, else skip"""
    f=strip0(f); f,v=lowstrip(f)
    roots=[Fr(0)]*v
    a0=abs(f[0]);an=abs(f[-1])
    if a0>10**14 or an>10**14: return roots,None
    def divs(x):
        r=[];i=1
        while i*i<=x and i<3*10**6:
            if x%i==0: r+= [i,x//i]
            i+=1
        return r if i*i>x else None
    d0=divs(a0);dn=divs(an)
    if d0 is None or dn is None: return roots,None
    for q in dn:
        for pp in d0:
            for s in (1,-1):
                x=Fr(s*pp,q)
                if x not in roots and ev(f,x)==0: roots.append(x)
    return roots,True
def fdesc(pol):
    """short description of factorization structure"""
    f=clr(pol); f=strip0(f); f,v=lowstrip(f)
    if f[-1]<0: f=[-c for c in f]
    s="t^%d*"%v if v else ""
    if len(f)<=1: return s+"const"
    pd=possible_degs(f)
    return s+("irred(deg %d)"%(len(f)-1) if not pd else "deg %d, possible factor degs %s"%(len(f)-1,sorted(pd)))
def interl(f,g):
    """f << g : both real rooted, roots interlace, (weak). returns bool via lib.interlace + realrootedness"""
    f=strip0(list(f));g=strip0(list(g))
    return real_rooted(f) and real_rooted(g) and interlace(f,g)
if __name__=="__main__":
    for n in range(1,5):
        assert brute(n)==gen.F(n,n),n
    print("brute F_n == gen.F(n,n) for n<=4: OK")
    for n in range(2,7):
        Fd=gen.F(n,n); p=P(n)
        # check sum_k r^k p(k,t) (1-r)^n == F up to order
        K=n+3
        for j in range(n+1):
            ser=[sum(c*Fr(k)**i for (i,jj),c in p.items() if jj==j) for k in range(K)]
            # multiply by (1-r)^n
            out=[sum(ser[k-i]*(-1)**i*comb(n,i) for i in range(min(k,n)+1)) for k in range(K)]
            assert out==[Fd.get((k,j),0) for k in range(K)],(n,j)
    print("p_n(k,t) transform check n<=6: OK")
    for n in range(7,15): P(n)
    print("cached p_n to 14")
