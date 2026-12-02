"""Exact polynomial tools: root isolation, interlacing, common interlacer. Polys = coefficient lists (low->high)."""
from fractions import Fraction as F
from functools import lru_cache
def trim(a):
    a=list(a)
    while len(a)>1 and a[-1]==0: a.pop()
    return a
def padd(a,b,c=1):
    n=max(len(a),len(b)); return trim([(a[i] if i<len(a) else 0)+c*(b[i] if i<len(b) else 0) for i in range(n)])
def pmul(a,b):
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b): r[i+j]+=x*y
    return trim(r)
def pder(a): return trim([i*a[i] for i in range(1,len(a))] or [0])
def pdivmod(a,b):
    a=[F(x) for x in a]; b=trim(b)
    if len(a)<len(b): return [F(0)],trim(a)
    q=[F(0)]*(len(a)-len(b)+1)
    for d in range(len(a)-len(b),-1,-1):
        c=a[d+len(b)-1]/b[-1]; q[d]=c
        if c:
            for i in range(len(b)): a[i+d]-=c*b[i]
    return trim(q),trim(a[:len(b)-1] or [F(0)])
def iszero(a): return not any(a)
def pgcd(a,b):
    a=trim([F(x) for x in a]); b=trim([F(x) for x in b])
    while not iszero(b): a,b=b,pdivmod(a,b)[1]
    return [x/a[-1] for x in a]
def peval(a,x):
    r=F(0)
    for c in reversed(a): r=r*x+c
    return r
def sqfree(p):
    g=pgcd(p,pder(p))
    return pdivmod(p,g)[0] if len(g)>1 else trim([F(x) for x in p])
def sturm(p):
    seq=[p,pder(p)]
    while len(seq[-1])>1:
        seq.append([-x for x in pdivmod(seq[-2],seq[-1])[1]])
        if iszero(seq[-1]): seq.pop(); break
    return seq
def sgn(x): return (x>0)-(x<0)
def var_at(seq,x):
    s=[sgn(peval(q,x)) for q in seq]; s=[v for v in s if v]
    return sum(1 for u,v in zip(s,s[1:]) if u!=v)
def var_inf(seq,sign):
    s=[sgn(q[-1])*(1 if sign>0 or (len(q)-1)%2==0 else -1) for q in seq]; s=[v for v in s if v]
    return sum(1 for u,v in zip(s,s[1:]) if u!=v)
def nreal(p):
    """(#distinct real roots, deg sqfree part)"""
    p=sqfree(p)
    if len(p)<=1: return 0,0
    seq=sturm(p); return var_inf(seq,-1)-var_inf(seq,1), len(p)-1
def real_rooted(p):
    p=trim(p)
    if len(p)<=1: return True
    a,b=nreal(p); return a==b
def isolate(p):
    """p squarefree; returns list of intervals (a,b] each with exactly one real root, ascending"""
    p=trim(p)
    if len(p)<=1: return []
    seq=sturm(p)
    B=1+max(abs(F(c)/p[-1]) for c in p[:-1]) if len(p)>1 else F(1)
    B=F(B)
    out=[]
    def rec(a,b,va,vb):
        k=va-vb
        if k==0: return
        if k==1: out.append((a,b)); return
        m=(a+b)/2; vm=var_at(seq,m)
        rec(a,m,va,vm); rec(m,b,vm,vb)
    rec(-B,B,var_at(seq,-B),var_at(seq,B))
    return out
def count_in(seq,a,b): return var_at(seq,a)-var_at(seq,b)
def merged(f,g):
    """returns (ok, labels) : labels = list of 'f'/'g' for roots of f/gcd and g/gcd with multiplicity, ascending.
    ok False if f or g not real-rooted."""
    f=trim([F(x) for x in f]); g=trim([F(x) for x in g])
    if not(real_rooted(f) and real_rooted(g)): return False,None
    h=pgcd(f,g)
    f1=pdivmod(f,h)[0]; g1=pdivmod(g,h)[0]
    P=sqfree(pmul(f1,g1))
    ivs=isolate(P)
    def chain(q):
        res=[]
        while len(q)>1:
            res.append(sturm(sqfree(q))); q=pgcd(q,pder(q))
        return res
    cf=chain(f1); cg=chain(g1)
    lab=[]
    for (a,b) in ivs:
        mf=sum(1 for s in cf if count_in(s,a,b)>0); mg=sum(1 for s in cg if count_in(s,a,b)>0)
        assert (mf==0)!=(mg==0),(mf,mg)
        lab+=['f']*mf+['g']*mg
    assert len(lab)==len(f1)+len(g1)-2
    return True,lab
def relation(f,g):
    """returns string: 'NRR' if one not real-rooted; else flags: I (interlace/alternate weakly), with direction
    '<' (f<<g: largest non-common root is g's, or equal) ; C (common interlacer) ; X none"""
    if iszero(f) or iszero(g): return 'I='
    ok,lab=merged(f,g)
    if not ok: return 'NRR'
    if not lab: return 'I='
    alt=all(u!=v for u,v in zip(lab,lab[1:]))
    if alt:
        return 'I<' if lab[-1]=='g' else 'I>'     # f<<g : g has the largest root
    # common interlacer: from the top, running difference in {-1,0,1}
    d=0; ok=True
    for c in reversed(lab):
        d+=1 if c=='f' else -1
        if abs(d)>1: ok=False;break
    return 'C' if ok else 'X'
def ll(f,g):
    """f << g in Wagner/Branden convention (g's largest root >= f's; alternating; deg g in {deg f, deg f+1}) weakly"""
    r=relation(f,g); 
    if r=='I=': return True
    return r=='I<'
if __name__=="__main__":
    f=[F(-1),F(0),F(1)]; g=[F(0),F(1)]
    print(relation(f,g),relation(g,f),relation([2,-3,1],[12,-7,1]),relation([2,-3,1],[3,-4,1]),relation([4,-5,1],[6,-5,1]),relation([1,2,1],[3,4,1]),relation([1,0,1],[1,1]))
