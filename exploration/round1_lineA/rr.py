from fractions import Fraction as F
def trim(a):
    a=list(a)
    while len(a)>1 and a[-1]==0: a.pop()
    return a
def pder(a): return [i*a[i] for i in range(1,len(a))] or [F(0)]
def pmod(a,b):
    a=list(a)
    while len(a)>=len(b) and any(a):
        c=a[-1]/b[-1]; d=len(a)-len(b)
        for i in range(len(b)): a[i+d]-=c*b[i]
        a.pop()
        a=trim(a) if a else [F(0)]
    return a if a else [F(0)]
def count_real_roots(p):
    """(#distinct real roots, degree of squarefree part). Exact."""
    p=trim([F(x) for x in p])
    a,b=p,trim(pder(p))
    while any(b): a,b=b,trim(pmod(a,b))
    g=a
    if len(g)>1:           # squarefree part = p/g
        q=[F(0)]*(len(p)-len(g)+1); r=list(p)
        while len(r)>=len(g) and any(r):
            c=r[-1]/g[-1]; d=len(r)-len(g); q[d]=c
            for i in range(len(g)): r[i+d]-=c*g[i]
            r.pop()
        p=trim(q)
    n=len(p)-1
    if n<=0: return 0,0
    seq=[p,trim(pder(p))]
    while len(seq[-1])>1:
        seq.append([-x for x in trim(pmod(seq[-2],seq[-1]))])
    lead=lambda q:(q[-1]>0)-(q[-1]<0)
    def var(f):
        s=[x for x in map(f,seq) if x]; return sum(1 for u,v in zip(s,s[1:]) if u!=v)
    return var(lambda q:lead(q)*(-1)**(len(q)-1))-var(lead), n
def real_rooted(p):
    r,n=count_real_roots(p); return r==n
