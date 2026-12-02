"""Fast exact DP for two-layer valid words.
G3(m,n): dict {(i,j,k): coeff of r^i s^j t^k}, r=xx-descents, s=yx-descents, t=yy-descents.
F2(m,n): dict {(i,j)} with s:=r*s merged (descents with x bottom), t = yy descents.
State: (ux,uy,last) forward DP; y_j usable iff j>=m or x_j used."""
from fractions import Fraction as Fr
from rr import count_real_roots, trim
def G3(m,n,split=True):
    cur={(0,0,-1,-1):{(0,0,0):1}}
    for step in range(m+n):
        nxt={}
        for (ux,uy,lay,lab),poly in cur.items():
            for i in range(m):
                if not ux>>i&1:
                    if lay==1: d=(0,1,0)
                    elif lay==0 and i<lab: d=(1,0,0) if split else (0,1,0)
                    else: d=None
                    tgt=nxt.setdefault((ux|1<<i,uy,0,i),{})
                    if d is None:
                        for k,c in poly.items(): tgt[k]=tgt.get(k,0)+c
                    else:
                        for (a,b,e),c in poly.items():
                            k=(a+d[0],b+d[1],e); tgt[k]=tgt.get(k,0)+c
            for j in range(n):
                if not uy>>j&1 and (j>=m or ux>>j&1):
                    if lay==0 and j<lab: continue
                    tgt=nxt.setdefault((ux,uy|1<<j,1,j),{})
                    if lay==1 and j<lab:
                        for (a,b,e),c in poly.items():
                            k=(a,b,e+1); tgt[k]=tgt.get(k,0)+c
                    else:
                        for k,c in poly.items(): tgt[k]=tgt.get(k,0)+c
        cur=nxt
    tot={}
    for (ux,uy,lay,lab),poly in cur.items():
        for k,c in poly.items(): tot[k]=tot.get(k,0)+c
    return tot
def F2(m,n):
    g=G3(m,n,split=False)
    return {(b,e):c for (a,b,e),c in g.items()}
def line_restrict(P,A,B):
    """P dict {exponent tuple: coeff}; returns coeff list of u -> P(A+uB) (exact)."""
    k=len(A)
    # powers cache
    maxe=[max(e[i] for e in P) for i in range(k)]
    pw=[]
    for i in range(k):
        L=[[Fr(1)]]
        for _ in range(maxe[i]):
            p=L[-1]; q=[Fr(0)]*(len(p)+1)
            for j,x in enumerate(p): q[j]+=x*A[i]; q[j+1]+=x*B[i]
            L.append(q)
        pw.append(L)
    deg=sum(maxe)
    tot=[Fr(0)]*(deg+1)
    for e,c in P.items():
        p=[Fr(c)]
        for i in range(k):
            b=pw[i][e[i]]
            if len(b)==1:
                if b[0]!=1: p=[x*b[0] for x in p]
                continue
            q=[Fr(0)]*(len(p)+len(b)-1)
            for u,x in enumerate(p):
                if x:
                    for v,y in enumerate(b): q[u+v]+=x*y
            p=q
        for u,x in enumerate(p): tot[u]+=x
    return trim(tot)
def rand_dir(rng,k,mode=None):
    """random real point A and positive direction B, with unequal slopes"""
    A=[Fr(rng.randint(-40,40),rng.randint(1,8)) for _ in range(k)]
    B=[]
    for _ in range(k):
        u=rng.random()
        if u<.5: B.append(Fr(rng.randint(1,9),rng.randint(1,4)))
        elif u<.75: B.append(Fr(1,rng.randint(20,5000)))
        else: B.append(Fr(rng.randint(20,5000)))
    return A,B
def stable_test(P,trials,rng,k=None,zero_ok=True):
    """returns list of failing (A,B)"""
    k=k or len(next(iter(P)))
    fails=[]
    for _ in range(trials):
        A,B=rand_dir(rng,k)
        p=line_restrict(P,A,B)
        if len(p)<=1: continue
        r,d=count_real_roots(p)
        if r!=d: fails.append((A,B))
    return fails
if __name__=="__main__":
    import sys, biv2
    for m in range(0,5):
        for n in range(0,5):
            assert F2(m,n)=={k:v for k,v in biv2.F2(m,n).items()}, (m,n)
    print("core F2 agrees with biv2 up to (4,4)")
    print(G3(2,2),F2(2,2))
