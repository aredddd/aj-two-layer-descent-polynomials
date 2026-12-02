"""G4(m,n): dict {(a,b,c,e)}: r^a sigma^b t^c v^e ; r=xx-desc, sigma=yx-desc, t=yy-desc, e=1 iff last letter is y."""
from core import *
import biv2
def G4(m,n):
    cur={(0,0,-1,-1):{(0,0,0):1}}
    for step in range(m+n):
        nxt={}
        for (ux,uy,lay,lab),poly in cur.items():
            for i in range(m):
                if not ux>>i&1:
                    if lay==1: d=(0,1,0)
                    elif lay==0 and i<lab: d=(1,0,0)
                    else: d=(0,0,0)
                    tgt=nxt.setdefault((ux|1<<i,uy,0,i),{})
                    for (a,b,e),c in poly.items():
                        k=(a+d[0],b+d[1],e); tgt[k]=tgt.get(k,0)+c
            for j in range(n):
                if not uy>>j&1 and (j>=m or ux>>j&1):
                    if lay==0 and j<lab: continue
                    tgt=nxt.setdefault((ux,uy|1<<j,1,j),{})
                    d=1 if (lay==1 and j<lab) else 0
                    for (a,b,e),c in poly.items():
                        k=(a,b,e+d); tgt[k]=tgt.get(k,0)+c
        cur=nxt
    tot={}
    for (ux,uy,lay,lab),poly in cur.items():
        for (a,b,e),c in poly.items():
            k=(a,b,e,lay); tot[k]=tot.get(k,0)+c
    return tot,len(cur)
def subs_lin(P,rows):
    """P dict over k vars; substitute var_i = sum_j rows[i][j]*z_j (new vars z). returns dict over len(rows[0]) vars"""
    from itertools import product
    nz=len(rows[0])
    def mul(p,q):
        r={}
        for e1,c1 in p.items():
            for e2,c2 in q.items():
                e=tuple(x+y for x,y in zip(e1,e2)); r[e]=r.get(e,0)+c1*c2
        return r
    lin=[{tuple(1 if jj==j else 0 for jj in range(nz)):Fr(row[j]) for j in range(nz) if row[j]!=0} for row in rows]
    powc=[{0:{tuple([0]*nz):Fr(1)}} for _ in rows]
    def pw(i,e):
        if e not in powc[i]: powc[i][e]=mul(pw(i,e-1),lin[i])
        return powc[i][e]
    out={}
    for e,c in P.items():
        term={tuple([0]*nz):Fr(c)}
        for i,ei in enumerate(e):
            if ei: term=mul(term,pw(i,ei))
        for k,v in term.items(): out[k]=out.get(k,0)+v
    return {k:v for k,v in out.items() if v!=0}
if __name__=="__main__":
    g,ns=G4(5,5); print("states (5,5):",ns)
    f={}
    for (a,b,c,e),v in g.items(): f[(a+b,c)]=f.get((a+b,c),0)+v
    assert f==biv2.F2(5,5); print("G4(5,5) merges to biv2.F2(5,5): ok")
