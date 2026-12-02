"""Scan all set partitions of {p,q,c,d,e,g,w} (and of {p,q,c,d,e,g} with w=0):
 closure of TX / TY under the identification (linear-algebra criterion using the 3 independent linear relations
 among exponents), and stability of the specialised homogeneous K^_{n,n} (random lines in the positive orthant, exact Sturm)."""
import sys, random
from fractions import Fraction as F
sys.path.append('..')
from rr import count_real_roots
from klib import *
def partitions(s):
    if not s: yield []; return
    a=s[0]
    for part in partitions(s[1:]):
        yield [[a]]+part
        for i in range(len(part)):
            yield part[:i]+[[a]+part[i]]+part[i+1:]
def nullspace(rows,ncol):
    rows=[[F(x) for x in r] for r in rows]; piv=[]; r=0
    for c in range(ncol):
        pr=next((i for i in range(r,len(rows)) if rows[i][c]!=0),None)
        if pr is None: continue
        rows[r],rows[pr]=rows[pr],rows[r]
        x=rows[r][c]; rows[r]=[v/x for v in rows[r]]
        for i in range(len(rows)):
            if i!=r and rows[i][c]!=0:
                f=rows[i][c]; rows[i]=[a-f*b for a,b in zip(rows[i],rows[r])]
        piv.append(c); r+=1
        if r==len(rows): break
    free=[c for c in range(ncol) if c not in piv]; basis=[]
    for fc in free:
        v=[F(0)]*ncol; v[fc]=F(1)
        for i,pc in enumerate(piv): v[pc]=-rows[i][fc]
        basis.append(v)
    return basis
CONS=[[1,1,0,0,1,0,0],[0,0,1,1,0,1,1],[1,1,0,0,0,1,1]]
def closed(T,sub,w0=False):
    """sub[i] = block index (int) ; if w0, variable W is set to 0"""
    idx=[i for i in range(7) if not (w0 and i==W)]
    nb=1+max(sub[i] for i in idx)
    M=[[1 if sub[i]==b else 0 for i in idx] for b in range(nb)]
    cons=[[r[i] for i in idx] for r in CONS]
    rho={}
    for col,i in enumerate(idx):
        a,b=T[i]
        if w0 and W in (a,b): continue
        lm=[0]*nb; lm[sub[a]]+=1; lm[sub[b]]+=1; lm[sub[i]]-=1
        rho.setdefault(tuple(lm),[0]*len(idx))[col]=1
    if w0:
        # also need: no contribution from w^1 monomials into w^0: T[W] output must contain W
        if W not in T[W]: return False
    for v in nullspace(M+cons,len(idx)):
        for row in rho.values():
            if sum(a*b for a,b in zip(row,v))!=0: return False
    return True
def line_poly(poly,a,b):
    """poly dict in k vars; z_i=a_i+s*b_i -> coefficient list in s (ints)"""
    k=len(a); tot=[0]
    cache={}
    def pw(i,e):
        if (i,e) not in cache:
            r=[1]
            for _ in range(e):
                r2=[0]*(len(r)+1)
                for j,x in enumerate(r): r2[j]+=x*a[i]; r2[j+1]+=x*b[i]
                r=r2
            cache[(i,e)]=r
        return cache[(i,e)]
    for ex,cf in poly.items():
        term=[cf]
        for i in range(k):
            if ex[i]:
                q=pw(i,ex[i]); r=[0]*(len(term)+len(q)-1)
                for x,u in enumerate(term):
                    if u:
                        for y,v in enumerate(q): r[x+y]+=u*v
                term=r
        if len(term)>len(tot): tot+=[0]*(len(term)-len(tot))
        for j,x in enumerate(term): tot[j]+=x
    while len(tot)>1 and tot[-1]==0: tot.pop()
    return tot
def stable_test(poly,k,trials,rng,signs=None):
    for _ in range(trials):
        a=[rng.randint(-12,12) for _ in range(k)]
        b=[rng.randint(1,12)*(1 if signs is None else signs[i]) for i in range(k)]
        p=line_poly(poly,a,b)
        if len(p)<=2: continue
        r,n=count_real_roots(p)
        if r!=n: return False
    return True
def name(part): return '|'.join(''.join(VARS[i] for i in sorted(b)) for b in sorted(part,key=min))
if __name__=="__main__":
    rng=random.Random(2026)
    KD={n:dp(n,n) for n in (2,3,4)}
    out=[]
    for w0 in (False,True):
        base=[i for i in range(7) if not(w0 and i==W)]
        for part in partitions(base):
            if len(part)<2: continue
            sub=[None]*7
            for b,blk in enumerate(part):
                for i in blk: sub[i]=b
            cy=closed(TY,sub,w0); cx=closed(TX,sub,w0)
            s2=[s if s is not None else ('const',0) for s in sub]
            st=0
            for n in (2,3,4):
                if stable_test(spec(KD[n],s2),len(part),60 if n<4 else 25,rng): st=n
                else: break
            out.append((w0,part,cx,cy,st))
    import pickle; pickle.dump(out,open('scan.pkl','wb'))
    for w0 in (False,True):
        rows=[o for o in out if o[0]==w0]
        print("=== w=0 ===" if w0 else "=== w free ===", len(rows),"partitions with >=2 blocks")
        print(" closed under TX:",sum(o[2] for o in rows)," TY:",sum(o[3] for o in rows)," both:",sum(o[2] and o[3] for o in rows))
        st=[o for o in rows if o[4]==4]
        print(" pass line-stability for n=2,3,4:",len(st))
        # finest stable ones (minimal under refinement)
        def refines(a,b): # a refines b
            return all(any(set(x)<=set(y) for y in b) for x in a)
        mins=[o for o in st if not any(o2 is not o and refines(o2[1],o[1]) for o2 in st)]
        print(" finest stable partitions:")
        for o in mins: print("   ",name(o[1]),"TX-closed" if o[2] else "","TY-closed" if o[3] else "")
        print(" stable AND closed for at least one operator:")
        for o in st:
            if o[2] or o[3]: print("   ",name(o[1]),"TX" if o[2] else "","TY" if o[3] else "")
        print(" fail first at n: ",{n:sum(1 for o in rows if o[4]==n-1) for n in (2,3,4)})
