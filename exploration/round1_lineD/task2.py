import itertools, sys
from math import comb
from core import *
from fractions import Fraction as Fr
def binom(x,k):
    # generalized binomial for integer x (may be negative)
    r=Fr(1)
    for i in range(k): r*=Fr(x-i,i+1)
    return r
def d_val(P,m,n,p,q):
    return sum(c*binom(p-i+m,m)*binom(q-j+n,n) for (i,j),c in P.items())
def words(m,n):
    out=[]; w=[]
    ux=[0]*m; uy=[0]*n
    def rec():
        if len(w)==m+n: out.append(tuple(w)); return
        last=w[-1] if w else None
        for i in range(m):
            if not ux[i]: ux[i]=1; w.append((0,i)); rec(); w.pop(); ux[i]=0
        for j in range(n):
            if not uy[j] and (j>=m or ux[j]):
                if last and last[0]==0 and j<last[1]: continue
                uy[j]=1; w.append((1,j)); rec(); w.pop(); uy[j]=0
    rec(); return out
def d_brute(m,n,p,q):
    tot=0
    for w in words(m,n):
        # strictness flags along x-subword and y-subword
        xs=[]; ys=[]
        for k,l in enumerate(w):
            prev=w[k-1] if k else None
            if l[0]==0: xs.append(1 if (prev is not None and (prev[0]==1 or prev[1]>l[1])) else 0)
            else: ys.append(1 if (prev is not None and prev[0]==1 and prev[1]>l[1]) else 0)
        def cnt(flags,top):
            # number of sequences 0<=a_1<=..<=a_k<=top, with a_i>a_{i-1} if flags[i] (a_0=0 virtual, so flag on first means a_1>=1)
            k=len(flags); st=sum(flags)
            return comb(top-st+k,k) if top-st>=0 else 0
        tot+=cnt(xs,p)*cnt(ys,q)
    return tot
if __name__=="__main__":
    for (m,n) in [(2,2),(2,3),(3,2),(3,3)]:
        P=F2(m,n)
        ok=all(d_val(P,m,n,p,q)==d_brute(m,n,p,q) for p in range(4) for q in range(4))
        print("d(p,q) derivation check",(m,n),ok)
    # root structure of d: for which integers c is d(c,q)==0 for all q, or d(p,c)==0 for all p?
    for m in range(1,6):
        for n in range(1,6):
            P=F2(m,n)
            rp=[c for c in range(-m-3,3) if all(d_val(P,m,n,c,q)==0 for q in range(-n-2,n+4))]
            rq=[c for c in range(-n-3,3) if all(d_val(P,m,n,p,c)==0 for p in range(-m-2,m+4))]
            # reciprocity-type values
            tab=[[int(d_val(P,m,n,p,q)) for q in range(0,4)] for p in range(0,4)]
            neg=[[int(d_val(P,m,n,-p,-q)) for q in range(1,5)] for p in range(1,5)]
            print((m,n),"p-roots",rp,"q-roots",rq,"d(0..3,0..3)",tab,"d(-p,-q)",neg)
