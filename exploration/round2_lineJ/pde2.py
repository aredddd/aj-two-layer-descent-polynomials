"""Polynomial differential relations for Y(x,r,t)=sum_n F_{n,n}(r,t) x^{n+1}/(n!(n+1)!) (F_0=F_1=1). mod p."""
from lib import *
from fit1 import rref_mod,P1,ratrec
from itertools import combinations_with_replacement, product
from math import factorial
import sys,time
def modp(fr): return fr.numerator*pow(fr.denominator,P1-2,P1)%P1
def series(N,norm):
    Y={(1,0,0):modp(Fr(1,norm(0)))}
    for n in range(1,N):
        for (i,j),c in gen.F(n,n).items(): Y[(n+1,i,j)]=modp(Fr(c,norm(n)))
    return Y
def d(S,v):
    R={}
    for k,c in S.items():
        if k[v]>=1:
            kk=list(k); kk[v]-=1; R[tuple(kk)]=c*k[v]%P1
    return R
def mul(S,T,X):
    R={}
    for (a,b,e),c in S.items():
        for (a2,b2,e2),c2 in T.items():
            if a+a2<=X:
                k=(a+a2,b+b2,e+e2); R[k]=(R.get(k,0)+c*c2)%P1
    return R
def run(N,syms,deg,coefmons,label,norm=lambda n:factorial(n)*factorial(n+1),mindeg=1):
    t0=time.time()
    Y=series(N,norm); X=N-2
    base={"Y":Y,"Yx":d(Y,0),"Yxx":d(d(Y,0),0),"Yr":d(Y,1),"Yt":d(Y,2),"Yxr":d(d(Y,0),1),"Yxt":d(d(Y,0),2),"Yrt":d(d(Y,1),2),"Yrr":d(d(Y,1),1),"Ytt":d(d(Y,2),2)}
    cache={():{(0,0,0):1}}
    def prod(cmb):
        if cmb not in cache: cache[cmb]=mul(prod(cmb[:-1]),base[cmb[-1]],X)
        return cache[cmb]
    unk=[];colsd=[]
    mx=max(m[0] for m in coefmons)
    for dd in range(mindeg,deg+1):
        for cmb in combinations_with_replacement(syms,dd):
            S=prod(cmb)
            for (i,j,e) in coefmons:
                unk.append((cmb,(i,j,e))); colsd.append({(a+i,b+j,c+e):v for (a,b,c),v in S.items() if a+i<=X})
    keys=sorted(set(k for c in colsd for k in c)); idx={k:i for i,k in enumerate(keys)}
    rows=[[0]*len(unk) for _ in keys]
    for u,c in enumerate(colsd):
        for k,v in c.items(): rows[idx[k]][u]=v
    rows=[r for r in rows if any(r)]
    neq=len(rows)
    rows,piv=rref_mod(rows,len(unk))
    nul=len(unk)-len(piv)
    print("%s N=%d syms=%s deg<=%d coefmons=%d: unknowns=%d eqs=%d rank=%d nullity=%d (%.0fs)"%(label,N,syms,deg,len(coefmons),len(unk),neq,len(piv),nul,time.time()-t0),flush=True)
    if 0<nul<=4:
        ps=set(piv); free=[i for i in range(len(unk)) if i not in ps]
        for f in free:
            vec={unk[f]:1}
            for r,c in zip(rows,piv):
                if r[f]: vec[unk[c]]=(-r[f])%P1
            print("   relation:",{str(k):str(ratrec(v)) for k,v in vec.items()})
    return nul
if __name__=="__main__":
    N=int(sys.argv[1]); which=sys.argv[2]
    one=[(0,0,0)]; cx=[(0,0,0),(1,0,0)]
    cxrt=[(i,j,e) for i in (0,1) for j in (0,1) for e in (0,1)]
    crt2=[(i,j,e) for i in (0,1) for j in (0,1,2) for e in (0,1,2)]
    if which=="q":
        run(N,["Y","Yx","Yxx","Yr","Yt","Yxr","Yxt"],2,cxrt,"quadratic")
        run(N,["Y","Yx","Yxx","Yr","Yt","Yxr","Yxt","Yrt","Yrr","Ytt"],2,cxrt,"quadratic+2nd order rt")
    if which=="q2":
        run(N,["Y","Yx","Yxx","Yr","Yt","Yxr","Yxt"],2,crt2,"quadratic, coef deg (1,2,2)")
    if which=="c":
        run(N,["Y","Yx","Yxx","Yr","Yt"],3,cxrt,"cubic 5 syms")
    if which=="c2":
        run(N,["Y","Yx","Yxx","Yr","Yt","Yxr","Yxt"],3,cx+[(0,1,0),(0,0,1)],"cubic 7 syms")
