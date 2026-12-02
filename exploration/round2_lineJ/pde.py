"""Search polynomial differential relation of degree<=3 for Y(x,t)=sum_{n>=0} D_n(t) x^{n+1}/(n!(n+1)!)
symbols: Y, Yx, Yxx, Yt (optionally Yxt); coefficients x^i t^j. mod p nullspace."""
from ser import *
from fit1 import rref_mod,P1
from itertools import combinations_with_replacement
import sys
N=14
def modp(fr): return fr.numerator*pow(fr.denominator,P1-2,P1)%P1
def mk(D):
    # series as dict {(xdeg,tdeg):val mod p}
    Y={}
    for n in range(N):
        for e,c in enumerate(D[n]):
            if c: Y[(n+1,e)]=modp(Fr(c,factorial(n)*factorial(n+1)))
    return Y
def dx(S): return {(a-1,b):c*a%P1 for (a,b),c in S.items() if a>=1}
def dt(S): return {(a,b-1):c*b%P1 for (a,b),c in S.items() if b>=1}
def mul(S,T,X):
    R={}
    for (a,b),c in S.items():
        for (a2,b2),c2 in T.items():
            if a+a2<=X:
                k=(a+a2,b+b2); R[k]=(R.get(k,0)+c*c2)%P1
    return R
def run(D,syms,deg,I,J,label,X=N-2):
    Y=mk(D)
    base={"Y":Y,"Yx":dx(Y),"Yxx":dx(dx(Y)),"Yt":dt(Y),"Yxt":dx(dt(Y)),"Ytt":dt(dt(Y))}
    # truncation: Y known to x^N, Yx to x^{N-1}, Yxx to x^{N-2}; products valid to x^{N-2} (lowest orders are >=0) ; keep x-degree<=X-I
    monos=[]
    for d in range(1,deg+1):
        for cmb in combinations_with_replacement(syms,d):
            S={(0,0):1}
            for s in cmb: S=mul(S,base[s],X)
            monos.append((cmb,S))
    unk=[];colsd=[]
    for cmb,S in monos:
        for i in range(I+1):
            for j in range(J+1):
                unk.append((cmb,i,j)); colsd.append({(a+i,b+j):c for (a,b),c in S.items() if a+i<=X})
    keys=sorted(set(k for c in colsd for k in c)); idx={k:i for i,k in enumerate(keys)}
    rows=[[0]*len(unk) for _ in keys]
    for u,c in enumerate(colsd):
        for k,v in c.items(): rows[idx[k]][u]=v
    rows,piv=rref_mod(rows,len(unk))
    print("%s syms=%s deg<=%d x^<=%d t^<=%d: unknowns=%d eqs=%d rank=%d nullity=%d"%(label,syms,deg,I,J,len(unk),len(keys),len(piv),len(unk)-len(piv)),flush=True)
    if 0<len(unk)-len(piv)<=3:
        free=[i for i in range(len(unk)) if i not in piv]
        for f in free:
            vec={unk[f]:1}
            for r,c in zip(rows,piv):
                if r[f]: vec[unk[c]]=(-r[f])%P1
            from fit1 import ratrec
            print("   relation:",{str(k):str(ratrec(v)) for k,v in vec.items()})
if __name__=="__main__":
    D=[[1],[1]]+[gen.Dp(n,n) for n in range(2,N)]
    D1=[[sum(d)] for d in D]
    run(D1,["Y","Yx","Yxx"],3,1,0,"t=1 sanity")
    run(D,["Y","Yx","Yxx","Yt"],3,1,2,"D(t)")
    run(D,["Y","Yx","Yxx","Yt"],3,1,3,"D(t)")
    run(D,["Y","Yx","Yt","Yxt"],3,1,2,"D(t)")
    run(D,["Y","Yx","Yxx","Yt","Yxt"],2,2,3,"D(t) quadratic")
    run(D,["Y","Yx","Yxx","Yt","Yxt","Ytt"],2,1,3,"D(t) quadratic")
