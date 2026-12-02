"""Stability / real-rootedness tests on the refined objects (necessary conditions via exact Sturm on random real lines)."""
from hl import *
from state import Pi, collapse, chain_words
import random, sys
sys.path.insert(0,'../round2/lineJ')
from ref_lib import real_rooted
def H3(n):
    """dict {(dx,f,bd)}: all chain words by (xx-desc, other desc, bad gaps); subset DP"""
    cur={(0,0,-1):{(0,0,0):1}}
    for _ in range(2*n):
        nxt={}
        for (ux,uy,last),poly in cur.items():
            for a in range(2*n):
                if a<n:
                    if ux>>a&1: continue
                    key=(ux|1<<a,uy,a)
                    dlt=(1,0,0) if (0<=last<n and a<last) else ((0,1,0) if last>=n else (0,0,0))
                else:
                    j=a-n
                    if uy>>j&1 or not ux>>j&1: continue
                    key=(ux,uy|1<<j,a)
                    dlt=(0,0,1) if (0<=last<n and j<last) else ((0,1,0) if (last>=n and a<last) else (0,0,0))
                tgt=nxt.setdefault(key,{})
                for e,v in poly.items():
                    kk=(e[0]+dlt[0],e[1]+dlt[1],e[2]+dlt[2]); tgt[kk]=tgt.get(kk,0)+v
        cur=nxt
    out={}
    for poly in cur.values():
        for e,v in poly.items(): out[e]=out.get(e,0)+v
    return out
def Phi(n,k,H=None):
    H=H or H3(n); G=2*n+1; o={}
    for (dx,f,bd),c in H.items():
        for i in range(dx+1):
            for j in range(bd+1):
                free=G-(dx-i)-(bd-j); rest=k-1-(f+i+j)
                if rest<0: continue
                e=(dx-i,bd-j); o[e]=o.get(e,0)+c*comb(dx,i)*comb(bd,j)*comb(rest+free-1,free-1)
    return o
def line(P,A,B):
    """P dict exps->coef ; restrict to A+z*B"""
    out=[]
    for e,c in P.items():
        p=[Fr(c)]
        for i,ei in enumerate(e):
            for _ in range(ei): p=pmul(p,[Fr(A[i]),Fr(B[i])])
        out=padd(out,p)
    return out
def fails(P,trials,rng):
    nv=len(next(iter(P))); f=0; ex=None
    for _ in range(trials):
        A=[Fr(rng.randint(-30,30),rng.randint(1,6)) for _ in range(nv)]
        B=[Fr(rng.randint(1,9),rng.randint(1,9))**rng.choice((1,1,3)) for _ in range(nv)]
        p=line(P,A,B)
        if len(p)>2 and not real_rooted(p):
            f+=1; ex=ex or (A,B)
    return f,ex
def multivar(n,k,mode):
    """state vector as polynomial. mode 'gb': rho=1,u-count dropped: variables (g_c,b_c);  'gbr': (g_c,b_c,rho_c);
       'full': (g_c,b_c,rho_c,x_c) with x_c^{|X_c|}"""
    o={}
    for key,c in Pi(n,k).items():
        e=[]
        for s,a,d in key:
            e+= [int(s=='G'),int(s=='B')]
            if mode!='gb': e.append(d)
            if mode=='full': e.append(a)
        e=tuple(e); o[e]=o.get(e,0)+c
    return o
if __name__=="__main__":
    rng=random.Random(11)
    from state import Phi_words
    for n in (2,3): assert Phi(n,3)==Phi_words(n,3)
    print("== T1: Phi_n(k;rho,u) as bivariate polynomial in (rho,u), fixed k: line-restriction failures /200")
    for n in range(2,7):
        H=H3(n)
        for k in (1,2,3,4,6,10):
            P=Phi(n,k,H); f,ex=fails(P,200,rng)
            # also univariate: in u at rho=1 ; in rho at u=1 ; u at rho=0
            pu=[sum(c for (a,b),c in P.items() if b==j) for j in range(max(b for a,b in P)+1)]
            pr=[sum(c for (a,b),c in P.items() if a==j) for j in range(max(a for a,b in P)+1)]
            pu0=[sum(c for (a,b),c in P.items() if b==j and a==0) for j in range(max(b for a,b in P)+1)]
            print("  n=%d k=%2d: stab-fails %3d ; RR in u (rho=1): %s ; RR in rho (u=1): %s ; RR in u (rho=0, line C): %s"%(n,k,f,real_rooted(pu),real_rooted(pr),real_rooted(trim(pu0))),flush=True)
    print("== T2: per-level multivariate state polynomial: failures /200")
    for mode in ('gb','gbr','full'):
        for n,k in ((2,2),(3,2),(4,2),(2,3),(3,3),(4,3),(3,4)):
            P=multivar(n,k,mode); f,ex=fails(P,200,rng)
            print("  mode=%-4s n=%d k=%d nvars=%d: fails %d"%(mode,n,k,len(next(iter(P))),f),flush=True)
