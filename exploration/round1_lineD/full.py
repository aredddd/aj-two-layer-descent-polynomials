"""FULL(m,n): dict {(xxa,xxd,yx,xy,yya,yyd,first,last): count}; first/last in {0:x,1:y}."""
from core2 import *
import pickle, os
def FULL(m,n):
    cur={}
    for i in range(m): cur[(1<<i,0,0,i,0)]={(0,0,0,0,0,0):1}
    for j in range(m,n): cur[(0,1<<j,1,j,1)]={(0,0,0,0,0,0):1}
    for step in range(m+n-1):
        nxt={}
        for (ux,uy,lay,lab,first),poly in cur.items():
            for i in range(m):
                if not ux>>i&1:
                    idx=2 if lay==1 else (1 if i<lab else 0)
                    tgt=nxt.setdefault((ux|1<<i,uy,0,i,first),{})
                    for e,c in poly.items():
                        k=e[:idx]+(e[idx]+1,)+e[idx+1:]; tgt[k]=tgt.get(k,0)+c
            for j in range(n):
                if not uy>>j&1 and (j>=m or ux>>j&1):
                    if lay==0 and j<lab: continue
                    idx=3 if lay==0 else (5 if j<lab else 4)
                    tgt=nxt.setdefault((ux,uy|1<<j,1,j,first),{})
                    for e,c in poly.items():
                        k=e[:idx]+(e[idx]+1,)+e[idx+1:]; tgt[k]=tgt.get(k,0)+c
        cur=nxt
    tot={}
    for (ux,uy,lay,lab,first),poly in cur.items():
        for e,c in poly.items():
            k=e+(first,lay); tot[k]=tot.get(k,0)+c
    return tot
_c={}
def full(m,n):
    if (m,n) not in _c: _c[(m,n)]=FULL(m,n)
    return _c[(m,n)]
def build(m,n,wt):
    """wt(e) -> exponent tuple (or None to skip) ; e=(xxa,xxd,yx,xy,yya,yyd,first,last)"""
    P={}
    for e,c in full(m,n).items():
        k=wt(e)
        if k is None: continue
        P[k]=P.get(k,0)+c
    return P
if __name__=="__main__":
    f=build(4,4,lambda e:(e[1]+e[2],e[5]))
    assert f==biv2.F2(4,4); print("ok")
