"""Bivariate analogue: H4(s,t,u,w): s=descents landing on x, t=descents landing on y, u=good ascents, w=bad gaps.
Q4(s,t,b,r) = sum_k [rho^k]H4(s+rho,t+rho,b+rho,rho) * r^{k+1}/(k+1)!.  Test r-rootedness and 4-variable stability.
Also the 5-variable split version H5(s,ux,t,uy,w) with virtual start, Q5 = L_r[H5(s+r,ux+r,t+r,uy+r,r)]."""
from cand import *
from math import comb,factorial
import sys,itertools
def shiftL(P):
    """P in vars (v_1..v_{k}, w) homogeneous: substitute v_i -> v_i+r, w -> r ; then r^k -> r^{k+1}/(k+1)!"""
    nv=len(next(iter(P)))
    out={}
    for e,c in P.items():
        # expand prod (v_i+r)^{e_i} * r^{e_last}
        terms={(): F(c)}
        cur={tuple():(F(c),e[-1])}
        lst=[((),F(c),e[-1])]
        for i in range(nv-1):
            new=[]
            for pre,co,rk in lst:
                for a in range(e[i]+1):
                    new.append((pre+(e[i]-a,),co*comb(e[i],a),rk+a))
            lst=new
        for pre,co,rk in lst:
            k=pre+(rk+1,); out[k]=out.get(k,0)+co/factorial(rk+1)
    return {k:v for k,v in out.items() if v}
# 5-variable map incl. virtual start handled separately
def H5(m,n):
    """vars (s,ux,t,uy,w); virtual start: first letter x -> ux, y -> uy.  Need first letter: recompute by DP on types"""
    fx=(1<<m)-1; fy=(1<<n)-1
    from functools import lru_cache
    @lru_cache(None)
    def rec(ux,uy,lay,lab):
        if ux==fx and uy==fy: return {(0,)*5:1}
        res={}
        def add(tp,sub):
            for e,c in sub.items():
                e=e[:tp]+(e[tp]+1,)+e[tp+1:]; res[e]=res.get(e,0)+c
        for i in range(m):
            if not ux>>i&1:
                tp=1 if lay<0 else (0 if lay==1 else (1 if i>lab else 0))
                add(tp,rec(ux|1<<i,uy,0,i))
        for j in range(n):
            if not uy>>j&1 and (j>=m or ux>>j&1):
                tp=3 if lay<0 else ((3 if j>=lab else 4) if lay==0 else (3 if j>lab else 2))
                add(tp,rec(ux,uy|1<<j,1,j))
        return res
    return rec(0,0,-1,-1)
def test(P,rng,TR,label):
    nv=len(next(iter(P)))
    f1=None
    for i in range(TR):
        x=[rq(rng,-6,6) for _ in range(nv-1)]+[F(0)]
        if not rr_line(P,x,[F(0)]*(nv-1)+[F(1)]): f1=x; break
    f2=None
    for i in range(TR):
        x=[rq(rng,-5,5) for _ in range(nv)]
        e=[F(1,rng.choice([1,2,3,50,1000]))*rq(rng,0,5)+F(1,997) for v in range(nv)]
        if not rr_line(P,x,e): f2=(x,e); break
    fs=lambda v:"("+",".join(str(z) for z in v)+")"
    print("  %s: r-rooted %s | stable %s"%(label,"no failure" if f1 is None else "FAIL at "+fs(f1),"no failure" if f2 is None else "FAIL x=%s e=%s"%(fs(f2[0]),fs(f2[1])))); sys.stdout.flush()
if __name__=="__main__":
    rng=random.Random(5); TR=200
    for (m,n) in [(2,2),(2,3),(3,2),(3,3),(3,4),(4,3),(4,4),(2,5),(3,5)]:
        print((m,n))
        h4=base(m,n,'A',True)
        test(h4,rng,TR,"H4(s,t,u,w) itself")
        test(shiftL(h4),rng,TR,"Q4(s,t,b,r)")
        h5=H5(m,n)
        # sanity: collapse to H4 * (u) 
        test(shiftL(h5),rng,TR,"Q5(s,ux,t,uy,r) [virtual start]")
        # 4-var: s,t des; ux,uy merged -> same as Q4 with extra factor; skip
