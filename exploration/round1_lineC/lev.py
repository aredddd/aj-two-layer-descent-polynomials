"""Level model. badcount(m,n,k) -> list c[j] = #{(alpha:[m]->[k], beta:[n]->[k]) : alpha_i<=beta_i (i<=min), exactly j bad levels}
bad level c: exists i>j with alpha_i=c=beta_j.  DP over labels increasing, state in {0,1,2}^k (0 no beta yet,1 beta-hit,2 bad)."""
from fractions import Fraction as F
from functools import lru_cache
def badcount(m,n,k):
    cur={tuple([0]*k):1}
    L=max(m,n)
    for i in range(L):
        nxt={}
        hasx=i<m; hasy=i<n
        for st,c in cur.items():
            # choose alpha (or none), beta (or none)
            als=range(k) if hasx else [None]
            for a in als:
                st1=st
                if a is not None and st[a]>=1:
                    st1=st[:a]+(2,)+st[a+1:]
                if hasy:
                    for b in range(a if a is not None else 0,k):
                        st2=st1 if st1[b]>=1 else st1[:b]+(1,)+st1[b+1:]
                        nxt[st2]=nxt.get(st2,0)+c
                else:
                    nxt[st1]=nxt.get(st1,0)+c
        cur=nxt
    res=[0]*(k+1)
    for st,c in cur.items(): res[st.count(2)]+=c
    return res
def pmul(a,b):
    r=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): r[i+j]+=x*y
    return r
def D_from_levels(m,n):
    """D(t) = (1-t)^{N+1} sum_q t^q sum_j c_j(q+1) (-t/(1-t))^j ; truncated to degree N"""
    N=m+n
    # sum_j (-t)^j (1-t)^{N+1-j} sum_q t^q c_j(q+1); need j<=N+1 ... terms with j>N+1 have negative powers -> series; handle as series trunc
    T=N+2
    tot=[F(0)]*T
    for q in range(T):
        c=badcount(m,n,q+1)
        for j,cj in enumerate(c):
            if cj==0 or q+j>=T: continue
            # t^q (-t)^j (1-t)^{N+1-j}
            e=N+1-j
            # series of (1-t)^e
            ser=[F(0)]*T; ser[0]=F(1)
            # binomial series
            coef=F(1)
            for r in range(1,T):
                coef=coef*(e-r+1)/r*(-1); ser[r]=coef
            for r in range(T-q-j):
                tot[q+j+r]+=cj*(-1)**j*ser[r]
    return tot
if __name__=="__main__":
    from aj import D_poly
    for (m,n) in [(1,1),(2,2),(2,3),(3,2),(3,3),(1,3),(3,1),(4,2),(2,4)]:
        print((m,n),D_poly((m,n)),[int(x) for x in D_from_levels(m,n)])
