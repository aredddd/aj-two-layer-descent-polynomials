"""Full verification of the level formulas for all shapes m,n<=MAX.
(A)  D_{m,n}(t) = (1-t)^{N+1} sum_k t^{k-1} sum_j b_{m,n,j}(k) (-t/(1-t))^j          [vs aj.D_poly]
(A') H_{m,n}(t,w) = sum_j (w-t)^j (1-t)^{N+1-j} sum_k b_{m,n,j}(k) t^{k-1}           [vs hw.H_poly]
(B)  n>=m: b_{m,n,j}(k) = k^{n-m} b_{m,m,j}(k)
(C)  m>n: Phi_{m,n}(k,u) = sum_{g,j} c_n(k;g,j) u^j sum_i C(g,i)(1-u)^i u^{g-i}(k-i)^{m-n}
"""
import sys, pickle, os
from fractions import Fraction as F
from math import comb
from aj import D_poly
from hw import H_poly
def joint(m,n,k):
    """dict (g,j)->count: g = # beta-hit good levels, j = # bad levels"""
    cur={tuple([0]*k):1}
    for i in range(max(m,n)):
        nxt={}
        hasx=i<m; hasy=i<n
        for st,c in cur.items():
            for a in (range(k) if hasx else [None]):
                st1=st
                if a is not None and st[a]>=1: st1=st[:a]+(2,)+st[a+1:]
                if hasy:
                    for b in range(a if a is not None else 0,k):
                        st2=st1 if st1[b]>=1 else st1[:b]+(1,)+st1[b+1:]
                        nxt[st2]=nxt.get(st2,0)+c
                else: nxt[st1]=nxt.get(st1,0)+c
        cur=nxt
    res={}
    for st,c in cur.items():
        key=(st.count(1),st.count(2)); res[key]=res.get(key,0)+c
    return res
cache={}
def J(m,n,k):
    if (m,n,k) not in cache: cache[(m,n,k)]=joint(m,n,k)
    return cache[(m,n,k)]
def bvec(m,n,k):
    r=[0]*(k+1)
    for (g,j),c in J(m,n,k).items(): r[j]+=c
    return r
def binser(e,T):
    ser=[F(1)]; 
    for r in range(1,T): ser.append(ser[-1]*(e-r+1)/r*(-1))
    return ser  # (1-t)^e
def D_levels(m,n):
    N=m+n; T=N+2; tot=[F(0)]*T
    for q in range(T):
        for j,cj in enumerate(bvec(m,n,q+1)):
            if cj==0 or q+j>=T: continue
            ser=binser(N+1-j,T)
            for r in range(T-q-j): tot[q+j+r]+=cj*(-1)**j*ser[r]
    return [int(x) for x in tot]
def H_levels(m,n):
    """dict (i,l)-> coeff of t^i w^l, truncated to t-degree<T"""
    N=m+n; T=N+2; res={}
    for q in range(T):
        for j,cj in enumerate(bvec(m,n,q+1)):
            if cj==0: continue
            ser=binser(N+1-j,T)
            # (w-t)^j = sum_l C(j,l) w^l (-t)^{j-l}
            for l in range(j+1):
                base=q+j-l
                for r in range(T-base):
                    key=(base+r,l); res[key]=res.get(key,0)+cj*comb(j,l)*(-1)**(j-l)*ser[r]
    return {k:int(v) for k,v in res.items() if v!=0}
if __name__=="__main__":
    MAX=int(sys.argv[1])
    allok=True
    for m in range(1,MAX+1):
        for n in range(1,MAX+1):
            N=m+n
            d=D_poly((m,n)); dl=D_levels(m,n)
            okA=dl[:len(d)]==d and not any(dl[len(d):])
            okH=H_levels(m,n)=={k:v for k,v in H_poly((m,n)).items() if v} if N<=9 else None
            if n>=m:
                okB=all(bvec(m,n,k)[j]==k**(n-m)*(bvec(m,m,k)[j] if j<=k else 0) for k in range(1,N+3) for j in range(k+1))
                okC=None
            else:
                okB=None; okC=True
                for k in range(1,N+3):
                    direct=bvec(m,n,k)
                    # compare as polynomials in u: coefficients
                    pred=[F(0)]*(2*k+2)
                    for (g,j),c in J(n,n,k).items():
                        for i in range(g+1):
                            # c * C(g,i) (1-u)^i u^{j+g-i} (k-i)^{m-n}
                            w=c*comb(g,i)*(k-i)**(m-n)
                            for l in range(i+1): pred[j+g-i+l]+=w*comb(i,l)*(-1)**l
                    pred=[int(x) for x in pred]
                    if pred[:k+1]!=direct or any(pred[k+1:]): okC=False
            print((m,n),"A:",okA,"A':",okH,"B:",okB,"C:",okC,flush=True)
            allok=allok and okA and okH is not False and okB is not False and okC is not False
    print("ALL OK" if allok else "FAILURE")
    pickle.dump(cache,open("joint_cache.pkl","wb"))
