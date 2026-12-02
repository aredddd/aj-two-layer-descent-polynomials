"""Diagonal step in the mirror (y-level / compartment) model.
Object with L compartments on letters x_1..x_n,y_1..y_n: maps alpha,beta -> {0..L-1}, alpha_i<=beta_i, each compartment
c = (arrangement of X_c)(Y_c ascending), X_c nonempty => Y_c nonempty and last(X_c) <= min(Y_c).
Multivariate weight: prod_c u_c^{|X_c|} r_c^{des(X_c)} v_c^{|Y_c|}.
Naive claim (REFUTED below: it undercounts, the pair cannot be removed inside the valid class):  Pi_{n+1} = T Pi_n,
  T = sum_c u_c v_c ev_{v_c=0}  +  sum_{alpha<=beta} v_beta u_alpha ( r_alpha u_alpha d/du_alpha + r_alpha(1-r_alpha) d/dr_alpha )
"""
from hl import *
from itertools import product
import gen, random
def arr_poly(X,my):
    loc={}
    for arr in permutations(X):
        if arr[-1]<=my:
            d=sum(1 for a,b in zip(arr,arr[1:]) if a>b); loc[d]=loc.get(d,0)+1
    return loc
def Pi(n,L):
    """dict {(u_0..u_{L-1}, r_0.., v_0..)} -> count ; brute force"""
    out={}
    for al in product(range(L),repeat=n):
        for be in product(*[range(al[i],L) for i in range(n)]):
            cur={(0,)*L:1}; ok=True
            for c in range(L):
                X=[i for i in range(n) if al[i]==c]
                if not X: continue
                Y=[i for i in range(n) if be[i]==c]
                if not Y: ok=False;break
                loc=arr_poly(X,min(Y))
                if not loc: ok=False;break
                nt={}
                for e,x in cur.items():
                    for d,y in loc.items():
                        e2=e[:c]+(d,)+e[c+1:]; nt[e2]=nt.get(e2,0)+x*y
                cur=nt
            if not ok: continue
            u=tuple(al.count(c) for c in range(L)); v=tuple(be.count(c) for c in range(L))
            for e,x in cur.items():
                k=u+e+v; out[k]=out.get(k,0)+x
    return out
def T(P,L):
    out={}
    def add(k,c):
        if c: out[k]=out.get(k,0)+c
    for k,c in P.items():
        u=list(k[:L]); r=list(k[L:2*L]); v=list(k[2*L:])
        for cc in range(L):
            if v[cc]==0:
                assert u[cc]==0
                u2=u[:]; v2=v[:]; u2[cc]=1; v2[cc]=1; add(tuple(u2+r+v2),c)
        for al in range(L):
            a=u[al]; d=r[al]
            if a==0: continue
            for be in range(al,L):
                u2=u[:]; v2=v[:]; u2[al]+=1; v2[be]+=1
                r2=r[:]; r2[al]=d+1; add(tuple(u2+r2+v2),c*(a-d))
                add(tuple(u2+r+v2),c*d)
    return out
def collapse(P,L):
    """total r-degree only"""
    o={}
    for k,c in P.items():
        d=sum(k[L:2*L]); o[d]=o.get(d,0)+c
    return o
def PnL(n,L):
    """[t^(L-1)] F_n/(1-t)^(n+1) as dict {r-exp: coeff}, from lineJ's DP data"""
    o={}
    for (i,j),c in gen.F(n,n).items():
        b=comb(L-1-j+n,n) if L-1-j>=0 else 0
        if b: o[i]=o.get(i,0)+c*b
    return o
if __name__=="__main__":
    # 1. brute Pi collapses to P_n(L,r)
    for n,Ls in ((1,(1,2,3,4)),(2,(1,2,3,4)),(3,(1,2,3)),(4,(1,2,3)),(5,(1,2))):
        for L in Ls: assert collapse(Pi(n,L),L)==PnL(n,L),(n,L)
    print("Pi_n^(L) collapses to [t^(L-1)]F_n/(1-t)^(n+1): n<=4 (L<=3), n=5 (L<=2)  OK")
    # 2. REFUTED: the naive pair-insertion recurrence Pi_{n+1} = T Pi_n (y_{n+1} "free", x_{n+1} non-final in an earlier
    #    compartment).  It fails already at n=1, L=2: the child x1 x2 y2 | y1 has parent x1 | y1 (bar after an x: not an
    #    object), and from n=2 on y_{n+1} can repair a bad gap (x3 x1 x2 y3 y1 y2 -> x1 x2 y1 y2 invalid).
    for n,Ls in ((1,(1,2,3)),(2,(1,2,3)),(3,(1,2,3))):
        for L in Ls:
            a=T(Pi(n,L),L); b=Pi(n+1,L)
            print("  n=%d L=%d: T Pi_n == Pi_{n+1}? %s   (totals %d vs %d)"%(n,L,a==b,sum(a.values()),sum(b.values())))
