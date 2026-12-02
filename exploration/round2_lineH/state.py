"""Full-level state model with r (generalises Line C's Phi) and the exact diagonal-step recurrence on it.
Level object (k levels): alpha,beta: [n]->[k], alpha_i<=beta_i; level c = (an arrangement of X_c)(Y_c ascending);
weight rho^{descents inside the arrangements} u^{#bad levels}, level bad iff X_c,Y_c nonempty and last(X_c) > min(Y_c).
Phi_n(k;rho,u) = sum of weights.  Identity (checked below on words):
   H_n(r,t,w)/(1-t)^(2n+1) = sum_{k>=1} t^(k-1) Phi_n(k; (r-t)/(1-t), (w-t)/(1-t)),
   H_n = sum over ALL chain words r^{xx-desc} t^{other desc} w^{bad gaps};  F_n(r,t)=H_n(r,t,0).   rho=0 <=> r=t: Line C.
State vector: key = tuple over levels of (state, a, d), state in 'E' (no y), 'G' (has y, good), 'B' (bad); a=|X_c|, d=des.
Step n->n+1 :  Pi_{n+1} = sum_{a<=b} Y_b ( Xlast_a + Xin_a ) Pi_n     (x_{n+1} to level a first, then y_{n+1} to level b)
   Xlast_a: append x_{n+1} at the end of X_a (no new descent): E->E, G->B, B->B
   Xin_a  : insert x_{n+1} at a non-final place of X_a (needs |X_a|>=1): weight rho*(a-d) [d->d+1] + d [d same]; state unchanged
   Y_b    : E->G, G->G, B->B
"""
from hl import *
from itertools import product
def step(P,k):
    out={}
    for key,c in P.items():
        for a in range(k):
            st,na,d=key[a]
            opts=[((('E' if st=='E' else 'B'),na+1,d),1)]
            if na>=1:
                if na-d: opts.append(((st,na+1,d+1),('rho',na-d)))
                if d: opts.append(((st,na+1,d),d))
            for new,wt in opts:
                k1=key[:a]+(new,)+key[a+1:]
                for b in range(a,k):
                    sb,nb,db=k1[b]
                    k2=k1[:b]+((('G' if sb=='E' else sb),nb,db),)+k1[b+1:]
                    kk=(k2,1) if isinstance(wt,tuple) else (k2,0)   # second slot: extra rho power
                    cc=c*(wt[1] if isinstance(wt,tuple) else wt)
                    out[kk]=out.get(kk,0)+cc
    # fold the extra rho power into nothing (d already incremented) -> just merge
    res={}
    for (k2,_),c in out.items(): res[k2]=res.get(k2,0)+c
    return res
def Pi(n,k):
    P={tuple(('E',0,0) for _ in range(k)):1}
    for _ in range(n): P=step(P,k)
    return P
def collapse(P):
    """-> dict {(rho-exp, u-exp)}"""
    o={}
    for key,c in P.items():
        e=(sum(d for s,a,d in key), sum(1 for s,a,d in key if s=='B')); o[e]=o.get(e,0)+c
    return o
def Phi_brute(n,k):
    o={}
    for al in product(range(k),repeat=n):
        for be in product(*[range(al[i],k) for i in range(n)]):
            cur={(0,0):1}
            for c in range(k):
                X=[i for i in range(n) if al[i]==c]; Y=[i for i in range(n) if be[i]==c]
                if not X: continue
                loc={}
                for arr in permutations(X):
                    d=sum(1 for x,y in zip(arr,arr[1:]) if x>y); bad=int(bool(Y) and arr[-1]>min(Y))
                    loc[(d,bad)]=loc.get((d,bad),0)+1
                nt={}
                for (e1,e2),x in cur.items():
                    for (d,bd),y in loc.items(): nt[(e1+d,e2+bd)]=nt.get((e1+d,e2+bd),0)+x*y
                cur=nt
            for e,x in cur.items(): o[e]=o.get(e,0)+x
    return o
def chain_words(n):
    N=2*n; out=[]; w=[]; used=[False]*N
    def rec():
        if len(w)==N: out.append(tuple(w)); return
        for a in range(N):
            if used[a] or (a>=n and not used[a-n]): continue
            used[a]=True; w.append(a); rec(); w.pop(); used[a]=False
    rec(); return out
def Phi_words(n,k):
    """Phi_n(k;rho,u) from words by bar counting (see docstring / report)"""
    G=2*n+1; o={}
    for w in chain_words(n):
        f=dx=bd=0
        for a,b in zip(w,w[1:]):
            if a<n and b<n:
                if a>b: dx+=1
            elif a<n and b>=n:
                if b-n<a: bd+=1
            elif a>b: f+=1          # yx or yy descent
        for i in range(dx+1):
            for j in range(bd+1):
                free=G-(dx-i)-(bd-j); rest=k-1-(f+i+j)
                if rest<0: continue
                cnt=comb(dx,i)*comb(bd,j)*comb(rest+free-1,free-1)
                e=(dx-i,bd-j); o[e]=o.get(e,0)+cnt
    return o
if __name__=="__main__":
    for n,ks in ((1,(1,2,3,4)),(2,(1,2,3,4)),(3,(1,2,3)),(4,(1,2))):
        for k in ks:
            a=collapse(Pi(n,k)); b=Phi_brute(n,k); c=Phi_words(n,k)
            assert a==b==c,(n,k,a,b,c)
    print("state recurrence == brute level objects == bar-count from chain words: n<=2 (k<=4), n=3 (k<=3), n=4 (k<=2)  OK")
    for n,k in ((4,3),(5,2),(4,4),(5,3)):
        assert collapse(Pi(n,k))==Phi_words(n,k),(n,k)
    print("held-out: state recurrence == words for (n,k)=(4,3),(5,2),(4,4),(5,3)  OK")
    # consistency with line C at rho=0 for n=2: Phi(k,u)
    for k in range(1,4):
        print("Phi_2(k=%d; rho,u) ="%k, sorted(collapse(Pi(2,k)).items()))
