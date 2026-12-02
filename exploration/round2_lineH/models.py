"""Verify the three barred models by direct enumeration of barred objects (not via binomials)."""
from hl import *
from itertools import combinations_with_replacement, product
def check_x_model(n,K):
    """p_n(k,t) = # (valid word, multiset of k bars in gaps-after-x, >=1 bar after each x followed by a smaller x) t^{other}"""
    m=n; P=Frt(n); pol=level_poly(P,0,n)
    for k in range(K+1):
        cnt={}
        for w in valid_words(n):
            assert w[-1]>=m          # last letter is a y
            xpos=[i for i,a in enumerate(w) if a<m]
            forced=[i for i in xpos if w[i+1]<m and w[i+1]<w[i]]
            xx,yx,yy=stats(w,m)
            for bars in combinations_with_replacement(xpos,k):
                if all(f in bars for f in forced): cnt[yx+yy]=cnt.get(yx+yy,0)+1
        for j in range(2*n):
            assert cnt.get(j,0)==sum(c*k**e for (e,o),c in pol.items() if o==j),(n,k,j)
    return True
def comp_objects(n,L):
    """mirror model: L compartments; alpha,beta maps; yields (alpha,beta) with alpha_i<=beta_i"""
    for al in product(range(L),repeat=n):
        for be in product(*[range(al[i],L) for i in range(n)]):
            yield al,be
def check_y_model(n,lmax):
    """P_n(l,r) := [t^l] F_n(r,t)/(1-t)^(n+1)  (bars after any y and at the very start: free compartments)  ==  sum over (alpha,beta: letters -> {0..l}, alpha_i<=beta_i,
       every compartment with an x contains a y, compartment = (arrangement of its x's)(its y's ascending),
       last x of the arrangement <= min y of compartment)   r^{descents of the arrangements}"""
    P=Frt(n); pol=level_poly(P,1,n+1)     # dict {(e, i)}: l^e r^i
    for l in range(lmax+1):
        L=l+1; cnt={}
        for al,be in comp_objects(n,L):
            polys=[{0:1}]
            ok=True; tot={0:1}
            for c in range(L):
                X=[i for i in range(n) if al[i]==c]; Y=[i for i in range(n) if be[i]==c]
                if not X: continue
                if not Y: ok=False;break
                my=min(Y); loc={}
                for arr in permutations(X):
                    if arr[-1]<=my:
                        d=sum(1 for a,b in zip(arr,arr[1:]) if a>b); loc[d]=loc.get(d,0)+1
                if not loc: ok=False;break
                nt={}
                for a,x in tot.items():
                    for b,y in loc.items(): nt[a+b]=nt.get(a+b,0)+x*y
                tot=nt
            if ok:
                for a,x in tot.items(): cnt[a]=cnt.get(a,0)+x
        for i in range(n):
            assert cnt.get(i,0)==sum(c*l**e for (e,o),c in pol.items() if o==i),(n,l,i,cnt)
    return True
def check_2sided(n,K,Lm):
    """q_n(k,l) = [r^k t^l] F/((1-r)^n (1-t)^n) = # valid words with k r-bars in gaps after x's, l t-bars in the n gaps
       after y's (incl. the end), forced at descents. Direct enumeration."""
    m=n; P=Frt(n)
    def q(k,l): return sum(c*binom(k-i+n-1,n-1)*binom(l-j+n-1,n-1) for (i,j),c in P.items())
    for k in range(K+1):
        for l in range(Lm+1):
            cnt=0
            for w in valid_words(n):
                xpos=[i for i,a in enumerate(w) if a<m]; ypos=[i for i,a in enumerate(w) if a>=m]
                fx=[i for i in xpos if w[i+1]<w[i]]           # x followed by smaller letter => smaller x
                fy=[i for i in ypos if i+1<len(w) and w[i+1]<w[i]]
                cx=sum(1 for b in combinations_with_replacement(xpos,k) if all(f in b for f in fx))
                cy=sum(1 for b in combinations_with_replacement(ypos,l) if all(f in b for f in fy))
                cnt+=cx*cy
            assert cnt==q(k,l),(n,k,l)
    return True
if __name__=="__main__":
    import gen
    for n in range(1,6): assert Frt(n)=={k:v for k,v in gen.F(n,n).items()}, n
    print("own brute F_n(r,t) == lineJ DP for n<=5")
    print("x-level model n=2,3 k<=3:",check_x_model(2,3),check_x_model(3,3))
    print("y-level (mirror compartment) model n=2 (l<=4), n=3 (l<=3), n=4 (l<=2):",check_y_model(2,4),check_y_model(3,3),check_y_model(4,2))
    print("two-sided model n=2,3, k,l<=2:",check_2sided(2,2,2),check_2sided(3,2,2))
