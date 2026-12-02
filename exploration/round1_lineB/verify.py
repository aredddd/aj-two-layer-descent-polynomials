"""Task 3: check the exact insertion schemes (facts 2,3,4,5) against direct enumeration."""
import itertools
from collections import Counter, defaultdict
from fractions import Fraction as F
from pl import padd,pmul,pder,trim
def words(m,n,maxbad=0):
    """all chain words with <=maxbad bad gaps, as tuples of codes (x_i -> i, y_j -> m+j); dict word->bad"""
    N=m+n;k=min(m,n);out={};w=[];used=[False]*N
    def rec(bad):
        if len(w)==N: out[tuple(w)]=bad;return
        last=w[-1] if w else None
        for c in range(N):
            if used[c] or (c>=m and c-m<k and not used[c-m]): continue
            b=bad
            if last is not None and last<m<=c and c-m<last:
                b+=1
                if b>maxbad: continue
            used[c]=True;w.append(c);rec(b);w.pop();used[c]=False
    rec(0);return out
def des(w): return sum(1 for a,b in zip(w,w[1:]) if a>b)
def poly(ws):
    c=Counter(des(w) for w in ws); return [c.get(i,0) for i in range(max(c)+1)] if c else [0]
def recode(w,m,n,m2,n2):
    """re-encode word of shape (m,n) into codes of shape (m2,n2) (m2>=m)"""
    return tuple(c if c<m else c-m+m2 for c in w)
def fact3(m,n):
    V=words(m,n); new=Counter()
    for w in V:
        w2=recode(w,m,n,m+1,n); X=m
        for p in range(len(w2)+1):
            if p<len(w2) and w2[p]>=m+1: continue
            new[w2[:p]+(X,)+w2[p:]]+=1
    T=words(m+1,n)
    return new==Counter(T.keys())
def fact3_operator(m,n):
    """F^y_{m+1}=E_m F^y_m ; F^x_{m+1}=(E_m+1)F^x_m + t F^y_m on bivariate (r,t) dicts"""
    def Fxy(m,n):
        fx=Counter();fy=Counter()
        for w in words(m,n):
            rd=sum(1 for a,b in zip(w,w[1:]) if a>b and a<m); od=des(w)-rd
            (fx if w[-1]<m else fy)[(rd,od)]+=1
        return fx,fy
    def E(f,m):
        g=Counter()
        for (a,b),c in f.items():
            g[(a+1,b)]+=m*c        # m r f
            if a: g[(a,b)]+=a*c; g[(a+1,b)]-=a*c   # r(1-r) d/dr
        return +g
    fx,fy=Fxy(m,n); gx,gy=Fxy(m+1,n)
    py=E(fy,m); px=E(fx,m)+fx
    for (a,b),c in fy.items(): px[(a,b+1)]+=c
    return +py==+gy and +px==+gx
def fact4(m,n):
    """H_j^+ = (1+(N-j)t)H_j + t(1-t)H_j' + (j+1) t H_{j+1},  (m,n)->(m,n+1), n>=m"""
    def Hs(m,n):
        W=words(m,n,99); J=max(W.values())
        return [poly([w for w,b in W.items() if b==j]) for j in range(J+1)]
    H=Hs(m,n); Hp=Hs(m,n+1); N=m+n; ok=True
    for j in range(max(len(H),len(Hp))):
        h=H[j] if j<len(H) else [0]; h1=H[j+1] if j+1<len(H) else [0]
        rhs=padd(padd(pmul([1,N-j],h),pmul([0,1,-1],pder(h))),pmul([0,j+1],h1))
        ok&=(trim(rhs)==trim(Hp[j] if j<len(Hp) else [0]))
    return ok
def fact2(m,n):
    """permutation of x's, then insert y_n..y_1: y_t right of x_t (t<=m), never immediately after x_s with s>t (labels 1-based)"""
    cur=set(itertools.permutations(range(m)))
    for t in range(n-1,-1,-1):          # 0-based label t, code m+t
        nxt=set()
        for w in cur:
            lo=w.index(t)+1 if t<m else 0
            for p in range(lo,len(w)+1):
                if p>0 and w[p-1]<m and w[p-1]>t: continue
                nxt.add(w[:p]+(m+t,)+w[p:])
        cur=nxt
    return cur==set(words(m,n).keys())
def fact5(n):
    """(n,n)->(n+1,n+1) via cases A,B,C,D"""
    W=words(n,n,1); m2=n+1; X=n; Y=2*n+1     # codes in shape (n+1,n+1): x_{n+1}=n, y_{n+1}=2n+1
    new=Counter(); cases=Counter()
    # A: valid (n+1,n) words; y_{n+1} anywhere to the right of x_{n+1}
    for w in words(n+1,n):
        w2=recode(w,n+1,n,n+1,n+1); px=w2.index(X)
        for p in range(px+1,len(w2)+1): new[w2[:p]+(Y,)+w2[p:]]+=1; cases['A']+=1
    for w,b in W.items():
        w2=recode(w,n,n,n+1,n+1)
        gaps=[i for i in range(len(w2)-1) if w2[i]<m2<=w2[i+1] and w2[i+1]-m2<w2[i]]   # bad gap between i and i+1
        if b==0:
            for p in range(len(w2)):       # B: adjacent pair x_{n+1} y_{n+1} immediately before any y
                if w2[p]>=m2: new[w2[:p]+(X,Y)+w2[p:]]+=1; cases['B']+=1
        else:
            g=gaps[0]
            new[w2[:g+1]+(X,Y)+w2[g+1:]]+=1; cases['C']+=1       # C: pair into the bad gap
            for p in range(0,g+1):                # D: x_{n+1} left of the bad gap, not immediately before a y; y_{n+1} into the gap
                if w2[p]>=m2: continue
                v=w2[:p]+(X,)+w2[p:g+1]+(Y,)+w2[g+1:]
                new[v]+=1; cases['D']+=1
    T=words(n+1,n+1)
    return new==Counter(T.keys()), dict(cases), len(T)
if __name__=="__main__":
    print('fact2',[(m,n,fact2(m,n)) for m in range(1,5) for n in range(1,5)])
    print('fact3 words',[(m,n,fact3(m,n)) for n in range(1,5) for m in range(n,6) if m+n<=9])
    print('fact3 operator',[(m,n,fact3_operator(m,n)) for n in range(1,5) for m in range(n,6) if m+n<=9])
    print('fact3 words fails for m<n (expected):',[(m,n,fact3(m,n)) for (m,n) in [(1,2),(2,3),(2,4)]])
    print('fact4',[(m,n,fact4(m,n)) for m in range(1,5) for n in range(m,6) if m+n<=8])
    print('fact4 for n<m (expected False):',[(m,n,fact4(m,n)) for (m,n) in [(2,1),(3,2)]])
    for n in range(1,5): print('fact5',n,fact5(n))
