# Independent brute force from Section 1 definitions. No imports from scripts/.
from itertools import permutations, product
from fractions import Fraction as Fr
from math import factorial, comb
from collections import Counter

def words(m,n):
    L=[('x',i) for i in range(1,m+1)]+[('y',j) for j in range(1,n+1)]
    k=min(m,n)
    for p in permutations(L):
        pos={l:i for i,l in enumerate(p)}
        if all(pos[('x',i)]<pos[('y',i)] for i in range(1,k+1)): yield p
def lt(a,b):  # letter order x_1<..<x_m<y_1<..<y_n
    return (a[0],a[1])<(b[0],b[1])
def badgap(a,b): return a[0]=='x' and b[0]=='y' and b[1]<a[1]
def valid(w): return not any(badgap(a,b) for a,b in zip(w,w[1:]))
def des(w): return sum(1 for a,b in zip(w,w[1:]) if lt(b,a))
def xx(w): return sum(1 for a,b in zip(w,w[1:]) if a[0]=='x' and b[0]=='x' and a[1]>b[1])
_cache={}
def W(m,n):
    if (m,n) not in _cache: _cache[(m,n)]=list(words(m,n))
    return _cache[(m,n)]
def D(m,n):
    c=Counter(des(w) for w in W(m,n) if valid(w)); return [c.get(i,0) for i in range(max(c)+1)]
def F(m,n):
    return dict(Counter((xx(w),des(w)-xx(w)) for w in W(m,n) if valid(w)))
def H(m,n):
    c=Counter()
    for w in W(m,n):
        d=des(w); b=sum(1 for a,bb in zip(w,w[1:]) if badgap(a,bb)); c[(d,m+n-1-d-b,b)]+=1
    return dict(c)
def Theta(m,n):
    c=Counter()
    for w in W(m,n):
        if not valid(w): continue
        e=list(w)+[('x',0)]
        r=sum(1 for a,b in zip(e,e[1:]) if a[0]=='x' and b[0]=='x' and a[1]>b[1])
        d=sum(1 for a,b in zip(e,e[1:]) if lt(b,a))
        c[(r,d-r)]+=1
    return dict(c)
print("D22",D(2,2),"D23",D(2,3),"D32",D(3,2),"D33",D(3,3))
assert D(2,2)==[0,4,1] and D(2,3)==[0,9,15,2] and D(3,2)==[0,1,12,2] and D(3,3)==[0,3,37,20,1]
print("valid (2,2) words:",sum(valid(w) for w in W(2,2)),"F22",F(2,2))
assert F(2,2)=={(1,0):1,(0,1):3,(1,1):1}
print("F32 plain",sorted(F(3,2).items()))
# ---- Lemma 3.1
def clean(P): return {k:v for k,v in P.items() if v}
def lem31(Hd):
    R=Counter()
    for (i,j,l),c in Hd.items():
        R[(i+1,j,l)]+=c; R[(i,j+1,l)]+=c
        if i: R[(i,j+1,l)]+=c*i          # tu d_t
        if j: R[(i+1,j,l)]+=c*j          # tu d_u
        if l: R[(i+1,j+1,l-1)]+=c*l      # tu d_w
    return clean(R)
for (m,n) in [(1,1),(1,2),(1,3),(2,2),(2,3),(2,4),(3,3),(3,4),(2,1),(3,1),(3,2),(4,2)]:
    print("L3.1",(m,n),lem31(H(m,n))==H(m,n+1), "(expected %s)"%(n>=m))
# ---- G, Q, Lemma 3.2/3.3, (Q3)
def G(Hd):
    R=Counter()
    for (i,j,l),c in Hd.items():
        for p in range(i+1):
            for q in range(j+1): R[(i-p,j-q,p+q+l)]+=c*comb(i,p)*comb(j,q)
    return clean(R)
def Q(Hd): return {(i,j,k+1):Fr(c,factorial(k+1)) for (i,j,k),c in G(Hd).items()}
def dr(P): return clean({(i,j,k-1):c*k for (i,j,k),c in P.items() if k})
def mul(P,mono,s=1): return {(i+mono[0],j+mono[1],k+mono[2]):c*s for (i,j,k),c in P.items()}
def add(*Ps):
    R=Counter()
    for P in Ps:
        for k,v in P.items(): R[k]+=v
    return clean(R)
for (m,n) in [(1,1),(2,2),(2,3),(3,3),(1,3),(3,2)]:
    g=G(H(m,n)); q=Q(H(m,n))
    lhs32=G(H(m,n+1)); rhs32=dr(add(mul(g,(0,0,2)),mul(g,(1,0,1)),mul(g,(0,1,1)),mul(g,(1,1,0))))
    q1=dr(q); q2=dr(q1)
    rhs33=mul(add(q,mul(q1,(1,0,0)),mul(q1,(0,1,0)),mul(q2,(1,1,0))),(0,0,1))
    c=Counter()
    for (i,j,k),v in q.items():
        if k==1 : c[i]+=v
    q3=[c.get(i,0) for i in range(max(c)+1)]==D(m,n)
    hom=all(i+j+k==m+n for (i,j,k) in q); top=q.get((0,0,m+n))==Fr(len(W(m,n)),factorial(m+n))
    print("L3.2",(m,n),lhs32==rhs32,"L3.3",rhs33==Q(H(m,n+1)),"(expected %s)"%(n>=m),"Q3",q3,"Q1hom",hom,"Q2top",top)
print("Q11",Q(H(1,1)))
# ---- Section 4
def E(P,c):
    R=Counter()
    for (a,b),v in P.items():
        R[(a+1,b)]+=(c-a)*v
        if a: R[(a,b)]+=a*v
    return clean(R)
def diag(P):
    c=Counter()
    for (a,b),v in P.items(): c[a+b]+=v
    return [c.get(i,0) for i in range(max(c)+1)]
for (m,n) in [(1,1),(2,1),(3,1),(2,2),(3,2),(4,2),(3,3),(4,3),(1,2),(2,3),(1,3)]:
    th=Theta(m,n)
    e41=diag(th)==[0]+D(m,n)
    e42=(th=={(a,b+1):v for (a,b),v in F(m,n).items()})
    l41=E(th,m+1)==Theta(m+1,n)
    print("Theta",(m,n),"(4.1)",e41,"| Theta==t*F:",e42,"(expected %s)"%(m==n),"| L4.1",l41,"(expected %s)"%(m>=n),"| deg_r<=m:",max(a for a,b in th)<=m)
# ---- Prop 6.1
for n in [1,2,3,4]:
    V=[w for w in W(n,n) if valid(w)]; S=set(V); ok=True
    def phi(w): return tuple((('y',n+1-i) if s=='x' else ('x',n+1-i)) for s,i in reversed(w))
    def st(w):
        xxd=xx(w); yy=sum(1 for a,b in zip(w,w[1:]) if a[0]=='y' and b[0]=='y' and a[1]>b[1]); yx=sum(1 for a,b in zip(w,w[1:]) if a[0]=='y' and b[0]=='x')
        return xxd,yy,yx
    for w in V:
        v=phi(w)
        if v not in S or phi(v)!=w or des(v)!=des(w): ok=False
        a,b,c=st(w); a2,b2,c2=st(v)
        if (a,b,c)!=(b2,a2,c2): ok=False
    print("P6.1 n=%d"%n,ok,"#valid",len(V),"F(0,1)=",sum(v for (a,b),v in F(n,n).items() if a==0),"vs n!(n+1)!/2^n=",Fr(factorial(n)*factorial(n+1),2**n))
# ---- Prop 6.2
def Phi(m,n,k):
    c=Counter()
    for al in product(range(1,k+1),repeat=m):
        for be in product(range(1,k+1),repeat=n):
            if any(al[i]>be[i] for i in range(min(m,n))): continue
            bad=sum(1 for lev in range(1,k+1) if any(al[i]==lev==be[j] for i in range(m) for j in range(n) if i>j))
            c[bad]+=1
    return [c.get(i,0) for i in range(max(c)+1)]
def smul(a,b,K):
    r=[Fr(0)]*(K+1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b):
                if i+j<=K: r[i+j]+=x*y
    return r
def check62(m,n,K,wv):
    N=m+n; wv=Fr(wv)
    Ht=[Fr(0)]*(K+1)
    for (i,j,l),c in H(m,n).items():
        if i<=K: Ht[i]+=c*wv**l
    inv=[Fr(comb(N+j,j)) for j in range(K+1)]  # 1/(1-t)^{N+1}
    lhs=smul(Ht,inv,K)
    geo=[Fr(1)]*(K+1)
    u=smul([wv,Fr(-1)]+[Fr(0)]*(K-1),geo,K)
    rhs=[Fr(0)]*(K+1)
    for k in range(1,K+2):
        ph=Phi(m,n,k); val=[Fr(0)]*(K+1); pw=[Fr(1)]+[Fr(0)]*K
        for c in ph:
            val=[x+c*y for x,y in zip(val,pw)]; pw=smul(pw,u,K)
        for i in range(K+1):
            if i+k-1<=K: rhs[i+k-1]+=val[i]
    return lhs==rhs
for (m,n,K) in [(2,2,4),(2,3,3),(3,2,3),(1,1,5),(3,3,2)]:
    print("P6.2",(m,n),"up to t^%d:"%K,[check62(m,n,K,wv) for wv in (0,1,2,-3,Fr(1,2))])
for k in range(1,5):
    a=Phi(2,3,k); b=Phi(2,2,k); print("Phi23 = k*Phi22, k=%d:"%k,a==[k*x for x in b]+[0]*(len(a)-len(b)))
print("D_nn(1):",[sum(D(n,n)) for n in range(1,5)])
