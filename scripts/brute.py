"""Referee: independent brute force from the definition.
Letters: x_i -> i (0..m-1), y_j -> m+j (0..n-1). Layer-first order = numeric order.
chain word: y_j after x_j for j<min(m,n). bad gap: adjacent x_s y_t with t<s.
For every chain word record (xxd,yxd,yyd,xxa,xyg,yya,bad,last_is_y)."""
from collections import Counter
from math import comb, factorial
from fractions import Fraction as Fr
import sys
def chain_words(m,n):
    N=m+n;k=min(m,n);w=[];used=[False]*N
    def rec():
        if len(w)==N:
            yield tuple(w);return
        for c in range(N):
            if used[c]: continue
            if c>=m and c-m<k and not used[c-m]: continue
            used[c]=True;w.append(c)
            yield from rec()
            w.pop();used[c]=False
    yield from rec()
def stat(w,m):
    xxd=yxd=yyd=xxa=xyg=yya=bad=0
    for a,b in zip(w,w[1:]):
        ax=a<m;bx=b<m
        if ax and bx:
            if a>b: xxd+=1
            else: xxa+=1
        elif ax and not bx:
            if b-m<a: bad+=1
            else: xyg+=1
        elif (not ax) and bx: yxd+=1
        else:
            if a>b: yyd+=1
            else: yya+=1
    return (xxd,yxd,yyd,xxa,xyg,yya,bad,int(w[-1]>=m))
_c={}
def data(m,n):
    if (m,n) not in _c: _c[(m,n)]=Counter(stat(w,m) for w in chain_words(m,n))
    return _c[(m,n)]
def D(m,n):
    c=Counter()
    for (xxd,yxd,yyd,xxa,xyg,yya,bad,l),v in data(m,n).items():
        if bad==0: c[xxd+yxd+yyd]+=v
    return [c.get(i,0) for i in range(max(c)+1)]
def H(m,n):
    """dict (i,j,l): t^des u^goodasc w^bad over all chain words"""
    c=Counter()
    for (xxd,yxd,yyd,xxa,xyg,yya,bad,l),v in data(m,n).items(): c[(xxd+yxd+yyd,xxa+xyg+yya,bad)]+=v
    return dict(c)
def Frt(m,n):
    """valid words: r^xxdes t^(other des)"""
    c=Counter()
    for (xxd,yxd,yyd,xxa,xyg,yya,bad,l),v in data(m,n).items():
        if bad==0: c[(xxd,yxd+yyd)]+=v
    return dict(c)
def Theta(m,n):
    """valid words with virtual final letter x_0: r^(xxd+[last x]) t^(yxd+yyd+[last y])"""
    c=Counter()
    for (xxd,yxd,yyd,xxa,xyg,yya,bad,l),v in data(m,n).items():
        if bad==0: c[(xxd+1-l,yxd+yyd+l)]+=v
    return dict(c)
# --- polynomial dict helpers
def clean(P): return {k:v for k,v in P.items() if v}
def add(P,Q,c=1):
    R=dict(P)
    for k,v in Q.items(): R[k]=R.get(k,0)+c*v
    return clean(R)
def mulmono(P,mono,c=1): return {tuple(x+y for x,y in zip(k,mono)):v*c for k,v in P.items()}
def diff(P,i): return clean({k[:i]+(k[i]-1,)+k[i+1:]:v*k[i] for k,v in P.items() if k[i]})
def lemma1(Hd):
    """(t+u)H + t u (d_t+d_u+d_w) H"""
    S=add(add(diff(Hd,0),diff(Hd,1)),diff(Hd,2))
    return add(add(mulmono(Hd,(1,0,0)),mulmono(Hd,(0,1,0))),mulmono(S,(1,1,0)))
def Gpoly(Hd):
    """G(a,b,r)=H(a+r,b+r,r)"""
    out={}
    for (i,j,l),c in Hd.items():
        for p in range(i+1):
            for q in range(j+1):
                k=(i-p,j-q,p+q+l); out[k]=out.get(k,0)+c*comb(i,p)*comb(j,q)
    return clean(out)
def Qpoly(Hd): return {(i,j,k+1):Fr(c,factorial(k+1)) for (i,j,k),c in Gpoly(Hd).items()}
def Qop(Q):
    """r(1+a d_r)(1+b d_r)Q"""
    d1=diff(Q,2); d2=diff(d1,2)
    R=add(add(add(Q,mulmono(d1,(1,0,0))),mulmono(d1,(0,1,0))),mulmono(d2,(1,1,0)))
    return clean(mulmono(R,(0,0,1)))
def E(P,c):
    """c r + r(1-r) d_r on dict (a,b)"""
    R={}
    for (a,b),v in P.items():
        R[(a+1,b)]=R.get((a+1,b),0)+(c-a)*v
        if a: R[(a,b)]=R.get((a,b),0)+a*v
    return clean(R)
def diag(P):
    c=Counter()
    for (a,b),v in P.items(): c[a+b]+=v
    return [c.get(i,0) for i in range(max(c)+1)]
if __name__=="__main__":
    NMAX=int(sys.argv[1]) if len(sys.argv)>1 else 9
    print("sanity:",D(2,2),D(2,3),D(3,3),D(3,2))
    assert D(2,2)==[0,4,1] and D(2,3)==[0,9,15,2] and D(3,3)==[0,3,37,20,1] and D(3,2)==[0,1,12,2]
    print("F_{2,2}(r,t) =",Frt(2,2))
    shapes=[(m,n) for m in range(1,NMAX) for n in range(1,NMAX) if m+n<=NMAX]
    # homogeneity
    for (m,n) in shapes: assert all(i+j+l==m+n-1 for (i,j,l) in H(m,n))
    print("== (A) Lemma 1: H_{m,n+1} = (t+u)H + tu(dt+du+dw)H")
    ok=[];fail=[]
    for (m,n) in shapes:
        if m+n+1>NMAX: continue
        (ok if lemma1(H(m,n))==H(m,n+1) else fail).append((m,n))
    print(" holds for",ok); print(" FAILS for",fail)
    print(" all n>=m hold:",all(n>=m for (m,n) in ok) and all(n<m for (m,n) in fail))
    print("== (A) G+ = d_r[(r+a)(r+b)G] and Q+ = r(1+a d_r)(1+b d_r)Q, D=[r^1]Q(t,1,r)")
    for (m,n) in shapes:
        Hd=H(m,n); G=Gpoly(Hd); Q=Qpoly(Hd)
        # D = coefficient of r^1 in Q(t,1,r)
        c=Counter()
        for (i,j,k),v in Q.items():
            if k==1: c[i]+=v
        assert [c.get(i,0) for i in range(max(c)+1)]==D(m,n),(m,n)
        assert all(v>0 for v in Q.values())
        if m+n+1<=NMAX and n>=m:
            G2=Gpoly(H(m,n+1))
            prod=add(add(mulmono(G,(0,0,2)),add(mulmono(G,(1,0,1)),mulmono(G,(0,1,1)))),mulmono(G,(1,1,0)))
            assert diff(prod,2)==G2,(m,n)
            assert Qop(Q)==Qpoly(H(m,n+1)),(m,n)
    print(" all ok (n>=m, m+n+1<=%d); D=[r]Q(t,1,r) ok and Q coefficients >0 for all shapes"%NMAX)
    print("== (B) W_n=F_{n,n}, W_{m+1}=E_{m+1}W_m, D_{m,n}=W_m(t,t)")
    for n in range(1,NMAX):
        if 2*n>NMAX: break
        W=Frt(n,n)
        assert all(l==1 for *_,bad,l in [k for k in data(n,n) if k[6]==0]), "some valid (n,n) word ends in x"
        for m in range(n,NMAX-n+1):
            if m>n: W=E(W,m)
            degr=max(a for a,b in W)
            th=Theta(m,n)
            print(" (m,n)=",(m,n),"W(t,t)==D:",diag(W)==D(m,n),"| t*W==Theta(brute):",mulmono(W,(0,1))==th,"| W==F_{m,n}(r,t) itself:",W==Frt(m,n),"| deg_r W=",degr,"<=m-1:",degr<=m-1,"| min coeff",min(W.values()))
    print("== alt reading check: E_m instead of E_{m+1} (should fail)")
    W=Frt(2,2); print("  E_2 F_22 diag",diag(E(W,2)),"vs D_32",D(3,2),"; E_3:",diag(E(W,3)))
    print("== split form: F_{m+1}=E_m F + F^x + t F^y (true bivariate F), m>=n")
    for (m,n) in shapes:
        if m<n or m+n+1>NMAX: continue
        Fx=Counter();Fy=Counter()
        for (xxd,yxd,yyd,xxa,xyg,yya,bad,l),v in data(m,n).items():
            if bad==0: (Fy if l else Fx)[(xxd,yxd+yyd)]+=v
        R=add(add(E(add(dict(Fx),dict(Fy)),m),dict(Fx)),mulmono(dict(Fy),(0,1)))
        assert R==Frt(m+1,n),(m,n)
    print(" ok")
