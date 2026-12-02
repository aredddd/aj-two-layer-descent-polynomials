"""Exact operator identities on pi4 = p|qdg|ce|w  (variables p,u,s,w).
 (X) m>=n:  K4vb_{m+1,n} = [ (u-p) th_p + (m+1) p + (u-w) th_w + w th_s + (w s/u)(n - th_s) ] K4vb_{m,n}   (same for 've')
 (Y) n>=m:  K4nv_{m,n+1} = d_1( s u K4nv ),  K4vb_{m,n+1} = s u d_1 K4vb
 Borel side (G=K4(a+r,b+r,c+r,r)):  Qnv_{m,n+1} = r(1+b d_r)(1+c d_r) Qnv_{m,n};  Zvb_{m,n+1} = r(1+b d_r)(1+c d_r) Zvb_{m,n}
 Zvb = r d_r (1 + b d_r) Qve ;  Q4nv_{n,n}(a,b,a,r) = A-line Q_{n,n}(a,b,r);  [r^1] Q4nv_{n,n} = F_{n,n}(a,c) homogenised by b."""
import sys
from fractions import Fraction as F
sys.path.append('..')
from klib import *
from q4s import K4, Q4
def TX4(K,m,n):
    r={}
    def add(e,c):
        if c: r[e]=r.get(e,0)+c
    for (i,j,l,k),c in K.items():
        add((i,j+1,l,k),c*i); add((i,j,l,k),-c*i)          # (u-p) th_p : th_p then *(u/p)... 
        add((i+1,j,l,k),c*(m+1))
        add((i,j+1,l,k),c*k) if False else None
        add((i,j+1,l,k-1+0),0)
    return r
def TX4(K,m,n):
    r={}
    def add(e,c):
        if c:
            assert min(e)>=0,e
            r[e]=r.get(e,0)+c
    for (i,j,l,k),c in K.items():
        if i: add((i-1,j+1,l,k),c*i)           # p-gap -> q p : factor u/p * p = u per p-gap... monomial * u
        # careful: p-gap -> (q,p): monomial * u ; implemented as monomial*u
    return r
def TX4(K,m,n):
    r={}
    def add(e,c):
        if c:
            assert min(e)>=0,e
            r[e]=r.get(e,0)+c
    for (i,j,l,k),c in K.items():
        add((i,j+1,l,k),c*i)               # u * #p
        add((i+1,j,l,k),c*(m+1-i))         # p * (#q+#e)
        add((i,j,l,k+1),c*(l-k))           # w * (#c+#g) = w (th_s - th_w)
        if n-l: add((i,j-1,l+1,k+1),c*(n-l))   # (s w/u) * #d
        add((i,j+1,l,k),c*k)               # u * #w
    return {a:b for a,b in r.items() if b}
def grad(K):
    r={}
    for e,c in K.items():
        for t in range(4):
            if e[t]:
                e2=e[:t]+(e[t]-1,)+e[t+1:]; r[e2]=r.get(e2,0)+c*e[t]
    return r
def mul(K,mono):
    return {tuple(a+b for a,b in zip(e,mono)):c for e,c in K.items()}
okX=okY=True
for N in range(2,10):
    for m in range(1,N):
        n=N-m
        if m>=n:
            for v in ('vb','ve'):
                if TX4(K4(m,n,v),m,n)!=K4(m+1,n,v): okX=False; print("X fail",m,n,v)
        if n>=m:
            if grad(mul(K4(m,n,'nv'),(0,1,1,0)))!=K4(m,n+1,'nv'): okY=False; print("Ynv fail",m,n)
            if mul(grad(K4(m,n,'vb')),(0,1,1,0))!=K4(m,n+1,'vb'): okY=False; print("Yvb fail",m,n)
print("(X) closed TX on pi4, shapes m>=n, m+n<=9:",okX," (Y) nv and vb forms, n>=m, m+n<=9:",okY)
# Borel-side identities, as polynomials in (a,b,c,r) with Fractions
from math import factorial
def toF(Qd,deg1): return {e:F(c,factorial(deg1)) for e,c in Qd.items()}
def dr(Qd):
    return {(e[0],e[1],e[2],e[3]-1):c*e[3] for e,c in Qd.items() if e[3]}
def addd(A,B,s=1):
    r=dict(A)
    for e,c in B.items(): r[e]=r.get(e,0)+s*c
    return {e:c for e,c in r.items() if c}
def op(Qd):  # r(1+b d_r)(1+c d_r)
    f=addd(Qd,mul(dr(Qd),(0,0,1,0))); f=addd(f,mul(dr(f),(0,1,0,0))); return mul(f,(0,0,0,1))
ok=True
for (m,n) in [(1,1),(2,2),(2,3),(3,3),(3,4),(2,5),(4,4)]:
    d=m+n-1
    Q=toF(Q4(K4(m,n,'nv')),d+1); Q1=toF(Q4(K4(m,n+1,'nv')),d+2)
    if op(Q)!=Q1: ok=False; print("Qnv rec fail",m,n)
    Z=toF(Q4(K4(m,n,'vb'),'Z'),d+2); Z1=toF(Q4(K4(m,n+1,'vb'),'Z'),d+3)
    if op(Z)!=Z1: ok=False; print("Zvb rec fail",m,n)
for (m,n) in [(2,2),(3,2),(2,3),(4,2),(3,3)]:
    d=m+n-1
    Z=toF(Q4(K4(m,n,'vb'),'Z'),d+2); Qe=toF(Q4(K4(m,n,'ve')),d+2)
    f=addd(Qe,mul(dr(Qe),(0,1,0,0))); f=mul(dr(f),(0,0,0,1))
    if f!=Z: ok=False; print("Z=theta(1+b d)Qve fail",m,n)
print("Borel-side recurrences and Zvb = r d_r(1+b d_r)Qve:",ok)
# seeds: restriction a=c gives A-line Q ; r^1 coefficient gives F_{n,n}
sys.path.append('../lines/lineA')
from hw import H_poly
from biv2 import *
for n in (2,3,4):
    Q=Q4(K4(n,n,'nv'))
    lin={(e[0],e[2]):c for e,c in Q.items() if e[3]==1}
    g=__import__('math').gcd(*lin.values())
    print("n=%d: [r^1]Q4nv (a^i c^j, b=1) ="%n,sorted((k,v//g) for k,v in lin.items()))
