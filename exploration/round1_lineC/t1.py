# Task 1: totals. set-partition formula, Bessel inverse; and level formula check
from fractions import Fraction as F
from math import factorial as f, comb
from aj import D_poly
from hw import H_poly
import itertools, sys
def setparts(n):
    # yield block-size multisets with multiplicity via recursion on elements
    def rec(i,blocks):
        if i==n: yield tuple(blocks); return
        for b in range(len(blocks)):
            blocks[b]+=1; yield from rec(i+1,blocks); blocks[b]-=1
        blocks.append(1); yield from rec(i+1,blocks); blocks.pop()
    yield from rec(0,[])
def a_sp(n):
    tot=F(0)
    for bl in setparts(n):
        k=len(bl); term=F(f(n+k))
        for b in bl: term/=f(b+1)
        tot+=(-1)**(n-k)*term
    return tot
N=8
A=[None]+[sum(D_poly((n,n))) for n in range(1,N+1)]
print("a_n DP:",A[1:])
print("a_n setpart:",[a_sp(n) for n in range(1,N+1)])
# Bessel inverse: x(y)=sum (-1)^{k-1} y^k/(k!(k-1)!) ; y(x)=sum a_n x^n/(n!(n-1)!)
y=[F(0)]+[F(A[n],f(n)*f(n-1)) for n in range(1,N+1)]
def mul(a,b):
    r=[F(0)]*(N+1)
    for i,x in enumerate(a):
        if x:
            for j,z in enumerate(b):
                if i+j<=N: r[i+j]+=x*z
    return r
comp=[F(0)]*(N+1); p=[F(1)]+[F(0)]*N
for k in range(1,N+1):
    p=mul(p,y); c=F((-1)**(k-1),f(k)*f(k-1))
    comp=[u+c*v for u,v in zip(comp,p)]
print("x(y(x)) coeffs:",comp)
