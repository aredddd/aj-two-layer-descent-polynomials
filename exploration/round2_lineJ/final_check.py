"""Final verification of the lineJ conjectures with all data (n<=14 -> G_k for k<=15)."""
from gk import *
from gk2 import *
from ref_lib import sturm
import random
N=15
tot=[1]+[sum(gen.Dp(n,n)) for n in range(1,15)]
g=[[Fr(0)]]+[[Fr((-1)**(k-1),factorial(k)*factorial(k-1))] for k in range(1,N+1)]
y=revert(g,N)
assert [int(y[n+1][0]*factorial(n)*factorial(n+1)) for n in range(N)]==tot
print("D_{n,n}(1) = A115047 (Bessel inverse) for n<=14: ok")
D=[[1],[1]]+[gen.Dp(n,n) for n in range(2,N)]
assert all(all_real_simple(D[n]) for n in range(2,N)); print("D_{n,n} simple real roots n<=14: ok")
assert all(D[n][-2]==3**n-2*n-1 and D[n][-1]==1 and D[n][1]==3 for n in range(3,N)); print("D_n = t^{2n-2} + (3^n-2n-1) t^{2n-3} + ... + 3t, n=3..14: ok")
G=Gk(N,Dl=D)
S={k:[int(c) for c in G[k]] for k in range(2,N+1)}
assert all(all(c.denominator==1 for c in G[k]) for k in G)
def count(p,a,b):
    seq=sturm(p); V=lambda x: var([sign(ev(q,x)) for q in seq]); return V(a)-V(b)
B=Fr(10)**60
for k in range(3,N+1):
    p=S[k]
    assert len(p)-1==2*k-4 and p[-1]==-1 and sum(p)==(-1)**(k-1) and p[0]==(-1)**(k-1)*factorial(2*k-2)//2**(k-1)
    assert all_real_simple(p)
    assert count(p,Fr(1),B)==k-2 and count(p,-B,Fr(-1))==k-2 and ev(p,1)!=0 and ev(p,-1)!=0
print("G_k(t): integer, deg 2k-4, lead -1, G_k(1)=(-1)^(k-1), G_k(0)=(-1)^(k-1)(2k-2)!/2^(k-1), simple real roots, k-2 in (1,inf), k-2 in (-inf,-1): k=3..15 ok")
assert all(interlace(pmul([-1,1],S[k]),S[k+1]) for k in range(3,N)); print("(t-1)G_k interlaces G_{k+1}, k=3..14: ok")
assert all(interlace(S[k],[i*c for i,c in enumerate(S[k+1])][1:]) for k in range(3,N)); print("G_k interlaces G_{k+1}', k=3..14: ok")
F=[{(0,0):1},{(0,0):1}]+[gen.F(n,n) for n in range(2,N)]
G2=Gk2(N,Fl=F)
rng=random.Random(2026)
for k in range(3,N+1):
    P={kk:int(v) for kk,v in G2[k].items()}
    assert all(v.denominator==1 for v in G2[k].values())
    assert P[(k-2,k-2)]==-1 and max(i for i,j in P)==k-2 and max(j for i,j in P)==k-2
    # top row / column equal -F_{k-1} top row / column
    Fk=F[k-1]
    assert all(P.get((k-2,j),0)==-Fk.get((k-2,j),0) for j in range(k-1)) and all(P.get((i,k-2),0)==-Fk.get((i,k-2),0) for i in range(k-1))
    T=200 if k<=9 else 40
    f=stable_fails(P,T,rng)
    print("G_%d(r,t): random-line stability fails %d/%d"%(k,len(f),T),flush=True)
