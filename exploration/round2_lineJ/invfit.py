"""Is the compositional inverse g(y,t) of Y(x,t)=sum D_n(t) x^{n+1}/(n!(n+1)!) annihilated by a linear PDO with polynomial coefficients?
unknowns c[a,b,i,j]: sum c t^j y^i d_y^a d_t^b g = 0 (truncated in y at order N-A)."""
from ser import *
from fit1 import rref_mod,P1,ratrec
import sys
N=14
D=[[1],[1]]+[gen.Dp(n,n) for n in range(2,N)]
def run(Y,A,Bt,I,J,label):
    g=revert(Y,N)   # g[k] poly in t (Fractions)
    # work mod p
    def modp(fr): return fr.numerator*pow(fr.denominator,P1-2,P1)%P1
    G={ (k,e):modp(c) for k in range(1,N+1) for e,c in enumerate(g[k]) if c}
    unk=[(a,b,i,j) for a in range(A+1) for b in range(Bt+1) for i in range(I+1) for j in range(J+1)]
    maxk=N-0
    eq={}
    for ui,(a,b,i,j) in enumerate(unk):
        for (k,e),c in G.items():
            if k<a or e<b: continue
            f=1
            for x in range(a): f*=k-x
            for x in range(b): f*=e-x
            kk=k-a+i; ee=e-b+j
            if kk>N-A: continue      # truncation-safe: outputs of y-degree <= N-A are fully determined
            eq.setdefault((kk,ee),{})[ui]=(eq.get((kk,ee),{}).get(ui,0)+c*f)%P1
    rows=[[r.get(u,0) for u in range(len(unk))] for r in eq.values()]
    rows,piv=rref_mod(rows,len(unk))
    null=len(unk)-len(piv)
    print("%s: A=%d Bt=%d I=%d J=%d unknowns=%d eqs=%d rank=%d nullity=%d"%(label,A,Bt,I,J,len(unk),len(eq),len(piv),null),flush=True)
    return null
Y0=[[Fr(0)]]+[[Fr(c,factorial(n)*factorial(n+1)) for c in D[n]] for n in range(N)]
# sanity: at t=1 (collapse) must find y g'' + g = 0
Y1=[[Fr(0)]]+[[Fr(sum(D[n]),factorial(n)*factorial(n+1))] for n in range(N)]
run(Y1,2,0,1,0,"t=1 sanity")
for (A,Bt,I,J) in [(2,0,2,4),(3,0,3,5),(2,1,2,3),(4,0,4,4),(3,1,3,3),(2,2,2,2)]:
    run(Y0,A,Bt,I,J,"n!(n+1)! normalisation")
# other normalisations
for nm,f in [("n!^2",lambda n:factorial(n)**2),("(n+1)!^2",lambda n:factorial(n+1)**2),("(2n)!",lambda n:factorial(2*n)),("(2n+1)!",lambda n:factorial(2*n+1)),("n!",lambda n:factorial(n)),("1",lambda n:1)]:
    Yn=[[Fr(0)]]+[[Fr(c,f(n)) for c in D[n]] for n in range(N)]
    run(Yn,3,0,3,5,nm)
