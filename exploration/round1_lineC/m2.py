from verify import J, binser
from math import comb
from fractions import Fraction as F
from aj import D_poly
for k in range(1,9):
    j=J(2,2,k)
    pred={(0,1):comb(k+1,2),(1,1):comb(k+1,3),(1,0):2*comb(k+1,3),(2,0):comb(k+1,2)**2-comb(k+1,2)-3*comb(k+1,3)}
    assert {a:b for a,b in pred.items() if b}==j,(k,j,pred)
print("joint (2,2) closed form ok")
# explicit D_{m,2}: D/(1-t)^{m+3} = sum_k t^{k-1} Phi_{m,2}(k,u), u=-t/(1-t)
def D_m2(m):
    p=m-2; N=m+2; T=N+2; tot=[F(0)]*T
    def add(q,coef,upow,vpow):   # coef * u^upow (1-u)^vpow * t^q * (1-t)^{N+1};  u=-t/(1-t), 1-u=1/(1-t)
        if coef==0: return
        ser=binser(N+1-upow-vpow,T)
        for r in range(T-q-upow): tot[q+upow+r]+=coef*(-1)**upow*ser[r]
    for q in range(T):
        k=q+1; c2=comb(k+1,2); c3=comb(k+1,3); c0=c2*c2-c2-3*c3
        add(q,c2*k**p,1,0)
        add(q,c3*k**p,2,0); add(q,c3*(k-1)**p,1,1)
        add(q,2*c3*k**p,1,0); add(q,2*c3*(k-1)**p,0,1)
        add(q,c0*k**p,2,0); add(q,2*c0*(k-1)**p,1,1); add(q,c0*(k-2)**p,0,2)
    r=[int(x) for x in tot]
    while len(r)>1 and r[-1]==0: r.pop()
    return r
for m in range(2,10):
    assert D_m2(m)==D_poly((m,2)),m
print("explicit D_{m,2} formula ok for m=2..9; e.g. D_{6,2} =",D_m2(6))
