"""power series in x with coefficients polynomials in t (lists of Fractions)."""
from fractions import Fraction as Fr
from math import factorial
from lib import pmul,padd,trim,gen
def smul(A,B,N):
    C=[[Fr(0)] for _ in range(N+1)]
    for i,a in enumerate(A):
        if i>N: break
        if not any(a): continue
        for j,b in enumerate(B):
            if i+j>N: break
            if any(b): C[i+j]=padd(C[i+j],pmul(a,b))
    return C
def revert(Y,N):
    """Y = x + ..., returns g with g(Y(x))=x up to x^N, coefficients in t"""
    # iterative: g = sum g_k y^k ; solve order by order
    pows=[None,[c for c in Y[:N+1]]]
    for k in range(2,N+1): pows.append(smul(pows[-1],Y,N))
    g=[[Fr(0)],[Fr(1)]]
    for k in range(2,N+1):
        # coefficient of x^k in sum_{j<k} g_j Y^j must be cancelled by g_k * 1
        s=[Fr(0)]
        for j in range(1,k): s=padd(s,pmul(g[j],pows[j][k]))
        g.append([-c for c in s])
    return g
if __name__=="__main__":
    N=13
    D=[[1],[1]]+[gen.Dp(n,n) for n in range(2,N)]
    for name,norm in [("x^{n+1}/(n!(n+1)!)",lambda n:Fr(1,factorial(n)*factorial(n+1)))]:
        Y=[[Fr(0)]]+[[Fr(c)*norm(n) for c in D[n]] for n in range(N)]
        g=revert(Y,N)
        print(name)
        for k in range(1,9):
            print(k,[c*factorial(k)*factorial(k-1) for c in trim(g[k])])
