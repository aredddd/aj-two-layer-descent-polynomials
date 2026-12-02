import sys, pickle
from fractions import Fraction as F
from math import comb
from verify import bvec, D_levels
from poly import interp, rat_roots, ev
from aj import D_poly
from rr import count_real_roots
diag=pickle.load(open("diag.pkl","rb"))
for n in (6,7):
    print("diag A check",n, D_levels(n,n)[:2*n]==diag[n]+[0]*(2*n-len(diag[n])))
# tables of b_{m,j}(k)
B={}
for m in range(1,7):
    K=2*m+1
    data=[bvec(m,m,k)+[0]*(m+2) for k in range(1,K+1)]
    for j in range(m):
        ys=[F(d[j]) for d in data]
        # binomial basis: b(k)=sum_r c_r C(k,r)
        c=[0]*(K+1)
        for r in range(1,K+1): c[r]=sum((-1)**(r-k)*comb(r,k)*int(ys[k-1]) for k in range(1,r+1))
        p=interp([F(k) for k in range(1,K+1)],ys)
        B[(m,j)]=p
        if m<=4:
            rts,res=rat_roots(p)
            print("m=%d j=%d deg %d | binomial-basis coeffs r=1..: %s | rational roots %s residual %s"%(m,j,len(p)-1,c[1:2*m-j+1],[str(x) for x in rts],[str(x) for x in res]))
        assert len(p)-1==2*m-j and all(x==0 for x in c[2*m-j+1:])
pickle.dump(B,open("B.pkl","wb"))
# totals from leading coefficients: a_m = sum_j (-1)^j lc(b_{m,j}) (2m-j)!
from math import factorial
for m in range(1,7):
    print("a_%d ="%m, sum((-1)**j*B[(m,j)][-1]*factorial(2*m-j) for j in range(m)))
# D_{m,n} for n>=m from Phi_m: real-rootedness scan
def D_from_B(m,n):
    N=m+n; T=N+1; tot=[F(0)]*T
    for j in range(m):
        p=B[(m,j)]
        e=N+1-j
        ser=[F(1)]
        for r in range(1,T): ser.append(ser[-1]*(e-r+1)/r*(-1))
        for q in range(T-j):
            val=ev(p,F(q+1))*(q+1)**(n-m)*(-1)**j
            for r in range(T-q-j): tot[q+j+r]+=val*ser[r]
    tot=[int(x) for x in tot]
    while len(tot)>1 and tot[-1]==0: tot.pop()
    return tot
assert D_from_B(3,5)==D_poly((3,5)) and D_from_B(4,6)==D_poly((4,6)) and D_from_B(2,7)==D_poly((2,7))
NMAX=int(sys.argv[1])
for m in range(1,7):
    bad=[]
    for n in range(m,NMAX+1):
        d=D_from_B(m,n)
        z=0
        while d[z]==0: z+=1
        a,c=count_real_roots(d[z:])
        if a!=c: bad.append(n)
    print("m=%d: D_{m,n} real-rooted for all n in [%d,%d]: %s"%(m,m,NMAX,"YES" if not bad else "NO, fails at %s"%bad),flush=True)
