from kl import *
from ref_lib import interpolate
def expand(n,basis):
    """return list c_j(t) with p_n(k,t)=sum_j c_j(t) b_j(k); basis(j,k) for j=0..n-1"""
    p=P(n); d=n-1
    # solve by values at k=0..d  (Fractions)
    M=[[Fr(basis(j,k)) for j in range(d+1)] for k in range(d+1)]
    vals=[at_k(p,k) for k in range(d+1)]
    J=len(vals[0])
    # gaussian inverse
    A=[row[:]+[Fr(int(i==r)) for i in range(d+1)] for r,row in enumerate(M)]
    for c in range(d+1):
        pv=next(r for r in range(c,d+1) if A[r][c]!=0); A[c],A[pv]=A[pv],A[c]
        iv=1/A[c][c]; A[c]=[x*iv for x in A[c]]
        for r in range(d+1):
            if r!=c and A[r][c]!=0:
                f=A[r][c]; A[r]=[x-f*y for x,y in zip(A[r],A[c])]
    inv=[row[d+1:] for row in A]
    return [[sum(inv[j][k]*vals[k][jj] for k in range(d+1)) for jj in range(J)] for j in range(d+1)]
def B(a,b): return gb(a,b) if b>=0 else 0
bases={
 'k^j':lambda n:(lambda j,k: Fr(k)**j),
 'C(k,j)':lambda n:(lambda j,k: B(k,j)),
 'C(k+j,j)':lambda n:(lambda j,k: B(k+j,j)),
 'C(k+j-1,j)':lambda n:(lambda j,k: B(k+j-1,j)),
 'C(k+n-1-j,n-1) [=F r-coefs]':lambda n:(lambda j,k: B(k+n-1-j,n-1)),
 'C(k+1,j)':lambda n:(lambda j,k: B(k+1,j)),
 'k^j(k+1)^(d-j)':lambda n:(lambda j,k: Fr(k)**j*Fr(k+1)**(n-1-j)),
 'C(k,j)C(k+1... ) skip':None,
 '(k+1)^j':lambda n:(lambda j,k: Fr(k+1)**j),
 'C(k-1,j)':lambda n:(lambda j,k: B(k-1,j)),
}
import sys
NMAX=int(sys.argv[1]) if len(sys.argv)>1 else 9
for name,mk in bases.items():
    if mk is None: continue
    print("== basis",name)
    for n in range(2,NMAX+1):
        cs=expand(n,mk(n))
        pos=all(all(x>=0 for x in c) for c in cs)
        rr=[real_rooted(strip0(c)) if len(strip0(c))>1 else True for c in cs]
        il=[interlace(strip0(cs[j]),strip0(cs[j+1])) for j in range(n-1)] if all(rr) else None
        print(" n=%d pos=%s allRR=%s consecutive-interlace=%s"%(n,pos,all(rr),None if il is None else all(il)))
        if n<=5:
            for j,c in enumerate(cs): print("     c_%d ="%j,[str(x) for x in c], fdesc(c) if any(c) else "")
