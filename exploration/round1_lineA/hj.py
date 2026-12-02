"""H_j(t) (bad-gap grading) : real-rootedness, roots, interlacing pattern."""
from cand import *
from ck import rr, interlace, padd1
def roots(p):
    p=[float(x) for x in p]; n=len(p)-1
    if n<=0: return []
    p=[x/p[-1] for x in p]
    z=[(0.4+0.9j)**k for k in range(n)]
    for _ in range(3000):
        nz=[]
        for i in range(n):
            v=sum(c*z[i]**k for k,c in enumerate(p)); dn=1
            for j in range(n):
                if j!=i: dn*=(z[i]-z[j])
            nz.append(z[i]-v/dn)
        z=nz
    return sorted(z,key=lambda c:c.real)
def Hj(m,n):
    K=base(m,n); J=max(k[2] for k in K); d=m+n-1
    out=[[F(0)]*(d+1) for _ in range(J+1)]
    for (i,j,l),c in K.items(): out[l][i]+=c
    return [trim(p) for p in out]
if __name__=="__main__":
    import sys
    for (m,n) in SHAPES+[(5,5),(4,5),(5,6),(4,6)]:
        h=Hj(m,n); J=len(h)-1
        print((m,n),"RR",[rr(p) for p in h],"pairs interlace",{(i,j):interlace(h[i],h[j]) for i in range(J+1) for j in range(i+1,J+1)})
        if m+n<=8:
            for j,p in enumerate(h): print("   H_%d"%j,[int(x) for x in p],["%.3f"%z.real+("" if abs(z.imag)<1e-6 else "+i") for z in roots(p)])
