from core import *
from task2 import d_val
from math import factorial as f
N=8
Fs={n:F2(n,n) for n in range(1,N+1)}
def inverse(a,N):
    # a[1..N] series coefficients with a[1]!=0 ; return b with sum b_k y^k inverse
    b=[Fr(0)]*(N+1); b[1]=1/Fr(a[1])
    # solve iteratively: A(B(y)) = y
    def compose(b):
        # compute A(B(y)) up to N
        res=[Fr(0)]*(N+1); pw=[Fr(0)]*(N+1); pw[0]=Fr(1)
        for n in range(1,N+1):
            new=[Fr(0)]*(N+1)
            for i,x in enumerate(pw):
                if x:
                    for j in range(1,N+1-i):
                        if b[j]: new[i+j]+=x*b[j]
            pw=new
            for i in range(N+1): res[i]+=a[n]*pw[i]
        return res
    for k in range(2,N+1):
        res=compose(b); b[k]=-res[k]/a[1]
    return b
norms={'n!(n-1)!':lambda n:f(n)*f(n-1),'n!^2':lambda n:f(n)**2,'n!':lambda n:f(n),'(n-1)!^2':lambda n:f(n-1)**2,'(2n-1)!':lambda n:f(2*n-1),'(n-1)!':lambda n:f(n-1)}
for (p,q) in [(None,None),(1,1),(1,0),(0,1),(2,1),(1,2),(2,2),(-2,-2),(-2,-3),(-3,-2)]:
    for nm,c in norms.items():
        if p is None: vals={n:sum(Fs[n].values()) for n in Fs}
        else: vals={n:d_val(Fs[n],n,n,p,q) for n in Fs}
        if vals[1]==0: continue
        a=[Fr(0)]+[Fr(vals[n],c(n)) for n in range(1,N+1)]
        b=inverse(a,N)
        print((p,q),nm,[str(b[k]*c(k)) for k in range(1,N+1)])
