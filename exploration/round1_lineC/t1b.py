from fractions import Fraction as F
from math import factorial as f
A=[1, 1, 5, 61, 1379, 49946, 2648967, 193530835, 18634276859]  # A[0]=1 conv (n=0), A[n]
N=8
def mul(a,b):
    r=[F(0)]*(N+2)
    for i,x in enumerate(a):
        if x:
            for j,z in enumerate(b):
                if i+j<=N+1: r[i+j]+=x*z
    return r
def inverse(y):  # y[0]=0,y[1]!=0 ; returns x with x(y(.))=id up to N+1
    x=[F(0)]*(N+2)
    pw=[[F(1)]+[F(0)]*(N+1)]
    for k in range(1,N+2): pw.append(mul(pw[-1],y))
    for n in range(1,N+2):
        s=sum(x[k]*pw[k][n] for k in range(1,n))
        x[n]=((1 if n==1 else 0)-s)/pw[n][n]
    return x
for name,y in [("a_n x^n/(n!(n-1)!)",[F(0)]+[F(A[n],f(n)*f(n-1)) for n in range(1,N+1)]+[F(0)]),
               ("a_n x^n/(n!)^2",[F(0)]+[F(A[n],f(n)**2) for n in range(1,N+1)]+[F(0)]),
               ("a_n x^(n+1)/(n!(n+1)!)",[F(0)]+[F(A[n],f(n)*f(n+1)) for n in range(0,N+1)]),
               ("a_n x^(n+1)/(n!)^2",[F(0)]+[F(A[n],f(n)*f(n)) for n in range(0,N+1)]),
               ("a_n x^(n+1)/((n+1)!)^2",[F(0)]+[F(A[n],f(n+1)*f(n+1)) for n in range(0,N+1)]),
               ]:
    x=inverse(y)
    print(name,[str(c) for c in x[1:7]], [str(1/c) if c else '-' for c in x[1:8]])
