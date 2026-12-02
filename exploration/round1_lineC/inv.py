# compositional inverse with polynomial-in-t coefficients (rational functions avoided: y1 coefficient normalized to 1)
from fractions import Fraction as F
from math import factorial as f
from aj import D_poly
import pickle, os
N=7
if os.path.exists("diag.pkl"): Dg=pickle.load(open("diag.pkl","rb"))
else:
    Dg=[[1]]+[D_poly((n,n)) for n in range(1,N+1)]; pickle.dump(Dg,open("diag.pkl","wb"))
def padd(a,b):
    n=max(len(a),len(b)); return [(a[i] if i<len(a) else 0)+(b[i] if i<len(b) else 0) for i in range(n)]
def pmul(a,b):
    if not a or not b: return []
    r=[F(0)]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b): r[i+j]+=x*y
    return r
def psc(a,c): return [x*c for x in a]
def trim(a):
    a=list(a)
    while a and a[-1]==0: a.pop()
    return a
def smul(A,B,T):
    R=[[] for _ in range(T+1)]
    for i,x in enumerate(A):
        if not x: continue
        for j,y in enumerate(B):
            if i+j>T: break
            if y: R[i+j]=padd(R[i+j],pmul(x,y))
    return R
def inverse(Y,T):
    # Y[1]=[1]
    pw=[[[F(1)]]+[[] for _ in range(T)]]
    for k in range(1,T+1): pw.append(smul(pw[-1],Y,T))
    X=[[] for _ in range(T+1)]
    for n in range(1,T+1):
        s=[]
        for k in range(1,n): s=padd(s,pmul(X[k],pw[k][n]))
        X[n]=trim(padd([F(1)] if n==1 else [],psc(s,-1)))
    return X
def show(name,Y,T,norm):
    X=inverse(Y,T)
    print(name)
    for k in range(1,T+1):
        print("  k=%d"%k,[str(c*norm(k)) for c in X[k]], " sum:",sum(X[k])*norm(k))
T=N+1
variants={
 "D_n x^{n+1}/(n!(n+1)!)": [[]]+[psc([F(c) for c in Dg[n]],F(1,f(n)*f(n+1))) for n in range(0,N+1)],
 "t D_n (n>=1), D_0=1": [[]]+[psc([F(c) for c in ([1] if n==0 else [0]+Dg[n])],F(1,f(n)*f(n+1))) for n in range(0,N+1)],
}
for name,Y in variants.items():
    show(name,Y,T,lambda k:f(k)*f(k-1))
