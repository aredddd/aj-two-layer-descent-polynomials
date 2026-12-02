"""bivariate inverse coefficients: Y(x;r,t)=sum F_n(r,t) x^{n+1}/(n!(n+1)!), g(Y)=x, G_k(r,t)=k!(k-1)! [y^k] g."""
from lib import *
from math import factorial
import pickle,os
def bmul(a,b):
    r={}
    for k1,c1 in a.items():
        for k2,c2 in b.items():
            k=(k1[0]+k2[0],k1[1]+k2[1]); r[k]=r.get(k,0)+c1*c2
    return {k:v for k,v in r.items() if v}
def badd(a,b,c=1):
    r=dict(a)
    for k,v in b.items(): r[k]=r.get(k,0)+c*v
    return {k:v for k,v in r.items() if v}
def Gk2(N,Fl=None):
    fn=os.path.join(gen.DD,'Gk2_%d.pkl'%N)
    if Fl is None and os.path.exists(fn): return pickle.load(open(fn,'rb'))
    F=Fl or ([{(0,0):1},{(0,0):1}]+[gen.F(n,n) for n in range(2,N)])
    Y=[{}]+[{k:Fr(c,factorial(n)*factorial(n+1)) for k,c in F[n].items()} for n in range(N)]
    def smul(A,B):
        C=[{} for _ in range(N+1)]
        for i,a in enumerate(A):
            if not a: continue
            for j,b in enumerate(B):
                if i+j>N: break
                if b: C[i+j]=badd(C[i+j],bmul(a,b))
        return C
    pows=[None,Y]
    for k in range(2,N+1): pows.append(smul(pows[-1],Y))
    g=[{},{(0,0):Fr(1)}]
    for k in range(2,N+1):
        s={}
        for j in range(1,k): s=badd(s,bmul(g[j],pows[j][k]))
        g.append({kk:-v for kk,v in s.items()})
    out={k:{kk:v*factorial(k)*factorial(k-1) for kk,v in g[k].items()} for k in range(1,N+1)}
    if Fl is None: pickle.dump(out,open(fn,'wb'))
    return out
if __name__=="__main__":
    G=Gk2(10)
    for k in range(2,7):
        P=G[k]
        assert all(v.denominator==1 for v in P.values())
        I=max(i for i,j in P); J=max(j for i,j in P)
        print("k=%d G_k(r,t): rows r^i, cols t^j"%k)
        for i in range(I+1): print("   ",[int(P.get((i,j),0)) for j in range(J+1)])
