"""b0[m,n][r][j] = # jointly surjective level configs onto [r] with j bad levels;  P(s,u)=sum b0 s^{r-1} u^j
checks: D(t) = (1-t)^{N-1} P(s,-s), s=t/(1-t)  i.e. D = sum (-1)^j b0 t^{r+j-1} (1-t)^{N-r-j}"""
from lev import badcount
from fractions import Fraction as F
from math import comb
import random, pickle, os, sys
from rr import count_real_roots, trim
from aj import D_poly
def bsurj(m,n):
    N=m+n
    fn="bs_%d_%d.pkl"%(m,n)
    if os.path.exists(fn): return pickle.load(open(fn,"rb"))
    b=[[0]*(N+1)]+[badcount(m,n,k)+[0]*(N+1) for k in range(1,N+1)]
    b0=[[0]*(N+1) for _ in range(N+1)]
    for r in range(1,N+1):
        for j in range(N+1):
            b0[r][j]=sum((-1)**(r-k)*comb(r,k)*b[k][j] for k in range(1,r+1))
    pickle.dump(b0,open(fn,"wb"))
    return b0
def D_from_surj(m,n):
    N=m+n; b0=bsurj(m,n); tot=[0]*(N+2)
    for r in range(1,N+1):
        for j in range(N+1):
            c=b0[r][j]
            if not c: continue
            e=N-r-j
            assert e>=0,(r,j,c)
            for i in range(e+1):
                tot[r+j-1+i]+=(-1)**j*c*comb(e,i)*(-1)**i
    while len(tot)>1 and tot[-1]==0: tot.pop()
    return tot
def restrict(b0,a1,d1,a2,d2):
    # s=a1+d1*x, u=a2+d2*x
    def ppow(base,e):
        r=[F(1)]
        for _ in range(e):
            r2=[F(0)]*(len(r)+1)
            for i,x in enumerate(r): r2[i]+=x*base[0]; r2[i+1]+=x*base[1]
            r=r2
        return r
    def pmul(a,b):
        r=[F(0)]*(len(a)+len(b)-1)
        for i,x in enumerate(a):
            for j,y in enumerate(b): r[i+j]+=x*y
        return r
    tot=[F(0)]
    for r in range(1,len(b0)):
        for j,c in enumerate(b0[r]):
            if not c: continue
            term=[c*x for x in pmul(ppow([a1,d1],r-1),ppow([a2,d2],j))]
            n=max(len(tot),len(term)); tot=[(tot[x] if x<len(tot) else 0)+(term[x] if x<len(term) else 0) for x in range(n)]
    return trim(tot)
if __name__=="__main__":
    M=int(sys.argv[1])
    random.seed(1)
    rq=lambda lo,hi:F(random.randint(lo*8,hi*8),8)
    for m in range(1,M+1):
        for n in range(1,M+1):
            b0=bsurj(m,n)
            ok=D_from_surj(m,n)==D_poly((m,n))
            res=[]
            for sgn in (1,-1):
                bad=0
                for _ in range(60):
                    d2=random.choice([F(1,1000),rq(0,6)+F(1,8)])
                    p=restrict(b0,rq(-6,6),rq(0,6)+F(1,8),rq(-6,6),sgn*d2)
                    if len(p)<=1: continue
                    a,c=count_real_roots(p)
                    if a!=c: bad+=1
                res.append(bad)
            print((m,n),"D ok" if ok else "D MISMATCH","stable(s,u) fails:",res[0],"stable(s,-u) fails:",res[1], flush=True)
