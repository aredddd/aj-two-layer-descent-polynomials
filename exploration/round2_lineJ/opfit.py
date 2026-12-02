"""Per-n operator fit: is target in span{ r^i t^j d_r^a d_t^b S : S in sources, a+b<=K, i<=a+di, j<=b+dj } ? mod-p linear algebra."""
from lib import *
P1=(1<<61)-1
def dpoly(P,a,b):
    R={}
    for (i,j),c in P.items():
        if i>=a and j>=b:
            f=1
            for x in range(a): f*=(i-x)
            for x in range(b): f*=(j-x)
            R[(i-a,j-b)]=c*f
    return R
def cols(sources,K,di=1,dj=1,extra=0):
    out=[]
    for si,S in enumerate(sources):
        for a in range(K+1):
            for b in range(K+1-a):
                D=dpoly(S,a,b)
                if not D: continue
                for i in range(a+di+1):
                    for j in range(b+dj+1):
                        if i+j>a+b+di+dj-extra and False: continue
                        out.append(((si,a,b,i,j),{(x+i,y+j):c for (x,y),c in D.items()}))
    return out
def solve_mod(columns,target,p=P1):
    """returns (consistent?, rank, ncols)"""
    keys=sorted(set(k for _,c in columns for k in c)|set(target))
    idx={k:i for i,k in enumerate(keys)}
    n=len(columns)
    rows=[[0]*(n+1) for _ in keys]
    for j,(_,c) in enumerate(columns):
        for k,v in c.items(): rows[idx[k]][j]=v%p
    for k,v in target.items(): rows[idx[k]][n]=v%p
    r=0; piv=[]
    for c in range(n):
        pr=next((i for i in range(r,len(rows)) if rows[i][c]),None)
        if pr is None: continue
        rows[r],rows[pr]=rows[pr],rows[r]
        inv=pow(rows[r][c],p-2,p); rows[r]=[x*inv%p for x in rows[r]]
        for i in range(len(rows)):
            if i!=r and rows[i][c]:
                f=rows[i][c]; rr=rows[r]; ri=rows[i]
                rows[i]=[(x-f*y)%p for x,y in zip(ri,rr)]
        piv.append(c); r+=1
        if r==len(rows): break
    cons=all(not row[n] for row in rows[r:])
    return cons,r,n,len(rows)
if __name__=="__main__":
    def split(n):
        v=gen.valid(n,n,'rt'); X={};Y={}
        for (a,b,e),c in v.items():
            (Y if e else X)[(a,b)]=c
        return X,Y
    for K in (1,2,3):
        for n in range(4,13):
            Fn=gen.F(n,n); T=gen.F(n+1,n+1)
            c=cols([Fn],K)
            r1=solve_mod(c,T)
            X,Y=split(n); TX,TY=split(n+1)
            c2=cols([X,Y],K)
            r2=solve_mod(c2,T); r3=solve_mod(c2,TX); r4=solve_mod(c2,TY)
            print("K=%d n=%d->%d  F only: cons=%s rank=%d cols=%d eqs=%d | split src: F %s rank %d cols %d ; Fx %s ; Fy %s"%(K,n,n+1,r1[0],r1[1],r1[2],r1[3],r2[0],r2[1],r2[2],r3[0],r4[0]),flush=True)
