from t3 import *
import time
def reduce_rows(rows,rhs):
    A=[r+[b] for r,b in zip(rows,rhs)]; m=len(A); n=len(A[0]); r=0
    for c in range(n):
        pv=next((i for i in range(r,m) if A[i][c]),None)
        if pv is None: continue
        A[r],A[pv]=A[pv],A[r]
        iv=pow(A[r][c],PR-2,PR); A[r]=[x*iv%PR for x in A[r]]; Ar=A[r]
        for i in range(r+1,m):
            if A[i][c]:
                f=A[i][c]; A[i]=[(x-f*y)%PR for x,y in zip(A[i],Ar)]
        r+=1
        if r==m: break
    return A[:r]
all9=['I','E+','E-','Dk','S','S-','SS','Sk','SS-']
import sys
for nm,kops,tmax,amax,bmax,cmax in [("9 kops,dt<=2,k^<=3,t^<=2+d, n^<=1",all9,2,3,2,1),("9 kops,dt<=3,k^<=2,t^<=1+d, n^<=1",all9,3,2,1,1)]:
    t0=time.time(); R=[];B=[]
    for n in range(2,14):
        rows,rhs,cols=build([n],kops,tmax,amax,bmax,0,Kf=lambda n:n+8)
        red=reduce_rows(rows,rhs)
        for row in red:
            new=[]
            for x in row[:-1]:
                for c in range(cmax+1): new.append(x*pow(n,c,PR)%PR)
            R.append(new); B.append(row[-1])
    print(nm,"pooled n=2..13: rows",len(R),"unknowns",len(R[0]),flush=True)
    cons,rk,sol=solve(R,B)
    print("   rank",rk,"consistent",cons,"%.0fs"%(time.time()-t0),flush=True)
