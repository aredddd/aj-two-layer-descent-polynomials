from t3 import *
import time
all9=['I','E+','E-','Dk','S','S-','SS','Sk','SS-']
for nm,kops,tmax,amax,bmax in [("9 kops,dt<=2,k^<=2,t^<=1+d",all9,2,2,1),("9 kops,dt<=2,k^<=3,t^<=2+d",all9,2,3,2),("9 kops,dt<=3,k^<=2,t^<=1+d",all9,3,2,1)]:
    for n in (10,11,12,13):
        t0=time.time()
        rows,rhs,cols=build([n],kops,tmax,amax,bmax,0,Kf=lambda n:n+8)
        cons,rk,sol=solve(rows,rhs)
        print(nm,"n=%d unknowns=%d eqs=%d rank=%d consistent=%s %.0fs"%(n,len(cols),len(rows),rk,cons,time.time()-t0),flush=True)
        if not cons and n>=12: break
