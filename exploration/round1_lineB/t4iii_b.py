"""More (r,t) stability tests for the first-layer flow: non-homogeneous pencils, and F(r,t) for m<n."""
import sys,random
from collections import defaultdict
from t4iii import Fxy, stable_test
from pl import real_rooted
random.seed(777)
def comb(*terms):
    """terms: (dict{(a,b):c}, shift r, shift t, zpow, coef)"""
    s=defaultdict(int)
    for d,sr,st,zp,cf in terms:
        for (a,b),c in d.items(): s[(a+sr,b+st,zp)]+=cf*c
    return {k:v for k,v in s.items() if v}
shapes=[(m,n) for n in range(1,6) for m in range(n+1,7) if m+n<=11]
for (m,n) in shapes:
    Fx,Fy=Fxy(m,n)
    T={'Fx+zFy (r,t,z)':comb((Fx,0,0,0,1),(Fy,0,0,1,1)),
       'Fy+zFx (r,t,z)':comb((Fy,0,0,0,1),(Fx,0,0,1,1)),
       'Fx+tFy+zFy':comb((Fx,0,0,0,1),(Fy,0,1,0,1),(Fy,0,0,1,1)),
       'Fx+tFy+zFx':comb((Fx,0,0,0,1),(Fy,0,1,0,1),(Fx,0,0,1,1)),
       'Fx+rFy (r,t)':comb((Fx,0,0,0,1),(Fy,1,0,0,1)),
       'tFx+Fy':comb((Fx,0,1,0,1),(Fy,0,0,0,1)),'rFx+Fy':comb((Fx,1,0,0,1),(Fy,0,0,0,1)),
       'Fx+2tFy':comb((Fx,0,0,0,1),(Fy,0,1,0,2)),'2Fx+tFy':comb((Fx,0,0,0,2),(Fy,0,1,0,1)),
       'Fx+ztFy (r,t,z)':comb((Fx,0,0,0,1),(Fy,0,1,1,1)),
       }
    out=[]
    for nm,mono in T.items():
        bad=stable_test(mono,3,trials=120)
        out.append('%s:%s'%(nm,'pass' if bad is None else 'FAIL'))
    print((m,n),' | '.join(out)); sys.stdout.flush()
print('--- full F(r,t)=Fx+Fy (r = xx-descents, t = all other descents) for m<=n')
for (m,n) in [(1,2),(2,2),(2,3),(2,4),(3,3),(3,4),(3,5),(4,4),(4,5),(2,5),(1,4),(5,5),(4,6),(5,6)]:
    Fx,Fy=Fxy(m,n)
    bad=stable_test(comb((Fx,0,0,0,1),(Fy,0,0,0,1)),3,trials=200)
    print((m,n),'pass' if bad is None else 'FAIL %s'%bad)
