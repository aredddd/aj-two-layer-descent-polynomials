"""heavy random tests (exact Sturm). usage: heavy.py variant mode m n T seed ; prints failures (first counterexample line)"""
import sys, random
sys.path.append('..')
from q4s import *
variant,mode,m,n,T,seed=sys.argv[1],sys.argv[2],int(sys.argv[3]),int(sys.argv[4]),int(sys.argv[5]),int(sys.argv[6])
rng=random.Random(seed)
Q=Q4(K4(m,n,'vb' if variant=='Z' else variant),'Z' if variant=='Z' else 'Q')
bad=0; ex=None
for i in range(T):
    sc=(2,5,12,40)[i%4]
    if i%3==0:   # direction e_r
        a=[rng.randint(-sc,sc) for _ in range(3)]+[0]; b=[0,0,0,1]
    else:
        a=[rng.randint(-sc,sc) for _ in range(4)]; b=[rng.randint(1,sc) for _ in range(4)]
    p=line_poly(Q,a,b); z=0
    while p[z]==0: z+=1
    p=p[z:]
    if len(p)>2:
        r,d=count_real_roots(p)
        if r!=d:
            bad+=1; ex=ex or (a,b,r,d)
print(variant,mode,(m,n),"T=%d fails=%d"%(T,bad),"first counterexample (base,dir,#real,deg):" if ex else "",ex or "",flush=True)
