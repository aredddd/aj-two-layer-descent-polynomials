import sys, random
sys.path.append('..')
from q4s import *
rng=random.Random(int(sys.argv[3]) if len(sys.argv)>3 else 12345)
N0=int(sys.argv[1]); N1=int(sys.argv[2])
for N in range(N0,N1+1):
    for m in range(1,N):
        n=N-m; T={2:500,3:1000,4:2000,5:2000,6:2000,7:1500,8:800,9:400,10:200}[N]
        Q=Q4(K4(m,n,'ve')); Z=Q4(K4(m,n,'vb'),'Z')
        print((m,n),"T=%d  Q^ve: hyp_r fail %d, stable fail %d | Z^vb: hyp_r fail %d, stable fail %d"%(T,hyp_r(Q,T,rng),stab(Q,T,rng),hyp_r(Z,T//2,rng),stab(Z,T//2,rng)),flush=True)
