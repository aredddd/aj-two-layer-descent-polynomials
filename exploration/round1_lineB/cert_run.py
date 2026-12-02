import sys,time
from cert import certify
from wflow import Fdiag
for n in range(int(sys.argv[1]),int(sys.argv[2])+1):
    t=time.time(); P=Fdiag(n); t1=time.time()-t
    print('F_{%d,%d}(r,t): total %d words;'%(n,n,sum(P.values())),certify(P),'(dp %.0fs, total %.0fs)'%(t1,time.time()-t)); sys.stdout.flush()
