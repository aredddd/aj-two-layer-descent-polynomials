import sys,time
import plfast, pl, cert
for nm in ('pgcd','sturm'): setattr(cert,nm,getattr(pl,nm))
from cert import certify
from wflow import Fdiag
if __name__=="__main__":
    print('sanity unstable:',certify({(0,2):3,(1,2):1,(1,1):8,(2,1):1,(1,0):1,(2,0):1}))
    print('sanity 1+rt:',certify({(0,0):1,(1,1):1}),' r-t:',certify({(1,0):1,(0,1):-1}))
    for n in range(int(sys.argv[1]),int(sys.argv[2])+1):
        t=time.time(); P=Fdiag(n); t1=time.time()-t
        print('F_{%d,%d}(r,t): total %d words;'%(n,n,sum(P.values())),certify(P),'(dp %.0fs, total %.0fs)'%(t1,time.time()-t)); sys.stdout.flush()
