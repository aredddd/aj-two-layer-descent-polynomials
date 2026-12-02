from lib import *
import time
exp={(2,2):[0,4,1],(2,3):[0,9,15,2],(3,3):[0,3,37,20,1],(3,2):[0,1,12,2]}
for (m,n),e in exp.items():
    R=refined(m,n)
    for s in STATS:
        tot=[0]
        for p in R[s].values(): tot=padd(tot,p)
        assert tot==e,(m,n,s,tot)
print('sample values ok for all stats')
# interlacing sanity
assert interl([1,1],[2,1])==False and interl([2,1],[1,1])==True
assert interl([0,1],[1,1])==False and interl([1,1],[0,1]) and interl([1,1],[2,3,1]) and not interl([2,3,1],[1,1]) and interl([3,4,1],[2,3,1]) and not interl([2,3,1],[3,4,1])
assert interl([1,1],[3,4,1]) and (not interl([1,2,1],[1,1])) and interl([1,1],[1,2,1]) and not interl([1,0,1],[1,1])
assert not interl([2,3,1],[12,7,1])   # roots -1,-2 vs -3,-4
print('interl sanity ok')
t=time.time()
for N in range(3,10):
    for m in range(1,N):
        n=N-m
        if min(m,n)<1: continue
        refined(m,n)
    print(N,time.time()-t,flush=True)
