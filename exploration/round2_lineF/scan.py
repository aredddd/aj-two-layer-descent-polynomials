from lib import *
import time,sys
NMAX=int(sys.argv[1]) if len(sys.argv)>1 else 10
def key(v): return v if isinstance(v,tuple) else (v,)
res={s:[] for s in STATS}
t=time.time()
for N in range(4,NMAX+1):
    for m in range(1,N):
        n=N-m
        R=refined(m,n)
        for s in STATS:
            vals=sorted(R[s],key=key)
            st=seq_status([R[s][v] for v in vals])
            res[s].append(((m,n),len(vals),st,vals))
    print('N',N,time.time()-t,file=sys.stderr,flush=True)
pickle.dump(res,open('scan_res.pkl','wb'))
def summ(rows,filt):
    rows=[r for r in rows if filt(*r[0])]
    T=len(rows)
    return T,sum(r[2]['rr'] for r in rows),sum(r[2]['fwd'] for r in rows),sum(r[2]['bwd'] for r in rows),sum(r[2]['pair'] for r in rows),sum(r[2]['order'] is not None for r in rows)
print('columns: total shapes | all parts real-rooted | interlacing in natural order | in reversed order | pairwise compatible | some total order works')
for name,filt in [('ALL',lambda m,n:True),('DIAG m=n',lambda m,n:m==n),('m>n',lambda m,n:m>n),('m<n',lambda m,n:m<n),('|m-n|<=1',lambda m,n:abs(m-n)<=1)]:
    print('==',name)
    for s in sorted(STATS,key=lambda s:-(summ(res[s],filt)[5]*1000+summ(res[s],filt)[1])):
        print('  %-22s'%s,summ(res[s],filt))
