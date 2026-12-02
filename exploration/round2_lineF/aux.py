"""auxiliary interlacing relations between D polynomials of neighbouring shapes (DP, exact)."""
from lib import *
from aj import D_poly
import sys,time
NMAX=int(sys.argv[1]) if len(sys.argv)>1 else 14
fn='cache/D_%d.pkl'%NMAX
if os.path.exists(fn): D=pickle.load(open(fn,'rb'))
else:
    D={}
    t=time.time()
    for N in range(2,NMAX+1):
        for m in range(1,N): D[(m,N-m)]=D_poly((m,N-m))
        print(N,time.time()-t,file=sys.stderr,flush=True)
    pickle.dump(D,open(fn,'wb'))
def rel(f,g):
    s=''
    s+='A' if interl(f,g) else '-'          # f << g
    s+='B' if interl(g,f) else '-'          # g << f
    s+='C' if interl([0]+f,g) else '-'      # t f << g
    s+='D' if interl(g,[0]+f) else '-'      # g << t f
    return s
steps={'(m,n)->(m,n+1)':(0,1),'(m,n)->(m+1,n)':(1,0),'(m,n)->(m+1,n+1)':(1,1),'(m,n)->(m+1,n-1)':(1,-1),'(m,n)->(m+2,n)':(2,0),'(m,n)->(m,n+2)':(0,2)}
print('codes: A: f<<g, B: g<<f, C: t*f<<g, D: g<<t*f   (f=D_{m,n}, g=target); f<<g means interlacing with largest root belonging to g')
for name,(a,b) in steps.items():
    print('==',name,' NMAX',NMAX)
    for region,filt in [('m<n',lambda m,n:m<n),('m=n',lambda m,n:m==n),('m>n',lambda m,n:m>n)]:
        c=Counter();ex={}
        for (m,n),f in sorted(D.items()):
            if not filt(m,n) or (m+a,n+b) not in D: continue
            r=rel(f,D[(m+a,n+b)]);c[r]+=1;ex.setdefault(r,[]).append((m,n))
        print('  ',region,dict(c),{r:v[:6] for r,v in ex.items() if c[r]<=max(c.values())-1 or len(c)>1})
