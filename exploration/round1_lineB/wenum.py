"""Exact enumerator of two-layer chain words with <= MAXBAD bad gaps, with state statistics.
Letter codes: x_i -> i (0..m-1), y_j -> m+j.  Layer-first order = numeric order of codes.
Output: pickle data_{m}_{n}.pkl : dict  key=(stats tuple, bad, rdes, odes) -> count
  rdes = # xx-descents, odes = # other descents (yy and y->x).
STAT names in STATS."""
import sys,pickle,time
from collections import Counter
STATS=['first','last','aftX','befX','nyrX','nxrX','befy1','afty1','nxly1','nyly1','aftY','befY','nxrY','nyrY',
       'firstlab','lastlab','nxy','nyx','lastIsX','lastIsY','x1first','aftx1','yrunend','xrunend','befXlab','aftXlab']
def stats(w,m,n):
    N=m+n
    T=lambda c:'x' if c<m else 'y'
    px=w.index(m-1) if m else -1; py1=w.index(m) if n else -1; pY=w.index(m+n-1) if n else -1
    aftX=T(w[px+1]) if px+1<N else 'e'
    befX=T(w[px-1]) if px>0 else 's'
    nyrX=sum(1 for c in w[px+1:] if c>=m); nxrX=N-1-px-nyrX
    if py1>0:
        b=w[py1-1]; befy1='X1' if b==0 else T(b)
    else: befy1='s'
    afty1=T(w[py1+1]) if py1+1<N else 'e'
    nxly1=sum(1 for c in w[:py1] if c<m); nyly1=py1-nxly1
    aftY=T(w[pY+1]) if pY+1<N else 'e'
    befY=T(w[pY-1]) if pY>0 else 's'
    nyrY=sum(1 for c in w[pY+1:] if c>=m); nxrY=N-1-pY-nyrY
    nxy=sum(1 for a,b in zip(w,w[1:]) if a<m<=b); nyx=sum(1 for a,b in zip(w,w[1:]) if b<m<=a)
    px1=w.index(0)
    aftx1=T(w[px1+1]) if px1+1<N else 'e'
    # length of final run of y's / x's
    k=0
    while k<N and w[N-1-k]>=m: k+=1
    yrun=k; k=0
    while k<N and w[N-1-k]<m: k+=1
    xrun=k
    befXlab=w[px-1] if px>0 else -1
    aftXlab=w[px+1] if px+1<N else -1
    return (T(w[0]),T(w[-1]),aftX,befX,nyrX,nxrX,befy1,afty1,nxly1,nyly1,aftY,befY,nxrY,nyrY,
            w[0],w[-1],nxy,nyx,int(w[-1]==m-1),int(w[-1]==m+n-1),int(w[0]==0),aftx1,yrun,xrun,befXlab,aftXlab)
def enumerate_words(m,n,maxbad=2):
    N=m+n; k=min(m,n)
    res=Counter()
    w=[]; used=[False]*N
    def rec(bad,rd,od):
        if len(w)==N:
            res[(stats(w,m,n),bad,rd,od)]+=1; return
        last=w[-1] if w else None
        for c in range(N):
            if used[c]: continue
            if c>=m and c-m<k and not used[c-m]: continue
            b=bad; r=rd; o=od
            if last is not None:
                if last<m<=c and c-m<last:
                    b+=1
                    if b>maxbad: continue
                if c<last:
                    if last<m: r+=1
                    else: o+=1
            used[c]=True; w.append(c)
            rec(b,r,o)
            w.pop(); used[c]=False
    rec(0,0,0)
    return res
if __name__=="__main__":
    m,n=int(sys.argv[1]),int(sys.argv[2]); mb=int(sys.argv[3]) if len(sys.argv)>3 else 2
    t=time.time(); res=enumerate_words(m,n,mb)
    pickle.dump(dict(res),open('data_%d_%d.pkl'%(m,n),'wb'))
    print(m,n,'keys',len(res),'words',sum(res.values()),'valid',sum(v for k,v in res.items() if k[1]==0),'time %.1f'%(time.time()-t))
