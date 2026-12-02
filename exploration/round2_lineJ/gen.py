"""lineJ data generator. Packed-integer bitmask DP (own code), cached in data/.
valid(m,n,mode):
  mode 'rt' : valid words, dict {(a,b,e)}: a = xx-descents, b = other descents (yx+yy), e = last letter is y
  mode 'st' : valid words, dict {(a,b,e)}: a = descents landing on x (xx+yx), b = yy descents
  mode 'H'  : all chain words, dict {(des,bad)}
  mode '3'  : valid words dict {(xx,yx,yy,e)} (dict polys; small n only)
"""
import pickle, os, sys, time
DD=os.path.join(os.path.dirname(os.path.abspath(__file__)),'data')
os.makedirs(DD,exist_ok=True)
B=96; MASK=(1<<B)-1
def _dp(m,n,mode):
    k=min(m,n); N=m+n
    S=N+1                       # stride for stat a (low index) ; index = b*S + a
    sa=B; sb=B*S
    cur={(0,0,-1):1}
    for step in range(N):
        nxt={}
        get=nxt.get
        for (ux,uy,last),poly in cur.items():
            lastx = 0<=last<m; lasty = last>=m
            for i in range(m):
                if ux>>i&1: continue
                if mode=='rt':
                    sh = sa if (lastx and i<last) else (sb if lasty else 0)
                elif mode=='st':
                    sh = sa if ((lastx and i<last) or lasty) else 0
                else:
                    sh = sa if (lasty or (lastx and i<last)) else 0
                key=(ux|1<<i,uy,i)
                nxt[key]=get(key,0)+(poly<<sh)
            for j in range(n):
                if uy>>j&1: continue
                if j<k and not ux>>j&1: continue
                isbad = lastx and j<last
                if mode=='H':
                    sh = sb if isbad else (sa if (lasty and j<last-m) else 0)
                else:
                    if isbad: continue
                    sh = sb if (lasty and j<last-m) else 0
                key=(ux,uy|1<<j,m+j)
                nxt[key]=get(key,0)+(poly<<sh)
        cur=nxt
    out={}
    for (ux,uy,last),poly in cur.items():
        e=int(last>=m); idx=0
        while poly:
            c=poly&MASK
            if c:
                a=idx%S; b=idx//S
                kk=(a,b) if mode=='H' else (a,b,e)
                out[kk]=out.get(kk,0)+c
            poly>>=B; idx+=1
    return out
def _dp3(m,n):
    k=min(m,n)
    cur={(0,0,-1):{(0,0,0):1}}
    for step in range(m+n):
        nxt={}
        for (ux,uy,last),poly in cur.items():
            lastx = 0<=last<m; lasty = last>=m
            for i in range(m):
                if ux>>i&1: continue
                d=(1,0,0) if (lastx and i<last) else ((0,1,0) if lasty else (0,0,0))
                tgt=nxt.setdefault((ux|1<<i,uy,i),{})
                for (a,b,c),v in poly.items():
                    kk=(a+d[0],b+d[1],c); tgt[kk]=tgt.get(kk,0)+v
            for j in range(n):
                if uy>>j&1: continue
                if j<k and not ux>>j&1: continue
                if lastx and j<last: continue
                d=1 if (lasty and j<last-m) else 0
                tgt=nxt.setdefault((ux,uy|1<<j,m+j),{})
                for (a,b,c),v in poly.items():
                    kk=(a,b,c+d); tgt[kk]=tgt.get(kk,0)+v
        cur=nxt
    out={}
    for (ux,uy,last),poly in cur.items():
        for (a,b,c),v in poly.items():
            kk=(a,b,c,int(last>=m)); out[kk]=out.get(kk,0)+v
    return out
def valid(m,n,mode='rt'):
    fn=os.path.join(DD,'%s_%d_%d.pkl'%(mode,m,n))
    if os.path.exists(fn): return pickle.load(open(fn,'rb'))
    r=_dp3(m,n) if mode=='3' else _dp(m,n,mode)
    pickle.dump(r,open(fn,'wb')); return r
def F(m,n):
    """F_{m,n}(r,t) dict {(i,j)}"""
    o={}
    for (a,b,e),c in valid(m,n,'rt').items(): o[(a,b)]=o.get((a,b),0)+c
    return o
def W(n):
    """= F_{n,n}"""
    return F(n,n)
def Theta_t(m,n):
    """valid words followed by virtual smallest x, divided by t: r^(xx+[last x]) t^(other+[last y]-1)"""
    o={}
    for (a,b,e),c in valid(m,n,'rt').items():
        kk=(a+1-e,b+e-1); o[kk]=o.get(kk,0)+c
    return o
def Dp(m,n):
    o={}
    for (a,b,e),c in valid(m,n,'rt').items(): o[a+b]=o.get(a+b,0)+c
    return [o.get(i,0) for i in range(max(o)+1)]
def H(m,n):
    """dict {(des,good,bad)}"""
    return {(a,m+n-1-a-b,b):c for (a,b),c in valid(m,n,'H').items()}
if __name__=="__main__":
    mode=sys.argv[1]; lo=int(sys.argv[2]); hi=int(sys.argv[3]); off=int(sys.argv[4]) if len(sys.argv)>4 else 0
    for n in range(lo,hi+1):
        t0=time.time(); r=valid(n+off,n,mode) if off>=0 else valid(n,n-off,mode)
        print(mode,n,off,len(r),sum(r.values()),"%.1fs"%(time.time()-t0),flush=True)
