"""Wider scan: ~55 features, singles and pairs, on diagonal & near-diagonal shapes."""
from lib import *
import itertools,time,sys
def feats(w,m,n):
    N=m+n;pos=[0]*N
    for i,c in enumerate(w): pos[c]=i
    X=lambda c:c<m
    xm=pos[m-1];x1=pos[0];y1=pos[m];yn=pos[N-1]
    lx=max(i for i,c in enumerate(w) if c<m); fy=min(i for i,c in enumerate(w) if c>=m)
    g=lambda p:(w[p] if 0<=p<N else -1)
    ty=lambda p:('x' if w[p]<m else 'y') if 0<=p<N else '-'
    adj=list(zip(w,w[1:]))
    xxd=sum(1 for a,b in adj if X(a) and X(b) and a>b); xxa=sum(1 for a,b in adj if X(a) and X(b) and a<b)
    xy=sum(1 for a,b in adj if X(a) and not X(b)); yx=sum(1 for a,b in adj if X(b) and not X(a))
    yyd=sum(1 for a,b in adj if not X(a) and not X(b) and a>b); yya=sum(1 for a,b in adj if not X(a) and not X(b) and a<b)
    desafter=lambda p:sum(1 for i in range(p,N-1) if w[i]>w[i+1])
    f={}
    f['last']=w[-1];f['first']=w[0];f['pos_xmax']=xm;f['pos_x1']=x1;f['pos_y1']=y1;f['pos_ymax']=yn
    f['after_xmax']=g(xm+1);f['before_xmax']=g(xm-1);f['after_y1']=g(y1+1);f['before_y1']=g(y1-1)
    f['after_ymax']=g(yn+1);f['before_ymax']=g(yn-1);f['after_x1']=g(x1+1);f['before_x1']=g(x1-1)
    f['ys_after_last_x']=N-1-lx;f['xs_before_first_y']=fy;f['last_x']=w[lx];f['first_y']=w[fy]
    f['xxd']=xxd;f['xxa']=xxa;f['xy']=xy;f['yx']=yx;f['yyd']=yyd;f['yya']=yya
    f['xruns']=sum(1 for i in range(N) if X(w[i]) and (i==0 or not X(w[i-1])))
    f['ys_after_x1']=sum(1 for c in w[x1+1:] if c>=m);f['ys_between_x1y1']=sum(1 for c in w[x1+1:y1] if c>=m)
    f['ys_after_y1']=sum(1 for c in w[y1+1:] if c>=m);f['xs_after_y1']=sum(1 for c in w[y1+1:] if c<m)
    f['xs_before_x1']=sum(1 for c in w[:x1] if c<m);f['xs_after_xmax']=sum(1 for c in w[xm+1:] if c<m)
    f['ys_after_xmax']=sum(1 for c in w[xm+1:] if c>=m);f['ys_before_ymax']=sum(1 for c in w[:yn] if c>=m)
    f['xs_before_ymax']=sum(1 for c in w[:yn] if c<m);f['xs_after_ymax']=sum(1 for c in w[yn+1:] if c<m)
    f['x1y1_adj']=int(y1==x1+1);f['ty_after_xmax']=ty(xm+1);f['ty_before_xmax']=ty(xm-1)
    f['ty_after_y1']=ty(y1+1);f['ty_before_y1']=ty(y1-1);f['ty_after_x1']=ty(x1+1);f['ty_before_x1']=ty(x1-1)
    f['ty_after_ymax']=ty(yn+1);f['ty_before_ymax']=ty(yn-1)
    f['lastdes']=int(w[-2]>w[-1]);f['firstdes']=int(w[0]>w[1]);f['ty_last']=ty(N-1);f['ty_first']=ty(0);f['ty_penult']=ty(N-2);f['ty_second']=ty(1)
    f['des_after_xmax']=desafter(xm);f['des_after_y1']=desafter(y1);f['des_after_x1']=desafter(x1);f['des_after_ymax']=desafter(yn)
    f['des_at_xmax']=int(xm<N-1 and w[xm]>w[xm+1]);f['des_at_y1']=int(y1>0 and w[y1-1]>w[y1])
    f['asc_into_x1']=int(x1>0);f['des_from_ymax']=int(yn<N-1)
    if m==n:
        f['gap_nn']=pos[N-1]-pos[m-1];f['gap_11']=y1-x1
        f['adjpairs']=sum(1 for i in range(m) if pos[m+i]==pos[i]+1)
    return f
def table(m,n):
    fn=f'cache/f2_{m}_{n}.pkl'
    if os.path.exists(fn): return pickle.load(open(fn,'rb'))
    cnt=Counter();names=None
    for w in valid_words(m,n):
        f=feats(w,m,n)
        if names is None: names=sorted(f)
        d=sum(1 for a,b in zip(w,w[1:]) if a>b)
        cnt[(tuple(f[k] for k in names),d)]+=1
    pickle.dump((names,cnt),open(fn,'wb'));return names,cnt
def parts(m,n,idx):
    names,cnt=table(m,n);out={}
    for (fv,d),v in cnt.items():
        k=tuple(fv[i] for i in idx)
        p=out.setdefault(k,[0]*(m+n));p[d]+=v
    return {k:trim(v) for k,v in out.items()}
if __name__=="__main__":
    shapes=[(2,2),(3,3),(4,4),(3,2),(2,3),(4,3),(3,4),(5,4),(4,5),(5,5)]
    names,_=table(2,2)
    for s in shapes: table(*s)
    out=[]
    def test(idx):
        r=[]
        for (m,n) in shapes:
            nm,_=table(m,n)
            ii=[nm.index(names[i]) for i in idx if names[i] in nm]
            if len(ii)<len(idx): r.append(None);continue
            P=parts(m,n,ii)
            if len(P)>40: r.append(('big',len(P)));continue
            st=seq_status(list(P.values()))
            r.append((len(P),st['rr'],st['order'] is not None))
            if (m,n) in ((2,2),(3,3),(4,4)) and st['order'] is None: break
        return r
    t=time.time()
    good=[]
    for i in range(len(names)):
        r=test((i,))
        ok=len(r)==len(shapes) and all(x is None or (x[0]!='big' and x[2]) for x in r)
        print('S %-18s'%names[i],'OK ' if ok else '   ',r)
        if ok: good.append((i,))
    print('--- pairs (only those passing all tested shapes are printed)',flush=True)
    for i,j in itertools.combinations(range(len(names)),2):
        r=test((i,j))
        ok=len(r)==len(shapes) and all(x is None or (x[0]!='big' and x[2]) for x in r)
        if ok: print('P %-18s %-18s'%(names[i],names[j]),[x[0] if x else None for x in r],flush=True); good.append((i,j))
    print('time',time.time()-t)
    pickle.dump([tuple(names[i] for i in g) for g in good],open('scan2_good.pkl','wb'))
