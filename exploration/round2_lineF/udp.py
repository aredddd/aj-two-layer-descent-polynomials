"""DP for the unified family U(p;c,q) (transfer over 'which letters used' + last letter). Validated against brute ufam.U."""
from lib import *
def Udp(p,c,q,memo={}):
    if (p,c,q) in memo: return memo[(p,c,q)]
    xs=list(range(1,p+1));ys=list(range(c,q+1))
    idx=sorted(set(xs)|set(ys));pos={v:i for i,v in enumerate(idx)}
    hasx=[v in set(xs) for v in idx];hasy=[v in set(ys) for v in idx]
    L=len(idx);N=len(xs)+len(ys)
    # status per index: bit0 x used, bit1 y used ; encode as tuple
    cur={(tuple([0]*L),None):[1]}
    for step in range(N):
        nxt={}
        for (st,last),poly in cur.items():
            for i in range(L):
                s=st[i]
                for typ in (0,1):
                    if typ==0:
                        if not hasx[i] or s&1: continue
                    else:
                        if not hasy[i] or s&2: continue
                        if hasx[i] and not s&1: continue
                    d=0
                    if last is not None:
                        lt,li=last
                        if lt==0 and typ==1 and i<li: continue
                        if (typ,i)<(lt,li): d=1
                    ns=st[:i]+(s|(1<<typ),)+st[i+1:]
                    k=(ns,(typ,i));t=nxt.get(k)
                    if t is None: nxt[k]=([0]*d+poly) if d else list(poly)
                    else:
                        if len(t)<len(poly)+d: t.extend([0]*(len(poly)+d-len(t)))
                        for j,cf in enumerate(poly): t[j+d]+=cf
        cur=nxt
    tot=[0]
    for poly in cur.values(): tot=padd(tot,poly)
    memo[(p,c,q)]=tot;return tot
if __name__=="__main__":
    import sys,time
    from ufam import U
    for (p,c,q) in [(2,1,2),(3,1,3),(3,1,2),(2,1,3),(3,0,2),(4,-1,2),(2,3,5),(3,2,4),(4,2,3),(1,-2,3),(4,1,4)]:
        assert Udp(p,c,q)==U(p,c,q),(p,c,q)
    print('DP == brute on samples')
    NM=int(sys.argv[1]);t0=time.time()
    seen={};fails=[];nrr=[];cnt=0
    # canonical triples: need p>=1, at least one y, and c<=p (otherwise plain Eulerian). q>=1 wlog? keep all with q>=c.
    fam=[(p,c,q) for p in range(1,NM) for c in range(-NM,p+1) for q in range(c,NM+1) if 2<=p+(q-c+1)<=NM and q>=1]
    for (p,c,q) in fam:
        f=Udp(p,c,q)
        if not real_rooted(f): nrr.append((p,c,q))
        if p+(q-c+1)<NM:
            g=Udp(p+1,c,q);cnt+=1
            if not (interl(f,g) and interl(g,[0]+f)): fails.append(('x',p,c,q))
            g=Udp(p,c-1,q);cnt+=1
            if not (interl(f,g) and interl(g,[0]+f)): fails.append(('y',p,c,q))
    print('letters<=',NM,'triples',len(fam),'distinct polys',len(set(tuple(Udp(*x)) for x in fam)),'non-real-rooted',nrr[:10],'| step tests',cnt,'failures',fails[:20],'time',time.time()-t0)
