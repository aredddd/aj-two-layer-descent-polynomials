"""Tests (a)-(d) for every candidate, conventions A (bad gap = w) and B (bad gap = u*w). Exact Sturm.
Output: for each (conv,candidate,property): shapes passing / first failing instance."""
from cand import *
import itertools,sys,json
conv=sys.argv[1]; biv=len(sys.argv)>2 and sys.argv[2]=='biv'
nv=4 if biv else 3
TR=int(sys.argv[3]) if len(sys.argv)>3 else 60
def signs_dirs():
    out=[]
    for e in itertools.product([-1,0,1],repeat=nv):
        if not any(e): continue
        if next(x for x in e if x)<0: continue
        out.append(e)
    return out
def run(K,rng):
    res={}
    # (c) stability with sign twists
    for sg in itertools.product([1,-1],repeat=nv):
        if sg[0]<0: continue
        fail=None
        for i in range(TR):
            a=[rq(rng,-5,5) for _ in range(nv)]
            b=[sg[v]*(F(1,rng.choice([1,2,3,50,1000]))*rq(rng,0,5)+F(1,997)) for v in range(nv)]
            if not rr_line(K,a,b): fail=(a,b); break
        res['stable'+''.join('+' if s>0 else '-' for s in sg)]=fail
    for e in signs_dirs():
        fail=None
        ee=[F(x) for x in e]
        for i in range(TR):
            a=[rq(rng,-5,5) for _ in range(nv)]
            if not rr_line(K,a,ee): fail=(a,ee); break
        res['dir'+str(e).replace(' ','')]=fail
    return res
rng=random.Random(11)
allres={}
for (m,n) in SHAPES:
    if biv and (m,n) in [(4,4)] and False: continue
    C=candidates(m,n,conv,biv)
    for nm,K in C.items():
        r=run(K,rng)
        for prop,fail in r.items():
            allres.setdefault((nm,prop),{})[(m,n)]=fail
    print("done",(m,n),file=sys.stderr); sys.stderr.flush()
fs=lambda v:"("+",".join(str(x) for x in v)+")"
for (nm,prop),d in sorted(allres.items()):
    fails=[s for s in SHAPES if d.get(s) is not None]
    if not fails: print("PASS-ALL | %s | %s"%(nm,prop))
    else:
        s=fails[0]; a,b=d[s]
        print("FAIL | %s | %s | fails on %s | e.g. %s: x=%s dir=%s"%(nm,prop,",".join("%d%d"%x for x in fails),s,fs(a),fs(b)))
