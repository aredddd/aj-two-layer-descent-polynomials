"""Task 2: for each refinement (single stat or pair of stats), test parts: real-rooted, pairwise interlacing, pairwise common interlacer.
usage: python3 mine.py bad maxpairs shapes...   (shape as m,n)"""
import sys,pickle,itertools
from collections import defaultdict
from fractions import Fraction as F
from wenum import STATS
from pl import relation, real_rooted, trim
def load(m,n): return pickle.load(open('data_%d_%d.pkl'%(m,n),'rb'))
def parts(data,idx,bad):
    P=defaultdict(dict)
    for (st,b,rd,od),c in data.items():
        if b!=bad: continue
        k=tuple(st[i] for i in idx); d=rd+od
        P[k][d]=P[k].get(d,0)+c
    return {k:[v.get(i,0) for i in range(max(v)+1)] for k,v in P.items()}
_cache={}
def rel(f,g):
    k=(tuple(f),tuple(g))
    if k not in _cache: _cache[k]=relation(f,g)
    return _cache[k]
def analyse(P):
    keys=sorted(P,key=str)
    nrr=[k for k in keys if not real_rooted(P[k])]
    if nrr: return dict(rr=False,nrr=nrr)
    cnt={'I':0,'C':0,'X':0}; bad=[]
    for a,b in itertools.combinations(keys,2):
        r=rel(P[a],P[b])[0]; cnt[r]+=1
        if r=='X' and len(bad)<3: bad.append((a,b))
    return dict(rr=True,cnt=cnt,bad=bad,nparts=len(keys))
if __name__=="__main__":
    bad=int(sys.argv[1]); shapes=[tuple(map(int,s.split(','))) for s in sys.argv[2:]]
    D={s:load(*s) for s in shapes}
    refs=[(i,) for i in range(len(STATS))]+list(itertools.combinations(range(len(STATS)),2))
    summary=[]
    for idx in refs:
        name='+'.join(STATS[i] for i in idx)
        status='PAIRWISE-INTERLACING'; firstfail=None; maxparts=0
        for s in shapes:
            P=parts(D[s],idx,bad)
            if len(P)>40: status='SKIP(too many parts)'; break
            maxparts=max(maxparts,len(P))
            A=analyse(P)
            if not A['rr']:
                status='NOT-RR'; firstfail=(s,A['nrr'][0],P[A['nrr'][0]]); break
            if A['cnt']['X']:
                status='INCOMPATIBLE'; a,b=A['bad'][0]; firstfail=(s,a,P[a],b,P[b]); break
            if A['cnt']['C'] and status=='PAIRWISE-INTERLACING': status='COMPATIBLE(common interlacer)'
        summary.append((status,name,maxparts,firstfail))
    for st in ['PAIRWISE-INTERLACING','COMPATIBLE(common interlacer)','INCOMPATIBLE','NOT-RR','SKIP(too many parts)']:
        print('=====',st)
        for s,name,mp,ff in summary:
            if s==st: print('  %-22s parts<=%d'%(name,mp), ('' if ff is None else ' first fail: '+str(ff)))
