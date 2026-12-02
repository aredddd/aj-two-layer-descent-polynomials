"""Task 2: is G_n(t)=F_n(0,t) an s-Eulerian polynomial? tree search over factorizations of C(j+1,2), 4 ascent conventions."""
from kl import *
import operator
G={n:[gen.F(n,n).get((0,j),0) for j in range(n)] for n in range(1,9)}
def norm(pol):
    q=strip0(list(pol)); q,v=lowstrip(q); return tuple(q)
target={n:{norm(G[n]),tuple(reversed(norm(G[n])))} for n in G}
cmpf={'asc <':lambda a,sa,b,sb: a*sb<b*sa,'asc <=':lambda a,sa,b,sb: a*sb<=b*sa,'des >':lambda a,sa,b,sb: a*sb>b*sa,'des >=':lambda a,sa,b,sb: a*sb>=b*sa,
      'plain e_i<e_{i+1}':lambda a,sa,b,sb: a<b,'plain e_i<=e_{i+1}':lambda a,sa,b,sb: a<=b,'plain >':lambda a,sa,b,sb: a>b,'plain >=':lambda a,sa,b,sb: a>=b}
def extend(state,sprev,s,cmp):
    """state: dict e->poly(list). append entry with bound s"""
    out={}
    for e2 in range(s):
        acc=[]
        for e,pol in state.items():
            q=([0]+pol) if cmp(e,sprev,e2,s) else pol
            if len(acc)<len(q): acc=acc+[0]*(len(q)-len(acc))
            for i,c in enumerate(q): acc[i]+=c
        out[e2]=acc
    return out
def total(state):
    L=max(len(p) for p in state.values()); return [sum(p[i] for p in state.values() if i<len(p)) for i in range(L)]
def facs(m): return [(a,m//a) for a in range(1,m+1) if m%a==0]
import sys
NMAX=7
for name,cmp in cmpf.items():
    for e0mode in ('e0=0,s0=1','no e0'):
        best=0; found=[]
        def rec(n,state,sprev,seq):
            global best
            # state covers pairs up to n ; check
            if n>=2:
                if norm(total(state)) not in target[n]: return
            if n>best: best=n
            if n==NMAX: found.append(seq); return
            m=comb(n+2,2)
            opts=[(m,)]+[(a,b) for a,b in facs(m) if a>1 and b>1]+[(1,m),(m,1)]
            for o in opts:
                st=state; sp=sprev
                for s in o:
                    if st is None: st={e:[1] for e in range(s)}
                    else: st=extend(st,sp,s,cmp)
                    sp=s
                rec(n+1,st,sp,seq+[o])
        if e0mode=='e0=0,s0=1': rec(1,{0:[1]},1,[(1,)])
        else: rec(1,None,1,[])
        print("%-20s %-10s deepest n matched (up to t-shift/reversal): %d   full matches to n=%d: %s"%(name,e0mode,best,NMAX,found[:2]))
