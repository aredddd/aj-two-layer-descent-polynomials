import random, itertools
from full import *
rng=random.Random(12)
shapes=[(2,2),(3,2),(2,3),(3,3),(4,2),(2,4),(4,3),(3,4),(4,4),(5,3),(3,5)]
# e=(xxa,xxd,yx,xy,yya,yyd,first,last). End: x0 appended (last x -> xxd+1, last y -> yx+1).
# Start: virtual smallest letter: first x -> xxa+1, first y -> xy+1.
# variable groups: map 6 stats -> variable index or None
names=['u','r','sig','b','a','t']
def test(groups,start=True,end=True,trials=200):
    nv=max(g for g in groups if g is not None)+1
    res=[]
    for sh in shapes:
        def wt(e):
            e=list(e[:6]); 
            if end: e[1 if e_[7]==0 else 2]+=1
            return e
        P={}
        for e_,c in full(*sh).items():
            e=list(e_[:6])
            if end: e[1 if e_[7]==0 else 2]+=1
            if start: e[0 if e_[6]==0 else 3]+=1
            k=[0]*nv
            for i,g in enumerate(groups):
                if g is not None: k[g]+=e[i]
            k=tuple(k); P[k]=P.get(k,0)+c
        res.append(len(stable_test(P,trials,rng)))
    return res
cands={
 'r,sig,t (3 sep)':[None,0,1,None,None,2],
 'u | r | sig=t':[0,1,2,None,None,2],
 'u | r=sig | t':[0,1,1,None,None,2],
 'u | r=sig | t | a(yy-asc)':[0,1,1,None,3,2],
 'u | r=sig | t | a=b (all y non-desc)':[0,1,1,3,3,2],
 'u | r=sig | t,a,b sep':[0,1,1,3,4,2],
 'r=sig | t | a=b':[None,0,0,2,2,1],
 'u | r | sig=t | a=b':[0,1,2,3,3,2],
 'u | r | sig=t=?; a=b':[0,1,2,3,3,2],
 'u=a=b (all asc) | r=sig | t':[0,1,1,0,0,2],
 'u=a=b | r | sig=t':[0,1,2,0,0,2],
 'u | r | sig | t (sig sep)':[0,1,2,None,None,3],
 'u=sig | r | t':[0,1,0,None,None,2],
 'u | r=sig | b | t':[0,1,1,3,None,2],
 'u | r=sig | b=t | a':[0,1,1,2,3,2],
 'u | r | sig=t | b sep | a sep':[0,1,2,3,4,2],
}
for nm,g in cands.items():
    for st in (True,False):
        for en in (True,False):
            print("%-40s start=%d end=%d fails/200:"%(nm,st,en),test(g,st,en),flush=True)
