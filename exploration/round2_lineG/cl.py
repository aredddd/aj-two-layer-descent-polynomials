import sys,pickle
sys.path.append('..')
from klib import *
from gscan import closed, name
out=pickle.load(open('scan.pkl','rb'))
def blk(part,i): return next(set(b) for b in part if i in b)
def refines(a,b): return all(any(set(x)<=set(y) for y in b) for x in a)
# A-type for TY: g~d and e~c ; A-type for TX: p~w and q~e
for label,cond in (("TY A-type (g=d,e=c)",lambda p: D in blk(p,G) and C in blk(p,E)),("TX A-type (p=w,q=e)",lambda p: W in blk(p,P) and E in blk(p,Q))):
    rows=[o for o in out if not o[0] and cond(o[1])]
    print(label,": partitions",len(rows),"; other operator closed on:",sum(1 for o in rows if (o[2] if 'TY' in label else o[3])))
    both=[o for o in rows if (o[2] if 'TY' in label else o[3])]
    fin=[o for o in both if not any(o2 is not o and refines(o2[1],o[1]) for o2 in both)]
    print("   finest with other operator closed:",[name(o[1])+(" stable<=4" if o[4]==4 else " UNSTABLE(first fail n=%d)"%(o[4]+1 if o[4] else 2)) for o in fin])
H=[[P,C,E],[Q,D,G],[W]]
sub=[None]*7
for b,bl in enumerate(H):
    for i in bl: sub[i]=b
print("H-partition pce|qdg|w: TX closed?",closed(TX,sub)," TY closed?",closed(TY,sub))
