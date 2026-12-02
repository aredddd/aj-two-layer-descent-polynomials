"""partial-sum scan: for each ordered single statistic, test prefix sums / suffix sums sequences."""
from lib import *
from scan2 import table,parts
shapes=[(2,2),(3,3),(4,4),(5,5),(3,2),(4,3),(5,4),(2,3),(3,4),(4,5)]
names,_=table(2,2)
def key(v): return tuple((0,x) if isinstance(x,int) else (1,x) for x in v)
for nm in names:
    row=[]
    for (m,n) in shapes:
        nms,_=table(m,n)
        if nm not in nms: row.append('  -  ');continue
        P=parts(m,n,[nms.index(nm)]);vals=sorted(P,key=key)
        fs=[P[v] for v in vals]
        pre=[];acc=[0]
        for f in fs: acc=padd(acc,f);pre.append(acc)
        suf=[];acc=[0]
        for f in reversed(fs): acc=padd(acc,f);suf.append(acc)
        a=seq_status(pre);b=seq_status(suf)
        c=lambda st:('F' if st['fwd'] else 'B' if st['bwd'] else 'o' if st['order'] is not None else 'r' if st['rr'] else '.')
        row.append('%d%s%s'%(len(vals),c(a),c(b)))
    print('%-18s'%nm,' '.join('%-5s'%x for x in row))
print('shapes:',shapes,'\ncode: #parts, prefix-sum status, suffix-sum status; F=interlacing in natural order, B=reversed order, o=some order, r=all real-rooted only, .=not all real rooted')
