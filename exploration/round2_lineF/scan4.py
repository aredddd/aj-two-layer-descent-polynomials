"""Off-diagonal targeted scan: statistics relative to the letter constraining the NEXT insertion.
m>n: x_{n+1} (next y_{n+1}, the new maximum, must be to its right).  m<n: y_{m+1} (next x_{m+1} must be to its left)."""
from lib import *
def feats(w,m,n):
    N=m+n;pos=[0]*N
    for i,c in enumerate(w): pos[c]=i
    f={}
    if m>n: p=pos[n]; seg=w[p:]      # x_{n+1} and everything after
    else: p=pos[m+m]; seg=w[:p+1]    # up to y_{m+1}
    d=sum(1 for a,b in zip(seg,seg[1:]) if a>b); a=len(seg)-1-d
    f['len']=len(seg)-1; f['des']=d; f['asc']=a; f['des,asc']=(d,a)
    f['xs']=sum(1 for c in seg if c<m)-(1 if m>n else 0); f['ys']=sum(1 for c in seg if c>=m)-(0 if m>n else 1)
    # slots available for the new letter and their effect
    if m>n:
        # new max y inserted after position q>=p: +1 if slot is an ascent, +0 if descent or end
        f['slots(+0,+1)']=(d+1,a)
        f['nbr']=w[p+1] if p+1<N else -1
        f['nbrtype']=('x' if w[p+1]<m else 'y') if p+1<N else '-'
    else:
        # new x_{m+1} (bigger than all x, smaller than all y) inserted before position q<=p, not immediately before y_t,t<=m
        z=0;o=0
        for q in range(0,p+1):
            b=w[q]
            if m<=b<2*m: continue
            if q==0: o+= (b<m); z+=(b>=m); continue
            a_=w[q-1]
            new=(a_>=m)+(b<m); old=(a_>b)
            if new-old==0: z+=1
            else: o+=1
        f['slots(+0,+1)']=(z,o)
        f['nbr']=w[p-1] if p>0 else -1
        f['nbrtype']=('x' if w[p-1]<m else 'y') if p>0 else '-'
    return f
def run(m,n):
    cnt={}
    for w in valid_words(m,n):
        f=feats(w,m,n);dd=sum(1 for a,b in zip(w,w[1:]) if a>b)
        for k,v in f.items():
            P=cnt.setdefault(k,{}).setdefault(v,[0]*(m+n));P[dd]+=1
    return {k:{v:trim(p) for v,p in d.items()} for k,d in cnt.items()}
key=lambda v:tuple((0,x) if isinstance(x,int) else (1,x) for x in (v if isinstance(v,tuple) else (v,)))
for shapes in ([(3,1),(3,2),(4,1),(4,2),(4,3),(5,2),(5,3),(5,4),(6,2),(6,3)],[(1,3),(2,3),(1,4),(2,4),(3,4),(2,5),(3,5),(4,5),(2,6),(3,6)]):
    print('shapes',shapes)
    R={s:run(*s) for s in shapes}
    for k in R[shapes[0]]:
        row=[]
        for s in shapes:
            P=R[s][k];vals=sorted(P,key=key);st=seq_status([P[v] for v in vals])
            row.append('%d%s'%(len(vals),'F' if st['fwd'] else 'B' if st['bwd'] else 'o' if st['order'] is not None else 'r' if st['rr'] else '.'))
        print('  %-14s'%k,' '.join('%-4s'%x for x in row))
