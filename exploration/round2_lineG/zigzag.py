"""(1) zig-zag obstruction: TY TX K^_{n,n} = K^_{n+1,n+1} + K^rev_{n+1,n+1}  (rev: y_{n+1} BEFORE x_{n+1}, other pairs chained)
       [TY,TX] K^_{n,n} = (g-w) * (words with x_{n+1}y_{n+1} adjacent, that adjacency unweighted)
   (2) D-carrying check for all line-stable partitions found by scan.py
   (3) S1 = pw|qce|dg : TX = z1 z2 d_all, TY = z2 z3 d_all; stability tests incl. n=5, off-diagonal."""
import itertools, pickle, random, sys
sys.path.append('..')
from klib import *
from gscan import stable_test, name, line_poly
def brute_pair(n,mode):
    """shape (n+1,n+1), first n pairs chained; mode 'rev': y_{n+1} before x_{n+1}; 'adj': x_{n+1} y_{n+1} adjacent, adjacency unweighted"""
    m=n+1
    letters=[('x',i) for i in range(1,m+1)]+[('y',i) for i in range(1,m+1)]
    res={}
    for perm in itertools.permutations(letters):
        pos={l:i for i,l in enumerate(perm)}
        if any(pos[('x',i)]>pos[('y',i)] for i in range(1,n+1)): continue
        if mode=='rev' and pos[('x',m)]<pos[('y',m)]: continue
        if mode=='adj' and pos[('y',m)]!=pos[('x',m)]+1: continue
        word=[('x',0)]+list(perm); ex=[0]*7
        for a,b in zip(word,word[1:]):
            if mode=='adj' and a==('x',m): continue
            ex[adj(a,b)]+=1
        a=word[-1]; ex[P if a[0]=='x' else E]+=1
        ex=tuple(ex); res[ex]=res.get(ex,0)+1
    return res
def add(a,b,s=1):
    r=dict(a)
    for k,v in b.items(): r[k]=r.get(k,0)+s*v
    return {k:v for k,v in r.items() if v}
def mulvar(a,i,s=1):
    r={}
    for ex,c in a.items():
        e=ex[:i]+(ex[i]+1,)+ex[i+1:]; r[e]=s*c
    return r
print("== (1) zig-zag ==")
for n in (1,2,3):
    K=dp(n,n); K2=dp(n+1,n+1)
    yx=apply(TY,apply(TX,K)); xy=apply(TX,apply(TY,K))
    rev=brute_pair(n,'rev'); ad=brute_pair(n,'adj')
    print(n,"TY TX K = K_{n+1,n+1}+K^rev:",yx==add(K2,rev)," [TY,TX]K=(g-w)*Adj:",add(yx,xy,-1)==add(mulvar(ad,G),mulvar(ad,W),-1),
          " TX on (n,n+1) gives K_{n+1,n+1}?",apply(TX,dp(n,n+1))==K2," TY on (n+1,n)?",apply(TY,dp(n+1,n))==K2)
print("== (2) D-carrying among line-stable partitions (w free) ==")
out=pickle.load(open('scan.pkl','rb'))
def blk(part,i): return next(set(b) for b in part if i in b)
def carries(part,w0):
    if not w0 and blk(part,W)!={W}: return False
    for A,B in (((P,C,E),(Q,D,G)),((P,C,G),(Q,D,E))):
        if all(not (blk(part,a)&set(B)) for a in A): return True
    return False
for w0 in (False,True):
    st=[o for o in out if o[0]==w0 and o[4]==4]
    car=[o for o in st if carries(o[1],w0)]
    print("w=0" if w0 else "w free",": line-stable",len(st),"; D-carrying among them:",[name(o[1])+("(TX)" if o[2] else "")+("(TY)" if o[3] else "") for o in car])
    allc=[o for o in out if o[0]==w0 and carries(o[1],w0)]
    print("   total D-carrying partitions:",len(allc),"; of which fail already at (2,2):",sum(1 for o in allc if o[4]==0),"at (3,3):",sum(1 for o in allc if o[4]==2))
print("== (3) S1 = pw|qce|dg ==")
S1=[0,1,1,2,1,2,0]
def apply3(mono,poly):  # mono * (d1+d2+d3)
    r={}
    for ex,c in poly.items():
        for i in range(3):
            if ex[i]:
                e=list(ex); e[i]-=1
                for j in mono: e[j]+=1
                e=tuple(e); r[e]=r.get(e,0)+c*ex[i]
    return r
rng=random.Random(7)
for (m,n) in [(1,1),(2,2),(3,3),(2,3),(3,2),(3,4),(4,3),(4,4),(2,5),(5,2)]:
    K=spec(dp(m,n),S1)
    msg=[]
    if m>=n: msg.append("TX=z1z2*grad: %s"%(apply3((0,1),K)==spec(dp(m+1,n),S1)))
    if n>=m: msg.append("TY=z2z3*grad: %s"%(apply3((1,2),K)==spec(dp(m,n+1),S1)))
    print((m,n),"stable on 200 random lines:",stable_test(K,3,200,rng)," ".join(msg))
K55=spec(dp(5,5),S1); print((5,5),"stable on 200 random lines:",stable_test(K55,3,200,rng))
print("K^_{2,2}|S1 =",sorted(spec(dp(2,2),S1).items()))
print("K^_{3,3}|S1 =",sorted(spec(dp(3,3),S1).items()))
