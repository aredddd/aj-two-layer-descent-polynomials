"""H(t,w)=sum over ALL chain words t^des w^(#bad gaps); returns dict {(i,j):coef of t^i w^j}"""
import random
from fractions import Fraction as F
from rr import count_real_roots, trim
def H_poly(ns):
    k=len(ns); L=max(ns)
    layers=[[a for a in range(k) if ns[a]>i] for i in range(L)]
    N=sum(ns)
    cur={(tuple([0]*L),None):{(0,0):1}}
    for step in range(N):
        nxt={}
        for (prog,last),poly in cur.items():
            for i in range(L):
                p=prog[i]
                if p>=len(layers[i]): continue
                b=layers[i][p]; d=0; g=0
                if last is not None:
                    a,s=last
                    if b==a+1 and i<s: g=1
                    if b<a or (b==a and i<s): d=1
                key=(prog[:i]+(p+1,)+prog[i+1:],(b,i))
                tgt=nxt.setdefault(key,{})
                for (x,y),c in poly.items():
                    tgt[(x+d,y+g)]=tgt.get((x+d,y+g),0)+c
        cur=nxt
    tot={}
    for poly in cur.values():
        for kk,c in poly.items(): tot[kk]=tot.get(kk,0)+c
    return tot
def restrict(Hd,a1,b1,a2,b2):
    # t=a1+b1*r, w=a2+b2*r -> poly in r
    def ppow(base,e):
        r=[F(1)]
        for _ in range(e):
            r2=[F(0)]*(len(r)+1)
            for i,x in enumerate(r): r2[i]+=x*base[0]; r2[i+1]+=x*base[1]
            r=r2
        return r
    def pmul(a,b):
        r=[F(0)]*(len(a)+len(b)-1)
        for i,x in enumerate(a):
            for j,y in enumerate(b): r[i+j]+=x*y
        return r
    tot=[F(0)]
    for (i,j),c in Hd.items():
        term=[F(c)*x for x in pmul(ppow([a1,b1],i),ppow([a2,b2],j))]
        n=max(len(tot),len(term)); tot=[(tot[x] if x<len(tot) else 0)+(term[x] if x<len(term) else 0) for x in range(n)]
    return trim(tot)
if __name__=="__main__":
    random.seed(5)
    rq=lambda lo,hi:F(random.randint(lo*8,hi*8),8)
    for ns in [(2,2),(2,3),(3,3),(2,2,2),(3,2),(4,4),(3,3,3),(2,3,2),(4,3,2),(2,2,2,2)]:
        Hd=H_poly(ns)
        res={}
        tests={'t-rooted,w in[0,1]':lambda:(F(0),F(1),F(random.randint(0,16),16),F(0)),
               't-rooted,w>1':lambda:(F(0),F(1),rq(1,6),F(0)),
               't-rooted,w<0':lambda:(F(0),F(1),-rq(0,6),F(0)),
               'w-rooted,t<0':lambda:(-rq(0,6),F(0),F(0),F(1)),
               'w-rooted,t>0':lambda:(rq(0,6),F(0),F(0),F(1)),
               'stable(t,w)':lambda:(rq(-6,6),rq(0,6)+F(1,8),rq(-6,6),rq(0,6)+F(1,8)),
               'stable(t,-w)':lambda:(rq(-6,6),rq(0,6)+F(1,8),rq(-6,6),-rq(0,6)-F(1,8))}
        out=[]
        for name,gen in tests.items():
            bad=0
            for _ in range(40):
                p=restrict(Hd,*gen())
                if len(p)<=1: continue
                r,n=count_real_roots(p)
                if r!=n: bad+=1
            out.append("%s:%d"%(name,bad))
        print(ns," | ".join(out))
