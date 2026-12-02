"""Common refinement K^_{m,n}(p,q,c,d,e,g,w): all chain words of shape (m,n), with a virtual smallest x
prepended (x_0) and a virtual smallest x appended.  Adjacency types:
 p: x x descent, q: x x ascent, c: y y descent, d: y y ascent, e: y x, g: x_s y_t (t>=s), w: x_s y_t (t<s).
Polynomials: dict exponent-tuple -> int, variable order VARS."""
import itertools, sys
VARS='pqcdegw'; P,Q,C,D,E,G,W=range(7)
def adj(a,b):
    # letters: ('x',i) or ('y',i); virtual x has index 0
    if a[0]=='x' and b[0]=='x': return P if a[1]>b[1] else Q
    if a[0]=='y' and b[0]=='y': return C if a[1]>b[1] else D
    if a[0]=='y': return E
    return G if b[1]>=a[1] else W
def brute(m,n,virt=True):
    letters=[('x',i) for i in range(1,m+1)]+[('y',i) for i in range(1,n+1)]
    res={}
    k=min(m,n)
    for perm in itertools.permutations(letters):
        pos={l:i for i,l in enumerate(perm)}
        if any(pos[('x',i)]>pos[('y',i)] for i in range(1,k+1)): continue
        word=list(perm)
        ex=[0]*7
        if virt:
            word=[('x',0)]+word
        for a,b in zip(word,word[1:]): ex[adj(a,b)]+=1
        if virt:
            a=word[-1]; ex[P if a[0]=='x' else E]+=1   # appended smallest x (also smaller than x_0)
        ex=tuple(ex); res[ex]=res.get(ex,0)+1
    return res
def dp(m,n):
    """subset DP, with virtuals"""
    k=min(m,n); N=m+n
    letters=[('x',i) for i in range(1,m+1)]+[('y',i) for i in range(1,n+1)]
    cur={(0,-1):{(0,)*7:1}}
    for step in range(N):
        nxt={}
        for (mask,last),poly in cur.items():
            la=('x',0) if last<0 else letters[last]
            for j in range(N):
                if mask>>j&1: continue
                l=letters[j]
                if l[0]=='y' and l[1]<=k and not (mask>>(l[1]-1)&1): continue
                t=adj(la,l)
                tgt=nxt.setdefault((mask|1<<j,j),{})
                for ex,cf in poly.items():
                    e2=ex[:t]+(ex[t]+1,)+ex[t+1:]
                    tgt[e2]=tgt.get(e2,0)+cf
        cur=nxt
    res={}
    for (mask,last),poly in cur.items():
        t=P if letters[last][0]=='x' else E
        for ex,cf in poly.items():
            e2=ex[:t]+(ex[t]+1,)+ex[t+1:]
            res[e2]=res.get(e2,0)+cf
    return res
# first-order operators: gap type i -> product of two types
TY={P:(G,E),Q:(G,E),C:(D,C),D:(D,C),E:(D,E),G:(G,C),W:(G,C)}   # insert free largest y (n>=m)
TX={P:(Q,P),Q:(Q,P),C:(E,W),D:(E,W),E:(E,P),G:(Q,W),W:(Q,W)}   # insert free largest x (m>=n)
def apply(T,poly):
    res={}
    for ex,cf in poly.items():
        for i in range(7):
            if ex[i]==0: continue
            e=list(ex); e[i]-=1; a,b=T[i]; e[a]+=1; e[b]+=1; e=tuple(e)
            res[e]=res.get(e,0)+cf*ex[i]
    return res
def spec(poly,sub):
    """sub: list of 7 entries: index of new variable or ('const',value); returns dict in new vars"""
    nv=1+max([s for s in sub if isinstance(s,int)],default=-1)
    res={}
    for ex,cf in poly.items():
        e=[0]*nv; c=cf
        for i in range(7):
            if isinstance(sub[i],int): e[sub[i]]+=ex[i]
            else: c*=sub[i][1]**ex[i]
        if c:
            e=tuple(e); res[e]=res.get(e,0)+c
    return {k:v for k,v in res.items() if v}
if __name__=="__main__":
    ok=True
    for N in range(2,10):
        for m in range(1,N):
            n=N-m
            Kd=dp(m,n)
            if N<=9:
                Kb=brute(m,n); assert Kb==Kd,(m,n)
            # D check: w=0,p=c=e=t,q=d=g=1 -> t*D
            Dp=spec(Kd,[0,('const',1),0,('const',1),0,('const',1),('const',0)])
            if n>=m:
                assert apply(TY,Kd)==dp(m,n+1),('TY',m,n)
            else:
                assert apply(TY,Kd)!=dp(m,n+1)
            if m>=n:
                assert apply(TX,Kd)==dp(m+1,n),('TX',m,n)
            else:
                assert apply(TX,Kd)!=dp(m+1,n)
            print(m,n,len(Kd),sum(Kd.values()),sorted(Dp.items()))
    print("all ok: brute==dp for m+n<=9; TY exact iff n>=m; TX exact iff m>=n (shapes m+n<=9 -> targets m+n<=10)")
