"""r=0 slice via insertion of the smallest pair (x_0,y_0). State: (f0, types) f0 = X_0 nonempty; types tuple over gaps 1..n in {N,D,A}.
N: gap has x's (yx descent); D: empty gap, yy descent; A: empty, ascent or end.  des = #N+#D.
PROVED bijection (see report): x_0 goes to the start of gap j (0..n); y_0 right after x_0, or at the start of gap i>j."""
from kl import *
def step(state):
    """yield (newstate, j, i_rel, ddes) ; i_rel=0 for adjacent, else i-j"""
    f0,ty=state; n=len(ty)
    for j in range(n+1):
        # x_0 into gap j
        if j==0: d1=0; f0a=True; tya=ty; restne=f0
        else:
            T=ty[j-1]; d1=1 if T=='A' else 0; f0a=f0; tya=ty[:j-1]+('N',)+ty[j:]; restne=(T=='N')
        # adjacent y_0
        if j==0:
            ns=(True, (('N' if restne else 'A'),)+ty); 
        else:
            ns=(f0, ty[:j-1]+('N',('N' if restne else 'A'))+ty[j:])
        yield ns,j,0,d1+(1 if restne else 0)
        for i in range(j+1,n+1):
            T=tya[i-1]
            d2=0 if T=='D' else 1
            new=('D',('N' if T=='N' else 'A'))
            yield (f0a,tya[:i-1]+new+tya[i:]),j,i-j,d1+d2
def levels(N):
    cur={(False,()):{0:1}}   # n=0
    out=[]
    for n in range(N):
        nxt={}; ref={}
        for st,pol in cur.items():
            for ns,j,i,d in step(st):
                tg=nxt.setdefault(ns,{})
                rg=ref.setdefault((j,i),{})
                for e,c in pol.items():
                    tg[e+d]=tg.get(e+d,0)+c; rg[e+d]=rg.get(e+d,0)+c
        cur=nxt; out.append((cur,ref))
    return out
def tot(d):
    o={}
    for pol in d.values():
        for e,c in pol.items(): o[e]=o.get(e,0)+c
    return [o.get(i,0) for i in range(max(o)+1)]
if __name__=="__main__":
    L=levels(9)
    for n,(cur,ref) in enumerate(L,1):
        g=tot(cur); Fd=gen.F(n,n); g2=[Fd.get((0,j),0) for j in range(len(g))]
        print(n,g,g==g2[:len(g)] and not any(Fd.get((0,j),0) for j in range(len(g),n+2)),len(cur))
    import pickle; pickle.dump([r for c,r in L],open('g0ref.pkl','wb'))
    for n in (3,4):
        ref=L[n-1][1]
        for key in sorted(ref): print(n,key,[ref[key].get(e,0) for e in range(n)])
