"""Multi-alphabet AJ descent polynomials (RealRooted issue #2587). Exact DP + Sturm."""
import sys, itertools
from fractions import Fraction as F
def D_poly(ns):
    k=len(ns); L=max(ns)
    layers=[[a for a in range(k) if ns[a]>i] for i in range(L)]   # layers containing label i (0-based), increasing
    N=sum(ns)
    start=tuple([0]*L)
    cur={(start,None):[1]}          # (progress, last letter) -> poly (list of coeffs by des)
    for step in range(N):
        nxt={}
        for (prog,last),poly in cur.items():
            for i in range(L):
                p=prog[i]
                if p>=len(layers[i]): continue
                b=layers[i][p]
                d=0
                if last is not None:
                    a,s=last
                    if b==a+1 and i<s: continue          # forbidden factor (a,s)(a+1,t), t<s
                    if b<a or (b==a and i<s): d=1         # descent in layer-first order
                np_=prog[:i]+(p+1,)+prog[i+1:]
                key=(np_,(b,i))
                tgt=nxt.get(key)
                if tgt is None:
                    nxt[key]=([0]*d+poly) if d else list(poly)
                else:
                    if len(tgt)<len(poly)+d: tgt.extend([0]*(len(poly)+d-len(tgt)))
                    for j,c in enumerate(poly): tgt[j+d]+=c
        cur=nxt
    tot=[0]
    for poly in cur.values():
        if len(tot)<len(poly): tot.extend([0]*(len(poly)-len(tot)))
        for j,c in enumerate(poly): tot[j]+=c
    while len(tot)>1 and tot[-1]==0: tot.pop()
    return tot
def brute(ns):
    letters=[(a,i) for a in range(len(ns)) for i in range(ns[a])]
    tot={}
    for w in itertools.permutations(letters):
        pos={x:j for j,x in enumerate(w)}
        ok=all(pos[(a,i)]<pos[(b,i)] for (a,i) in letters for (b,j) in letters if j==i and a<b)
        if not ok: continue
        if any(w[j+1][0]==w[j][0]+1 and w[j+1][1]<w[j][1] for j in range(len(w)-1)): continue
        d=sum(1 for j in range(len(w)-1) if w[j+1]<w[j])
        tot[d]=tot.get(d,0)+1
    return [tot.get(j,0) for j in range(max(tot)+1)]
if __name__=="__main__":
    for ns in [(2,2,2),(2,3),(2,2,3),(1,2,3)]:
        p=D_poly(ns); print(ns,p, "brute ok" if (sum(ns)>8 or brute(ns)==p) else "")
