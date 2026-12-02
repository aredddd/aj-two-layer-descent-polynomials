"""per-k fits: target G_{k+1} in span{ t^j * S } for sources S (name, poly, maxj)"""
from gk import *
from fit1 import rref_mod,P1,ratrec
def der(p,a=1):
    for _ in range(a): p=[i*c for i,c in enumerate(p)][1:] or [0]
    return p
def perk(target,srcs):
    cols=[];names=[]
    for nm,S,mj in srcs:
        for j in range(mj+1):
            cols.append([0]*j+list(S)); names.append((nm,j))
    L=max([len(target)]+[len(c) for c in cols])
    rows=[[ (c[i] if i<len(c) else 0)%P1 for c in cols]+[(target[i] if i<len(target) else 0)%P1] for i in range(L)]
    rows,piv=rref_mod(rows,len(cols))
    cons=all(not r[-1] for r in rows[len(piv):])
    sol=None
    if cons and len(piv)==len(cols):
        sol={names[c]:ratrec(r[-1]) for r,c in zip(rows,piv)}
    return cons,len(piv),len(cols),L,sol
if __name__=="__main__":
    G=Gk(); S={k:[int(c) for c in G[k]] for k in range(1,15)}
    specs={
     "A2*G_k + B4*G_{k-1}": lambda k:[("G_k",S[k],2),("G_{k-1}",S[k-1],4)],
     "A2*G_k + B3*G_k'": lambda k:[("G_k",S[k],2),("G_k'",der(S[k]),3)],
     "A2*G_k + B3*G_k' + C4*G_k''": lambda k:[("G_k",S[k],2),("G_k'",der(S[k]),3),("G_k''",der(S[k],2),4)],
     "A2*G_k + B3*G_k' + C4*G_{k-1}": lambda k:[("G_k",S[k],2),("G_k'",der(S[k]),3),("G_{k-1}",S[k-1],4)],
     "A2 G_k + B3 G_k' + C4 G_{k-1} + D5 G_{k-1}' + E6 G_{k-2}": lambda k:[("G_k",S[k],2),("G_k'",der(S[k]),3),("G_{k-1}",S[k-1],4),("G_{k-1}'",der(S[k-1]),5),("G_{k-2}",S[k-2],6)],
    }
    for nm,f in specs.items():
        print(nm)
        for k in range(5,14):
            c,r,n,L,sol=perk(S[k+1],f(k))
            print("   k=%d consistent=%s rank=%d unknowns=%d eqs=%d"%(k,c,r,n,L), ({str(a):str(b) for a,b in sol.items()} if sol and n<=12 else ""))
