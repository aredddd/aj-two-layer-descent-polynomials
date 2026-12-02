"""Joint fit: p_{n+1}(t) = sum_{a<=K} sum_{j<=a+dj} sum_{e<=dn} c[a,j,e] n^e t^j d^a p_n(t). mod p then rational reconstruction."""
from lib import *
P1=(1<<61)-1
def rref_mod(rows,ncol,p=P1):
    r=0; piv=[]
    for c in range(ncol):
        pr=next((i for i in range(r,len(rows)) if rows[i][c]),None)
        if pr is None: continue
        rows[r],rows[pr]=rows[pr],rows[r]
        inv=pow(rows[r][c],p-2,p); rows[r]=[x*inv%p for x in rows[r]]
        rr=rows[r]
        for i in range(len(rows)):
            if i!=r and rows[i][c]:
                f=rows[i][c]; rows[i]=[(x-f*y)%p for x,y in zip(rows[i],rr)]
        piv.append(c); r+=1
    return rows,piv
def ratrec(a,p=P1):
    # rational reconstruction
    r0,r1=p,a%p; s0,s1=0,1
    B=1<<29
    while r1>B:
        q=r0//r1; r0,r1=r1,r0-q*r1; s0,s1=s1,s0-q*s1
    return Fr(r1,s1) if s1 else None
def dk(p,a):
    for _ in range(a): p=[i*p[i] for i in range(1,len(p))] or [0]
    return p
def fit(seq,K,dj,dn,hold=1,verbose=True,lab=""):
    """seq: dict n->coeff list. Uses all n with n,n+1 in seq; last `hold` transitions held out."""
    ns=sorted(n for n in seq if n+1 in seq)
    train=ns[:-hold] if hold else ns
    unk=[(a,j,e) for a in range(K+1) for j in range(a+dj+1) for e in range(dn+1)]
    def eqs(n):
        out=[]
        tgt=seq[n+1]; L=len(tgt)+K+2
        colpoly=[]
        for (a,j,e) in unk:
            d=dk(seq[n],a); colpoly.append(([0]*j+[x*n**e for x in d]))
        L=max([len(tgt)]+[len(c) for c in colpoly])
        for i in range(L):
            out.append([ (c[i] if i<len(c) else 0)%P1 for c in colpoly]+[(tgt[i] if i<len(tgt) else 0)%P1])
        return out
    rows=[r for n in train for r in eqs(n)]
    neq=len(rows)
    rows,piv=rref_mod(rows,len(unk))
    cons=all(not r[-1] for r in rows[len(piv):])
    if verbose: print("%s K=%d dj=%d dn=%d unknowns=%d eqs=%d rank=%d consistent=%s"%(lab,K,dj,dn,len(unk),neq,len(piv),cons),flush=True)
    if not cons: return None
    sol={}
    for r,c in zip(rows,piv): sol[unk[c]]=r[-1]
    free=[u for i,u in enumerate(unk) if i not in piv]
    # validate on held-out (with free vars = 0)
    ok=True
    for n in ns[len(train):]:
        for row in eqs(n):
            s=sum(row[unk.index(u)]*v for u,v in sol.items())%P1
            if s!=row[-1]: ok=False
    if verbose: print("   free=%d heldout ok=%s"%(len(free),ok))
    if ok and verbose:
        print("   ",{u:str(ratrec(v)) for u,v in sol.items() if v})
    return sol if ok else None
if __name__=="__main__":
    Fs={n:gen.F(n,n) for n in range(1,14)}
    f0={n:[Fs[n].get((0,j),0) for j in range(n)] for n in Fs}
    for K in (1,2,3):
        for dn in (1,2):
            fit(f0,K,1,dn,lab="F_n(0,t)")
