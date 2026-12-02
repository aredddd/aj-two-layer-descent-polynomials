import sys, pickle
from fractions import Fraction as F
sys.path.append('..')
from rr import count_real_roots, real_rooted
from level import *
from aj import D_poly
def addx(P,k):
    r={}
    for (j,l),c in P.items():
        r[(j,l)]=r.get((j,l),0)+c*(k-l)
        if l: r[(j+1,l-1)]=r.get((j+1,l-1),0)+c*l
    return {a:b for a,b in r.items() if b}
def addy(P,k):
    r={}
    for (j,l),c in P.items():
        r[(j,l)]=r.get((j,l),0)+c*(j+l)
        r[(j,l+1)]=r.get((j,l+1),0)+c*(k-j-l)
    return {a:b for a,b in r.items() if b}
okin=True; outfail=0; outtot=0
for m in range(1,5):
    for n in range(1,5):
        for k in range(1,6):
            P=psi_labels(m,n,k)
            ex=(addx(P,k)==psi_labels(m+1,n,k)); ey=(addy(P,k)==psi_labels(m,n+1,k))
            if m>=n and not ex: okin=False
            if n>=m and not ey: okin=False
            if k>=2:
                if m<n: outtot+=1; outfail+= (not ex)
                if n<m: outtot+=1; outfail+= (not ey)
print("operators exact in their regime (m,n<=4,k<=5):",okin,"; fail outside regime for k>=2 in %d/%d cases"%(outfail,outtot))
# Taylor coefficients N_j(t) of H_{n,n}(t,t+s), interlacing tests
def Nlist(n):
    K=2*n+2; pd=psi_diag(n,K); out=[]
    for j in range(n):
        d=2*n-j
        ys=[F(sum(c for (jj,l),c in pd[k].items() if jj==j)) for k in range(K+1)]
        binom=[F(1)]
        for r in range(1,d+2): binom.append(binom[-1]*(d+2-r)/r*(-1))
        Nj=[F(0)]*(d+1)
        for q in range(d+1):
            for r in range(d+1-q): Nj[q+r]+=ys[q+1]*binom[r]
        while len(Nj)>1 and Nj[-1]==0: Nj.pop()
        out.append([int(x) for x in Nj])
    return out
def comb(f,g,lam):
    n=max(len(f),len(g)); r=[F(0)]*n
    for i,x in enumerate(f): r[i]+=x
    for i,x in enumerate(g): r[i]+=lam*x
    while len(r)>1 and r[-1]==0: r.pop()
    return r
lams=[F(a,b)*s for a in (1,2,3,5,7,11,40,300) for b in (1,3,50) for s in (1,-1)]
for n in range(2,7):
    N=Nlist(n)
    msgs=[]
    for j in range(n-1):
        f=N[j]; g=[0]+N[j+1]
        il=all(real_rooted(comb(f,g,l)) for l in lams)
        il2=all(real_rooted(comb(f,N[j+1],l)) for l in lams)
        msgs.append("j=%d: (N_j,tN_{j+1}) %s, (N_j,N_{j+1}) %s"%(j,il,il2))
    # partial alternating sums
    part=[]; acc=[F(0)]
    for j in range(n):
        acc=comb(acc,[0]*j+N[j],(-1)**j); part.append(real_rooted(acc))
    # H(t,t+s) real-rooted in t for fixed s?
    def Hs(s):
        acc=[F(0)]
        for j in range(n): acc=comb(acc,N[j],F(s)**j)
        return acc
    srr={str(s):real_rooted(Hs(s)) for s in (F(-3),F(-1),F(-1,2),F(-1,10),F(1,10),F(1,2),F(1),F(3))}
    print("n=%d common-interlacing tests (all lambda): %s | partial alternating sums real-rooted: %s | H(t,t+s) real-rooted in t for fixed s: %s"%(n," ; ".join(msgs),part,srr))
