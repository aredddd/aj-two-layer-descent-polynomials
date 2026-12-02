import sys,time
from collections import Counter
from ref_lib import *
import brute
NB=9
# (1) alt reading of u in Lemma 1: u marks only xy good ascents (not xx/yy ascents)
def H_alt(m,n):
    c=Counter()
    for (xxd,yxd,yyd,xxa,xyg,yya,bad,l),v in brute.data(m,n).items(): c[(xxd+yxd+yyd,xyg,bad)]+=v
    return dict(c)
print("Lemma 1 with u = only xy-good-ascents:",[(m,n,brute.lemma1(H_alt(m,n))==H_alt(m,n+1)) for (m,n) in [(1,1),(2,2),(2,3)]])
# (2) three-variable identity (exploration/round1_lineD) Phi_{m+1,n}=E_{m+1}Phi_{m,n}, Phi = r^(xxd+[last x]) sig^(yxd+[last y]) t^yyd
def Phi(m,n):
    c=Counter()
    for (xxd,yxd,yyd,xxa,xyg,yya,bad,l),v in brute.data(m,n).items():
        if bad==0: c[(xxd+1-l,yxd+l,yyd)]+=v
    return dict(c)
def E3(P,c):
    R={}
    for (a,b,e),v in P.items():
        R[(a+1,b,e)]=R.get((a+1,b,e),0)+(c-a)*v
        if a: R[(a,b,e)]=R.get((a,b,e),0)+a*v
    return {k:v for k,v in R.items() if v}
ok=[];bad=[]
for m in range(1,NB):
    for n in range(1,NB):
        if m+n+1>NB: continue
        (ok if E3(Phi(m,n),m+1)==Phi(m+1,n) else bad).append((m,n))
print("Phi_{m+1,n}=E_{m+1}Phi_{m,n}: holds exactly for m>=n:",all(m>=n for m,n in ok) and all(m<n for m,n in bad),"| holds:",ok,"| fails:",bad)
# (3) large-range consistency of both recurrences with the referee DP, and exact interlacing
NMAX=int(sys.argv[1]); t0=time.time()
def Eop(P,c):
    R={}
    for (a,b),v in P.items():
        R[(a+1,b)]=R.get((a+1,b),0)+(c-a)*v
        if a: R[(a,b)]=R.get((a,b),0)+a*v
    return {k:v for k,v in R.items() if v}
def diag(P):
    c=Counter()
    for (a,b),v in P.items(): c[a+b]+=v
    return [c.get(i,0) for i in range(max(c)+1)]
def Qop(Q):
    R={}
    for (i,j,k),v in Q.items():
        for key,co in (((i,j,k+1),1),((i+1,j,k),k),((i,j+1,k),k),((i+1,j+1,k-1),k*(k-1))):
            if co: R[key]=R.get(key,0)+co*v
    return {k:v for k,v in R.items() if v}
def DfromQ(Q):
    c=Counter()
    for (i,j,k),v in Q.items():
        if k==1: c[i]+=v
    return [c.get(i,0) for i in range(max(c)+1)]
def pmul(a,b):
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): r[i+j]+=x*y
    return r
def psub(a,b):
    n=max(len(a),len(b)); return trim([(a[i] if i<len(a) else 0)-(b[i] if i<len(b) else 0) for i in range(n)])
def strip0(p):
    k=0
    while p[k]==0: k+=1
    return p[k:],k
def interlace_strict(f,g):
    """f,g real-rooted, coprime: Wronskian f'g-fg' has no real root and |deg f-deg g|<=1"""
    W=psub(pmul(der(f),g),pmul(f,der(g)))
    return abs(len(f)-len(g))<=1 and len(sturm(pmul(f,g))[-1])==1 and n_real(W)==0
nA=nB=0; il=[]
for k in range(1,NMAX//2+1):
    Q=Q_from_H(H_tuw(k,k)); W=F_rt(k,k); prev=None
    for other in range(k,NMAX-k+1):
        if other>k: Q=Qop(Q); W=Eop(W,other)
        Dn=D_poly(k,other); Dm=D_poly(other,k)
        assert DfromQ(Q)==Dn,("A",k,other); nA+=1
        assert diag(W)==Dm,("B",other,k); nB+=1
        if prev is not None:
            # t*D_{k,other-1} vs D_{k,other}: strip common powers of t
            f,a=strip0([0]+prev); g,b=strip0(Dn)
            il.append(((k,other-1),a,b,interlace_strict(f,g)))
        prev=Dn
    print("k=%d done %.0fs"%(k,time.time()-t0),flush=True)
print("A-recurrence (Q-operator from Q_{m,m}) reproduces referee D_{m,n}: %d shapes n>=m, m+n<=%d"%(nA,NMAX))
print("B-recurrence (E-operator from F_{n,n}) reproduces referee D_{m,n}: %d shapes m>=n, m+n<=%d"%(nB,NMAX))
print("interlacing t*D_{m,n} vs D_{m,n+1} after removing powers of t (orders of t: %s): all strictly interlace: %s (%d pairs)"%(sorted(set((a,b) for _,a,b,_ in il)),all(x[3] for x in il),len(il)))
print([x for x in il if not x[3]][:5])
