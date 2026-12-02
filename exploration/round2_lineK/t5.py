from t4 import *
from itertools import permutations, product
# 4. (pi,phi) model for G_n
def Gmodel(n):
    out=[0]*n
    for pi in permutations(range(1,n+1)):
        ch=[[c2 for c2 in range(c+1) if pi[c2]>=pi[c]] for c in range(n)]   # phi(c) in {c} U left-larger positions
        desc=[c>=1 and pi[c-1]>pi[c] for c in range(n)]
        for phi in product(*ch):
            im=set(phi)
            out[sum(1 for c in range(1,n) if c in im or desc[c])]+=1
    return out
for n in range(1,7):
    Fd=gen.F(n,n); print("n=%d (pi,phi) model == F_n(0,t):"%n, Gmodel(n)==[Fd.get((0,j),0) for j in range(n)])
# 1. negative k real-rootedness: scan k=-j/20
for n in range(3,10):
    p=P(n); bad=[]
    for j in range(1,81):
        k=Fr(-j,20)
        if not real_rooted(strip0(at_k(p,k))): bad.append(k)
    # compress to intervals
    iv=[];
    for k in bad:
        if iv and iv[-1][1]-k==Fr(1,20): iv[-1][1]=k
        else: iv.append([k,k])
    print("n=%d non-real-rooted k in (grid 1/20, -4<=k<0):"%n,[(str(a),str(b)) for a,b in iv])
# 2. minimal integer counterexamples
def first(name,gen_):
    for lab,f,g,want in gen_:
        r=rel(f,g)
        if r!=want: print("  %s: first failure at %s (got %s)"%(name,lab,r)); return
    print("  %s: no failure in range"%name)
first("p_n(k+d)<<p_n(k), integers d>=1,k>=0 (n<=9,k<=8,d<=8)",(((n,k,d),at_k(P(n),k+d),at_k(P(n),k),'<<') for n in range(2,10) for d in range(1,9) for k in range(0,9)))
first("p_n(k)<<p_{n+1}(k-1), k>=1",(((n,k),at_k(P(n),k),at_k(P(n+1),k-1),'<<') for n in range(2,10) for k in range(1,9)))
first("p_n(k)<<p_{n+1}(k+1)",(((n,k),at_k(P(n),k),at_k(P(n+1),k+1),'<<') for n in range(2,10) for k in range(0,9)))
first("p_n(k+1)<<p_{n+1}(k)",(((n,k),at_k(P(n),k+1),at_k(P(n+1),k),'<<') for n in range(2,10) for k in range(0,9)))
first("p_n(k)<<p_{n+2}(k)",(((n,k),at_k(P(n),k),at_k(P(n+2),k),'<<') for n in range(2,10) for k in range(0,9)))
first("p_{n+1}(k+1)<<p_n(k)  ",(((n,k),at_k(P(n+1),k+1),at_k(P(n),k),'<<') for n in range(2,10) for k in range(0,9)))
