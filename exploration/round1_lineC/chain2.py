# Test: for n>=m, is H_{m-1},...,H_1,H_0 (H_j = chain words with exactly j bad gaps, by t^des) pairwise interlacing?
# evidence test: f+lam*g real-rooted for many rational lam of both signs (exact Sturm) ; also same for f_j(w)=d^j/dw^j H at w in [0,1]
from hw import H_poly
from fractions import Fraction as F
from rr import count_real_roots, trim
from math import factorial
import random, sys
random.seed(7)
def rr_(p):
    p=trim(p)
    if len(p)<=1: return True
    z=0
    while p[z]==0: z+=1
    a,c=count_real_roots(p[z:]); return a==c
def comb_ok(f,g):
    n=max(len(f),len(g)); f=f+[F(0)]*(n-len(f)); g=g+[F(0)]*(n-len(g))
    lams=[F(random.randint(1,400),random.randint(1,40))*s for s in (1,-1) for _ in range(12)]+[F(1,1000),F(-1,1000),F(1000),F(-1000)]
    return all(rr_([a+l*b for a,b in zip(f,g)]) for l in lams)
shapes=[(2,2),(2,3),(2,5),(3,3),(3,4),(3,5),(3,6),(4,4),(4,5),(4,6),(5,5),(5,6),(3,2),(4,3),(4,2),(5,3)]
for (m,n) in shapes:
    Hd=H_poly((m,n)); J=max(j for (_,j) in Hd)
    out=[]
    for w in [F(0),F(1,2),F(1)]:
        fs=[]
        for j in range(J+1):
            p=[F(0)]*(m+n)
            for (i,l),c in Hd.items():
                if l>=j: p[i]+=c*factorial(l)//factorial(l-j)*w**(l-j)
            fs.append(trim(p))
        rrs=all(rr_(f) for f in fs)
        adj=all(comb_ok(fs[j],[F(0)]+fs[j+1]) for j in range(J))
        allp=all(comb_ok(fs[j],[F(0)]*(i-j)+fs[i]) for j in range(J+1) for i in range(j+1,J+1))
        out.append("w=%s: each RR %s, adjacent interlace %s, all pairs %s"%(w,rrs,adj,allp))
    print((m,n),"J=%d"%J," | ".join(out),flush=True)
