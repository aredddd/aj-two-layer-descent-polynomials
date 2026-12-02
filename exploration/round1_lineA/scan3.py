"""Regrade the Taylor expansion along e=(1,1,1): K^g(a,b,r)=sum_k g_k c_k(a,b) r^k, c_k=[r^k]H(a+r,b+r,r). Scan hyperbolic directions."""
from cand import *
from scan2 import dirs,is_hyp
from math import comb,factorial
import sys
def taylor(m,n):
    K=base(m,n); out={}
    for (i,j,l),c in K.items():
        for a in range(i+1):
            for b in range(j+1):
                k=(i-a,j-b,a+b+l); out[k]=out.get(k,0)+c*comb(i,a)*comb(j,b)
    return out
def G(d):
    return {'k!':[F(factorial(k)) for k in range(d+1)],'1/k!':[F(1,factorial(k)) for k in range(d+1)],
     '1/C(d,k)':[F(1,comb(d,k)) for k in range(d+1)],'C(d,k)':[F(comb(d,k)) for k in range(d+1)],
     '(d-k)!':[F(factorial(d-k)) for k in range(d+1)],'1/(d-k)!':[F(1,factorial(d-k)) for k in range(d+1)],
     '1/k!^2':[F(1,factorial(k)**2) for k in range(d+1)],'1/(k!(d-k)!)^2~C(d,k)^2':[F(comb(d,k)**2) for k in range(d+1)],
     '1/(k+1)':[F(1,k+1) for k in range(d+1)],'1/(k+1)!':[F(1,factorial(k+1)) for k in range(d+1)]}
if __name__=="__main__":
    DS=dirs()
    for (m,n) in SHAPES:
        Tm=taylor(m,n); d=m+n-1
        for nm,g in G(d).items():
            if len(sys.argv)>1 and nm not in sys.argv[1:]: continue
            K=regrade(Tm,g)
            good=[e for e in DS if is_hyp(K,e)]
            good=[e for e in good if is_hyp(K,e,True)]
            pos=[e for e in good if all(x>0 for x in e)]
            print((m,n),nm,len(good),"positive:",len(pos),[",".join(str(x) for x in e) for e in good][:8]); sys.stdout.flush()
