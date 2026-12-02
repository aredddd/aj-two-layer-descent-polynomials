from core import *
from math import factorial, comb
import random
SHAPES=[(2,2),(2,3),(3,2),(3,3),(3,4),(4,3),(4,4),(2,5),(3,5)]
def gammas(J):
    return {'1':[F(1)]*(J+1),'1/j!':[F(1,factorial(j)) for j in range(J+1)],'j!':[F(factorial(j)) for j in range(J+1)],
     '(-1)^j':[F((-1)**j) for j in range(J+1)],'1/C(J,j)':[F(1,comb(J,j)) for j in range(J+1)],
     '1/j!^2':[F(1,factorial(j)**2) for j in range(J+1)],'(-1)^j/j!':[F((-1)**j,factorial(j)) for j in range(J+1)],
     '(-1)^j j!':[F((-1)**j*factorial(j)) for j in range(J+1)]}
def base(m,n,conv='A',biv=False):
    mp={('A',False):MAP_A,('B',False):MAP_B,('A',True):MAP_A4,('B',True):MAP_B4}[(conv,biv)]
    return spec(full(m,n),mp,4 if biv else 3)
def regrade(K,g):
    return {k:c*g[k[-1]] for k,c in K.items() if g[k[-1]]}
def marked(K):
    """w -> 1+v"""
    out={}
    for k,c in K.items():
        j=k[-1]
        for i in range(j+1):
            kk=k[:-1]+(i,); out[kk]=out.get(kk,0)+c*comb(j,i)
    return out
def candidates(m,n,conv='A',biv=False):
    K=base(m,n,conv,biv); J=max(k[-1] for k in K)
    d={nm:regrade(K,g) for nm,g in gammas(J).items()}
    d['marked w->1+v']=marked(K)
    d['marked w->1-v']=regrade(marked(K),[F((-1)**j) for j in range(J+1)])
    return d
def rq(rng,lo,hi,den=8): return F(rng.randint(lo*den,hi*den),den)
def hyp_test(K,e,rng,trials=25,nv=3):
    """returns None if passes else failing x"""
    for _ in range(trials):
        x=[rq(rng,-5,5) for _ in range(nv)]
        if not rr_line(K,x,e): return x
    return None
