import sys
from certify import *
from core2 import G4
def Phi(m,n):
    g,_=G4(m,n); P={}
    for (a,b,c,e),v in g.items():
        k=(a+(1-e),b+e,c); P[k]=P.get(k,0)+v
    return P
def Theta_over_t(m,n):
    P={}
    for (a,b,c),v in Phi(m,n).items():
        assert b>=1
        k=(a,b+c-1); P[k]=P.get(k,0)+v
    return P
if __name__=="__main__":
    for n in range(1,int(sys.argv[1])+1):
        certify(Theta_over_t(n,n),label="Theta_{%d,%d}(r,t)/t"%(n,n))
