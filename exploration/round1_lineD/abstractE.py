"""Check Phi_{m+1,n}=E_{m+1}Phi_{m,n} (m>=n), and search for an abstract counterexample to
'E_m preserves cone-stability' among P=a+b r+c sig+d r sig (+ e t + f r t)."""
import random
from show import Phi
from core import *
from elib import E
if __name__=="__main__":
    ok=True
    for n in range(1,5):
        for m in range(n,6):
            ok&= (E(Phi(m,n),m+1)==Phi(m+1,n))
    print("Phi_{m+1,n}=E_{m+1}Phi_{m,n} for 1<=n<=4, n<=m<=5:",ok)
    print("fails for m<n (expected):",[(m,n) for n in range(2,5) for m in range(1,n) if E(Phi(m,n),m+1)!=Phi(m+1,n)])
    # (an earlier random search that lived here used a sampler that never hit alpha=beta=0 and produced
    #  spurious "counterexamples"; it is superseded by abstractE2.py / abstractE3.py / quadsearch.py)
