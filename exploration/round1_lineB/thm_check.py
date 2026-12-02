"""Sanity check of the theorem's conclusion: W_m(t,t) real-rooted (exact Sturm) for n<=6, n<=m<=22; and D_{m,n} << D_{m+1,n}."""
import plfast
from wflow import Fdiag,E,diag
from pl import real_rooted,relation
for n in range(1,7):
    W=Fdiag(n); prev=None; res=[]; il=[]
    for m in range(n,23):
        if m>n: W=E(W,m)
        p=diag(W); res.append(real_rooted(p))
        if prev is not None: il.append(relation(prev,p))
        prev=p
    print(flush=True,*['n=%d m=%d..22 all real-rooted:'%(n,n),all(res),' D_m vs D_{m+1}:',set(il)])
