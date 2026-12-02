"""Conjecture H-diag: same-level interlacing across the diagonal step, both half-level models, several normalisations."""
from hl import *
from closed import spec
import gen
from lib import interlace
from ref_lib import real_rooted
for n in range(1,13):
    F0=gen.F(n,n); F1=gen.F(n+1,n+1); res=[]
    for a in (0,1):                       # extra power of (1-r) resp (1-t)
        p=level_poly(F0,0,n+a); q=level_poly(F1,0,n+1+a)
        ks=list(range(0,13))+[25,100,Fr(1,2),Fr(7,3)]
        res.append(all(real_rooted(spec(p,0,k)) and interlace(spec(p,0,k),spec(q,0,k)) for k in ks))
        res.append(all(interlace(spec(p,0,k),spec(p,0,k+1)) for k in range(12)))
    for a in (0,1):
        p=level_poly(F0,1,n+a); q=level_poly(F1,1,n+1+a)
        ls=list(range(0,13))+[25,100]
        res.append(all(real_rooted(spec(p,0,l)) and interlace(spec(p,0,l),spec(q,0,l)) for l in ls))
        res.append(all(interlace(spec(p,0,l),spec(p,0,l+1)) for l in range(12)))
    print("n=%2d->%2d  x-levels [(1-r)^n: diag,consec | (1-r)^(n+1): diag,consec] y-levels [(1-t)^n | (1-t)^(n+1)] :"%(n,n+1),res,flush=True)
