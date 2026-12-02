from hl import *
from stab import *
from stab2 import mv
from closed import spec
from ref_lib import real_rooted, n_real
import gen, random
from lib import interlace
# (1) reproduce per-level failure with the fancy sampler
for seed in range(6):
    rng=random.Random(1000+seed)
    for n,k in ((3,4),(4,4),(3,5)):
        P=mv(n,k,'bR'); nv=len(next(iter(P)))
        for _ in range(500):
            A=[Fr(rng.randint(-30,30),rng.randint(1,6)) for _ in range(nv)]
            B=[Fr(rng.randint(1,9),rng.randint(1,9))**rng.choice((1,1,3)) for _ in range(nv)]
            p=line(P,A,B)
            if not real_rooted(p):
                print("FAIL per-level (n,k)=",(n,k),"A=",[str(x) for x in A],"B=",[str(x) for x in B],"deg",len(trim(p))-1,"real roots",n_real(p)); break
print("per-level search done")
# (2) all-pairs interlacing inside the family {p_n(k,.)}_k and across n ; same for mirror
def sgnW(p,q):
    """sign of Wronskian p q' - p' q at a generic point (0) if interlacing"""
    from ref_lib import der, ev
    x=Fr(1,97); return (ev(p,x)*ev(der(q),x)-ev(der(p),x)*ev(q,x))>0
for n in range(2,11):
    p=level_poly(gen.F(n,n),0,n); q=level_poly(gen.F(n+1,n+1),0,n+1)
    ks=list(range(0,9))+[15,40]
    allp=all(interlace(spec(p,0,a),spec(p,0,b)) for i,a in enumerate(ks) for b in ks[i+1:])
    cross=all(interlace(spec(p,0,a),spec(q,0,b)) for a in ks for b in ks)
    diag=all(interlace(spec(p,0,a),spec(q,0,a)) for a in ks+[Fr(1,2),Fr(5,3)])
    Pm=level_poly(gen.F(n,n),1,n+1); Qm=level_poly(gen.F(n+1,n+1),1,n+2)
    ls=list(range(0,9))+[15,40]
    allm=all(interlace(spec(Pm,0,a),spec(Pm,0,b)) for i,a in enumerate(ls) for b in ls[i+1:])
    diagm=all(interlace(spec(Pm,0,a),spec(Qm,0,a)) for a in ls)
    crossm=all(interlace(spec(Pm,0,a),spec(Qm,0,b)) for a in ls for b in ls)
    print("n=%2d: {p_n(k,.)} pairwise interlacing: %s ; p_n(k,.) vs p_{n+1}(k,.): %s ; p_n(j,.) vs p_{n+1}(k,.) all j,k: %s || mirror P_n(L,.): pairwise %s ; n vs n+1 same L: %s ; all L,L': %s"%(n,allp,diag,cross,allm,diagm,crossm),flush=True)
