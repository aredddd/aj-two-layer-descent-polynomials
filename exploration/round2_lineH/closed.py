from hl import *
import gen
def coefpolys(pol,inner):
    """pol dict {(e,o)}; group by o (inner=False) -> list in e ; or by e"""
    d={}
    for (e,o),c in pol.items():
        a,b=(o,e) if not inner else (e,o)
        d.setdefault(a,{})[b]=c
    return {a:[v.get(i,Fr(0)) for i in range(max(v)+1)] for a,v in sorted(d.items())}
def spec(pol,which,val):
    """which=0: set level var =val -> poly in other; which=1: set other var = val -> poly in level var"""
    o={}
    for (e,ot),c in pol.items():
        if which==0: o[ot]=o.get(ot,0)+c*Fr(val)**e
        else: o[e]=o.get(e,0)+c*Fr(val)**ot
    return [o.get(i,Fr(0)) for i in range(max(o)+1)] if o else []
def lcmden(p):
    from math import lcm
    return lcm(*[Fr(x).denominator for x in p]) if p else 1
if __name__=="__main__":
    N=int(sys.argv[1]) if len(sys.argv)>1 else 8
    for n in range(2,N+1):
        P=gen.F(n,n)
        print("="*30,"n =",n)
        p=level_poly(P,0,n)        # x-levels: {(k-exp, t-exp)}
        print("-- p_n(k,t)=[r^k]F/(1-r)^n ; coefficient of t^j as poly in k (times (n-1)!):")
        for j,q in coefpolys(p,False).items(): print("   t^%d:"%j, fmt_fac([x*factorial(n-1) for x in q],'k'))
        print("-- coefficient of k^i as poly in t (times (n-1)!):")
        for i,q in coefpolys(p,True).items(): print("   k^%d:"%i, fmt_fac([x*factorial(n-1) for x in q],'t'))
        for tv in (1,-1):
            print("   p_n(k,t=%d)*(n-1)!: "%tv, fmt_fac([x*factorial(n-1) for x in spec(p,1,tv)],'k'))
        for kv in (0,-1,-2,-n,-n-1, Fr(-1,2), Fr(-n,2)):
            print("   p_n(k=%s,t): "%kv, fmt_fac(spec(p,0,kv),'t'))
        Pm=level_poly(P,1,n+1)      # y-levels: {(l-exp, r-exp)} ; l = L-1
        # shift to L = l+1
        PL={}
        for (e,o),c in Pm.items():
            for a in range(e+1):
                PL[(a,o)]=PL.get((a,o),0)+c*comb(e,a)*(-1)**(e-a)
        PL={k:v for k,v in PL.items() if v}
        print("-- mirror P_n(L,r)=[t^(L-1)]F/(1-t)^(n+1) ; coefficient of r^i as poly in L (times n!):")
        for j,q in coefpolys(PL,False).items(): print("   r^%d:"%j, fmt_fac([x*factorial(n) for x in q],'L'))
        print("-- coefficient of L^i as poly in r (times n!):")
        for i,q in coefpolys(PL,True).items(): print("   L^%d:"%i, fmt_fac([x*factorial(n) for x in q],'r'))
        for rv in (0,1,-1):
            print("   P_n(L,r=%d)*n!: "%rv, fmt_fac([x*factorial(n) for x in spec(PL,1,rv)],'L'))
        for Lv in (1,-1,-2,-n,-n-1):
            print("   P_n(L=%s,r): "%Lv, fmt_fac(spec(PL,0,Lv),'r'))
