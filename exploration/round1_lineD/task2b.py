from core import *
for (m,n) in [(2,2),(3,3),(4,4),(2,4),(4,2),(3,5),(5,3),(5,5),(6,6),(4,6),(6,4)]:
    P=F2(m,n)
    ds=max(a for a,b in P); dt=max(b for a,b in P)
    f=[[P.get((i,j),0) for i in range(ds+1)] for j in range(dt+1)]   # f[j] = coeff of t^j, poly in s
    g=[[P.get((i,j),0) for j in range(dt+1)] for i in range(ds+1)]
    def info(L):
        out=[]
        for p in L:
            nz=[k for k,c in enumerate(p) if c]
            if not nz: out.append("[0]"); continue
            r,d=count_real_roots(p[nz[0]:nz[-1]+1]) if nz[-1]>nz[0] else (0,0)
            out.append("[%d..%d]%s"%(nz[0],nz[-1],"" if r==d else "NOTRR"))
        return " ".join(out)
    print((m,n),"degS",ds,"degT",dt)
    print("   f_j(s) support ranges:",info(f))
    print("   g_i(t) support ranges:",info(g))
    if m+n<=7:
        for j,p in enumerate(f): print("     f_%d ="%j,p)
    print("   corner coeffs: [s^min t^0]..", f[0], " top t:", f[dt])
