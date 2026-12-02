"""For which real w is t -> H_{m,n}(t,1,w) real-rooted? scan w on a grid, exact."""
from cand import *
for (m,n) in SHAPES+[(5,5),(4,5),(5,4),(4,6),(2,7),(5,6)]:
    K=base(m,n)
    ws=[F(i,8) for i in range(-80,81)]+[F(i) for i in (-1000,-100,-30,30,100,1000)]
    ws.sort()
    ok=[w for w in ws if rr_line(K,[F(0),F(1),w],[F(1),F(0),F(0)])]
    # compress into intervals
    iv=[];
    for w in ws:
        g=w in ok
        if iv and iv[-1][2]==g: iv[-1][1]=w
        else: iv.append([w,w,g])
    print((m,n)," ".join("[%s,%s]:%s"%(a,b,'RR' if g else 'no') for a,b,g in iv))
