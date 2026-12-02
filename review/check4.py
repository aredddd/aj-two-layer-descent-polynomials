# float grid (sanity only): Wronskian sign for "add y" steps with m>n
import io,contextlib
with contextlib.redirect_stdout(io.StringIO()):
    import check as C, check2 as K
xs=[-(1.01**i)*1e-4 for i in range(0,2300)]+[i/100 for i in range(0,300)]
def mx(w): 
    sc=max(abs(c) for c in w); return max(K.ev(w,x)/(sc*max(1,abs(x))**(len(w)-1)) for x in xs)
for (m,n) in [(2,1),(3,1),(4,1),(5,1),(3,2),(4,2),(5,2),(4,3)]:
    f=C.D(m,n); g=C.D(m,n+1)
    print((m,n),"->",(m,n+1),"max scaled W[D,D+]: %.2e"%mx(K.wr(f,g)),"max scaled W[D+,tD]: %.2e"%mx(K.wr(g,[0]+f)))
