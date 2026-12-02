from core import *
from hw import H_poly
from aj import D_poly
for (m,n) in [(2,2),(2,3),(3,2),(3,3),(3,4),(4,3),(4,4),(2,5),(3,5)]:
    fl=full(m,n); K=spec(fl,MAP_A,3)
    Hd=H_poly((m,n)); mine={}
    for (t,u,w),c in K.items(): mine[(t,w)]=mine.get((t,w),0)+c
    assert mine==Hd,(m,n)
    D=D_poly((m,n)); assert all(K.get((i,m+n-1-i,0),0)==D[i] for i in range(len(D)))
    print((m,n),len(fl),"maxbad",max(k[2] for k in K), "ok")
    # operator check for free max y
    if n>=m and (m,n+1) in [(2,3),(3,4),(2,4),(3,5),(2,5),(2,6)] or (m,n)==(2,4):
        pass
def T(K):
    D=padd(padd(pdiff(K,0),pdiff(K,1)),pdiff(K,2))
    return padd(padd(pmulm(K,(0,1,0)),pmulm(K,(1,0,0))),pmulm(D,(1,1,0)))
for (m,n) in [(2,2),(2,3),(2,4),(3,3),(3,4)]:
    assert T(spec(full(m,n),MAP_A,3))==spec(full(m,n+1),MAP_A,3); print("T ok",(m,n))
print(show(spec(full(2,2),MAP_A,3),"tuw")); print(show(spec(full(3,3),MAP_A,3),"tuw"))
