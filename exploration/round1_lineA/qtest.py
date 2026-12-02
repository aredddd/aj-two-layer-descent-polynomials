"""Q_{m,n}(a,b;r) = sum_k c_k(a,b) r^{k+1}/(k+1)!,  c_k=[r^k] H^h(a+r,b+r,r).
(1) verify Q_{m,n+1} = r(1+a d/dr)(1+b d/dr) Q_{m,n} exactly (n>=m);
(2) test real-rootedness in r for random real (a,b) -- all sign regimes; (3) stability test."""
from cand import *
from scan3 import taylor
from math import factorial
import sys
def Q(m,n):
    return {(i,j,k+1):F(c,factorial(k+1)) for (i,j,k),c in taylor(m,n).items()}
def op(P):
    d1=pdiff(P,2); d2=pdiff(d1,2)
    R=padd(padd(P,padd(pmulm(d1,(1,0,0)),pmulm(d1,(0,1,0)))),pmulm(d2,(1,1,0)))
    return pmulm(R,(0,0,1))
if __name__=="__main__":
    for (m,n) in [(2,2),(2,3),(2,4),(3,3),(3,4),(4,4),(1,1),(1,2),(1,3)]:
        assert op(Q(m,n))==Q(m,n+1); print("operator identity ok",(m,n),"->",(m,n+1))
    rng=random.Random(3)
    shapes=[(1,1),(2,2),(3,3),(4,4),(5,5),(6,6),(2,3),(3,4),(3,5),(2,5),(4,5),(3,2),(4,3),(4,2),(5,3),(5,4)]
    for (m,n) in shapes:
        q=Q(m,n); TR=400 if m+n<=10 else 150
        fail=None; cnt=0
        for i in range(TR):
            a=rq(rng,-6,6,16); b=rq(rng,-6,6,16)
            if i%5==0: a=F(rng.randint(-40,40),7); b=F(rng.randint(-400,400),3)
            if i%7==0: a=F(rng.randint(-40,40),700)
            if not rr_line(q,[a,b,F(0)],[F(0),F(0),F(1)]):
                cnt+=1
                if fail is None: fail=(a,b)
        st=None
        for i in range(TR):
            x=[rq(rng,-5,5) for _ in range(3)]
            e=[F(1,rng.choice([1,2,3,50,1000]))*rq(rng,0,5)+F(1,997) for v in range(3)]
            if not rr_line(q,x,e): st=(x,e); break
        print((m,n),"r-rooted fails %d/%d"%(cnt,TR),("first fail (a,b)=%s,%s"%fail if fail else ""),"| stability:", "no failure" if st is None else "FAIL x=%s e=%s"%(st[0],st[1])); sys.stdout.flush()
