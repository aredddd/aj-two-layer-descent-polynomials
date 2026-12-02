"""Quadratic model: P(1,r,s)=A+B r+C s+E r^2+F r s+H s^2 (M=2).  C_r: for all mu,lam>=0, q(s)=P(1,mu+lam s,s) real-rooted.
D P = (2A+B)+(B+2E) r+(2C+F) s+F r s+2H s^2.  Search for C_r-polys whose image violates C_r."""
import random
from fractions import Fraction as Fr
rng=random.Random(1)
grid=[Fr(0)]+[Fr(a,b) for b in (1,3,20,300) for a in (1,2,5,13,60)]
grid=sorted(set(grid))
def disc_min(c):
    A,B,C,E,F,H=c
    worst=None
    for mu in grid:
        for lam in grid:
            c0=A+B*mu+E*mu*mu; c1=B*lam+C+2*E*mu*lam+F*mu; c2=E*lam*lam+F*lam+H
            if c2==0: continue
            d=c1*c1-4*c0*c2
            if d<0: return (d,mu,lam)
    return None
def image(c):
    A,B,C,E,F,H=c
    return (2*A+B,B+2*E,2*C+F,0,F,2*H)
for positive in (True,False):
    good=0;bad=0
    for it in range(40000):
        if positive: c=tuple(rng.randint(0,9) for _ in range(6))
        else: c=tuple(rng.randint(-9,9) for _ in range(6))
        if disc_min(c): continue
        good+=1
        v=disc_min(image(c))
        if v:
            bad+=1
            if bad<=3: print("positive" if positive else "signed","P coeffs (A,B,C,E,F,H)=",c,"has C_r on grid; D P =",image(c),"violates at (disc,mu,lam)=",v)
    print("positive=%s: C_r samples %d, counterexamples %d"%(positive,good,bad),flush=True)
