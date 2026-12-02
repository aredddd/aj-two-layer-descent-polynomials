from fractions import Fraction as F
from verify import words,des
from collections import Counter
from rr import count_real_roots
from pl import pmul,padd
m,n=3,2
Fx=Counter();Fy=Counter()
for w in words(m,n):
    rd=sum(1 for a,b in zip(w,w[1:]) if a>b and a<m); od=des(w)-rd
    (Fx if w[-1]<m else Fy)[(rd,od)]+=1
print('Fx',dict(Fx)); print('Fy',dict(Fy))
def line(mono,a1,b1,a2,b2):
    tot=[F(0)]
    for (i,j),c in mono.items():
        term=[F(c)]
        for _ in range(i): term=pmul(term,[a1,b1])
        for _ in range(j): term=pmul(term,[a2,b2])
        tot=padd(tot,term)
    return tot
tot=Fx+Fy
p=line(tot,F(1,8),F(1,4683),F(40),F(11,8))
print('F(r,t) on line r=1/8+s/4683, t=40+11s/8:',p,count_real_roots(p))
# simpler witness: search small lines
import itertools
for a1 in [F(k,4) for k in range(-8,9)]:
  for a2 in [F(k) for k in range(-3,50,3)]:
    for b1 in [F(1,1000),F(1,10),F(1)]:
        p=line(tot,a1,b1,a2,F(1))
        r,d=count_real_roots(p)
        if r!=d: print('fail',a1,b1,a2,1,p,(r,d)); break
