# Is the homogenized H_{m,m}(t,w,a) hyperbolic in a direction compatible with (t,a)>0, w=0 ?  (2,2) analytic: no.
# Numerical side-check: real-rootedness in t of H_{m,n}(t,w) for fixed w>=0 on shapes with n>=m and m>n.
from hw import H_poly
from fractions import Fraction as F
from rr import count_real_roots, trim
for (m,n) in [(2,2),(2,3),(3,3),(3,4),(3,5),(4,4),(4,5),(3,2),(4,2),(4,3)]:
    Hd=H_poly((m,n)); fails=[]
    for w in [F(i,20) for i in range(0,21)]+[F(3,2),F(2),F(3),F(4),F(5),F(8)]:
        p=[F(0)]*(m+n)
        for (i,j),c in Hd.items(): p[i]+=c*w**j
        p=trim(p); z=0
        while p[z]==0: z+=1
        a,c=count_real_roots(p[z:])
        if a!=c: fails.append(str(w))
    print((m,n),"H(t,w) not real-rooted in t at w in",fails)
