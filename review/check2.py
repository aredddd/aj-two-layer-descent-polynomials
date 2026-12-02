# Independent sanity checks of the seeds with my own Sturm (Fractions), brute-force inputs from check.py definitions.
import io,contextlib
with contextlib.redirect_stdout(io.StringIO()):
    import check as C
from fractions import Fraction as Fr
from math import factorial, comb
import cmath
def trim(p):
    p=list(p)
    while len(p)>1 and p[-1]==0: p.pop()
    return p
def rem(a,b):
    a=[Fr(x) for x in a]; b=trim(b)
    while len(a)>=len(b) and any(a):
        c=a[-1]/b[-1]; s=len(a)-len(b)
        for i,x in enumerate(b): a[i+s]-=c*x
        a.pop()
        if not a: a=[Fr(0)]
    return trim(a)
def nreal(p):  # distinct real roots
    p=trim([Fr(x) for x in p]); seq=[p,trim([i*p[i] for i in range(1,len(p))] or [Fr(0)])]
    while any(seq[-1]) and len(seq[-1])>1:
        r=rem(seq[-2],seq[-1])
        if not any(r): break
        seq.append([-x for x in r])
    if not any(seq[-1]): seq.pop()
    def var(s):
        s=[x for x in s if x]; return sum(1 for a,b in zip(s,s[1:]) if (a>0)!=(b>0))
    return var([q[-1]*(-1)**(len(q)-1) for q in seq])-var([q[-1] for q in seq]), len(seq[-1])-1
def rr(p):
    k,g=nreal(p); return k==len(trim(p))-1-g
assert rr([-1,0,1]) and not rr([1,0,1]) and rr([0,0,1,2,1]) and not rr([1,1,1,1]) and rr([1,2,1])
S=[Fr(a,b) for a in range(-60,61) for b in (1,2,3,7)]+[Fr(10**k*s) for k in (3,6) for s in (1,-1)]
# seed A: Q_{m,m}(a,b,r) for assorted real (a,b) incl. b<=0
for m in (1,2,3,4):
    q=C.Q(C.H(m,m)); bad=0
    def poly(a,b):
        p=[Fr(0)]*(2*m+1)
        for (i,j,k),c in q.items(): p[k]+=c*Fr(a)**i*Fr(b)**j
        return p
    for s in S:
        for b in (1,-1,0,Fr(-5,3)):
            if not rr(poly(s,b)): bad+=1
    print("seed A m=%d: Q(a,b,.) real-rooted at %d sample (a,b) with b in {1,-1,0,-5/3}: failures=%d"%(m,4*len(S),bad))
# seed B: P(a+u,u)
def slice_(P,a):
    d=max(i+j for i,j in P); p=[Fr(0)]*(d+1)
    for (i,j),c in P.items():
        for k in range(i+1): p[k+j]+=c*comb(i,k)*Fr(a)**(i-k)
    return p
for n in (2,3,4):
    P=C.F(n,n); bad=[a for a in S if not rr(slice_(P,a))]
    print("seed B n=%d: F(a+u,u) real-rooted at %d samples: failures=%d; total degree %d; P_h(1,1,0)=%d"%(n,len(S),len(bad),max(i+j for i,j in P),sum(c for (i,j),c in P.items() if i+j==max(i+j for i,j in P))))
P32=C.F(3,2); bad=[a for a in S if not rr(slice_(P32,a))]
print("plain F_{3,2}: slices not real-rooted at %d of %d samples, e.g. a=%s"%(len(bad),len(S),bad[:3]))
# explicit zero of plain F_{3,2} in H^2: solve quadratic in r for t on a grid
def F32(r,t): return sum(c*r**i*t**j for (i,j),c in P32.items())
best=None
for tx in [x/10 for x in range(-80,81)]:
    for ty in (0.05,0.1,0.2,0.5,1,2):
        t=complex(tx,ty); A=1+t; B=1+8*t+t*t; Cc=3*t*t
        for sg in (1,-1):
            if abs(A)<1e-9: continue
            r=(-B+sg*cmath.sqrt(B*B-4*A*Cc))/(2*A)
            if r.imag>1e-6 and (best is None or r.imag>best[0].imag): best=(r,t)
print("zero of plain F_{3,2} with Im r>0, Im t>0:",best, "residual",abs(F32(*best)) if best else None)
# Theta_{3,2}/t stability sanity via same grid: should find none
T=C.Theta(3,2); print("Theta_{3,2} =",sorted(T.items()))
# Interlacing observations (Wronskian f'g-fg' <=0)
def der(p): return [i*p[i] for i in range(1,len(p))] or [0]
def mulp(a,b):
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        for j,y in enumerate(b): r[i+j]+=x*y
    return r
def ev(p,x):
    r=0
    for c in reversed(p): r=r*x+c
    return r
def wr(f,g):
    a=mulp(der(f),g); b=mulp(f,der(g)); n=max(len(a),len(b)); return [(a[i] if i<len(a) else 0)-(b[i] if i<len(b) else 0) for i in range(n)]
def nonpos(w):
    xs=[Fr(i,50) for i in range(-3000,500)]; return max(ev(w,x) for x in xs)<=0
for (f,g,lab) in [(C.D(2,2),C.D(3,2),"D22<<D32"),(C.D(3,2),[0]+C.D(2,2),"D32<<tD22"),(C.D(3,2),C.D(3,3),"D32<<D33 (claimed to FAIL)"),(C.D(3,3),[0]+C.D(3,2),"D33<<tD32"),(C.D(2,2),C.D(2,3),"D22<<D23"),(C.D(2,3),[0]+C.D(2,2),"D23<<tD22"),(C.D(3,3),C.D(4,3),"D33<<D43"),(C.D(4,3),[0]+C.D(3,3),"D43<<tD33")]:
    print(lab,"Wronskian<=0 on grid:",nonpos(wr(f,g)))
# Conj 7.5 at r=t=1: Y = x + x^2/2 + 5x^3/12 + 61x^4/144 + 1379 x^5/2880 inverse of sum (-1)^k y^(k+1)/(k!(k+1)!)
Dn=[1,1,5,61,1379]; K=5
Y=[Fr(0)]+[Fr(Dn[n],factorial(n)*factorial(n+1)) for n in range(K)]
Bz=[Fr(0)]+[Fr((-1)**k,factorial(k)*factorial(k+1)) for k in range(K)]
def comp(a,b,K):
    r=[Fr(0)]*(K+1); pw=[Fr(1)]+[Fr(0)]*K
    for c in a:
        r=[x+c*y for x,y in zip(r,pw)]
        pw=[sum(pw[i]*b[j-i] for i in range(j+1)) for j in range(K+1)]
    return r
print("B(Y(x)) mod x^6 =",comp(Bz,Y,K))
