"""Task 4(iii): first-layer flow. F^x(r,t), F^y(r,t): parts ending in x / y, r = xx-descents, t = other descents.
Tests: (a) F^x, F^y at r=t interlace? (b) stability in (r,t) of F^x + c F^y, c in {0,1,t} and of F^y; (c) homogenised (r,u,t) versions
 with u marking 'non-descent x-slots' (degree m-1 in (r,u)), and z-version G^x + z G^y in (r,u,t,z)."""
import pickle,random,sys
from fractions import Fraction as F
from collections import defaultdict
from pl import relation, real_rooted, trim, padd, pmul
from wenum import STATS
random.seed(12345)
def load(m,n): return pickle.load(open('data_%d_%d.pkl'%(m,n),'rb'))
def Fxy(m,n):
    D=load(m,n); il=STATS.index('last')
    out={'x':defaultdict(int),'y':defaultdict(int)}
    for (st,b,rd,od),c in D.items():
        if b==0: out[st[il]][(rd,od)]+=c
    return out['x'],out['y']
def ppow(base,e):
    r=[F(1)]
    for _ in range(e): r=pmul(r,base)
    return r
def restrict(mono,lines):
    """mono: dict exps tuple -> coef ; lines: list of (a,b) per variable ; returns univariate poly"""
    tot=[F(0)]
    cache={}
    for ex,c in mono.items():
        term=[F(c)]
        for v,e in enumerate(ex):
            if e:
                k=(v,e)
                if k not in cache: cache[k]=ppow([lines[v][0],lines[v][1]],e)
                term=pmul(term,cache[k])
        tot=padd(tot,term)
    return tot
def rnd_line(k):
    L=[]
    for _ in range(k):
        a=F(random.randint(-40,40),random.choice([1,2,3,8]))
        b=random.choice([F(random.randint(1,40),8),F(1,random.randint(50,5000)),F(random.randint(1,9))])
        L.append((a,b))
    return L
def stable_test(mono,k,trials=150):
    for _ in range(trials):
        L=rnd_line(k); p=restrict(mono,L)
        if len(trim(p))>1 and not real_rooted(p): return L
    return None
if __name__=="__main__":
    shapes=[(m,n) for n in range(1,6) for m in range(n,7) if m+n<=11 and (m,n)!=(1,1)]
    for (m,n) in shapes:
        Fx,Fy=Fxy(m,n)
        uni=lambda d:trim([sum(c for (a,b),c in d.items() if a+b==k) for k in range(m+n)]) if d else [0]
        fx,fy=uni(Fx),uni(Fy)
        line=[(m,n),'r=t: Fy vs Fx:',relation(fy,fx) if any(fx) else 'Fx=0']
        tests={}
        tests['Fy']=dict(Fy); tests['Fx']=dict(Fx)
        s=defaultdict(int)
        for k,c in Fx.items(): s[k]+=c
        for k,c in Fy.items(): s[k]+=c
        tests['Fx+Fy']=dict(s)
        s=defaultdict(int)
        for k,c in Fx.items(): s[k]+=c
        for (a,b),c in Fy.items(): s[(a,b+1)]+=c
        tests['Fx+tFy']=dict(s)
        # homogenised in r: u^(m-1-a)
        hom=lambda d,sh=0:{(a,m-1-a,b+sh):c for (a,b),c in d.items()}
        tests['hom Fy(r,u,t)']=hom(Fy); tests['hom Fx(r,u,t)']=hom(Fx)
        s=defaultdict(int)
        for k,c in hom(Fx).items(): s[k+(0,)]+=c
        for k,c in hom(Fy).items(): s[k+(1,)]+=c
        tests['hom Fx+zFy (r,u,t,z)']=dict(s)
        for nm,mono in tests.items():
            if not mono: continue
            k=len(next(iter(mono)))
            bad=stable_test(mono,k)
            line.append('%s:%s'%(nm,'pass' if bad is None else 'FAIL'+str(bad)))
        print(*line); sys.stdout.flush()
