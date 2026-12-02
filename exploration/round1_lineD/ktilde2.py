import sys, random
from ktilde import *
from certify2 import certify_fast
def div_lin(P,kind):
    """try dividing P(t',w) (dict {(i,j)}) by (1+w) [kind 0] or (t'+w) [kind 1]; return quotient or None"""
    P=dict(P); Q={}
    if kind==0:
        # divide in w for each t'-degree i:  sum_j c_j w^j / (1+w)
        for i in set(i for i,j in P):
            col=[P.get((i,j),0) for j in range(max(j for ii,j in P if ii==i)+1)]
            q=[0]*(len(col)-1) if len(col)>1 else []
            rem=col[:]
            for j in range(len(col)-1,0,-1):
                q[j-1]=rem[j]; rem[j-1]-=rem[j]; rem[j]=0
            if rem[0]!=0: return None
            for j,c in enumerate(q):
                if c: Q[(i,j)]=c
        return Q
    else:
        # homogeneous-degree-wise division by (t'+w): group by total degree
        for dg in set(i+j for i,j in P):
            col=[P.get((dg-j,j),0) for j in range(dg+1)]   # coefficient of t'^{dg-j} w^j
            # col(x)=sum col[j] x^j with x=w/t' ; divide by (1+x)
            rem=col[:]; q=[0]*dg
            for j in range(dg,0,-1):
                q[j-1]=rem[j]; rem[j-1]-=rem[j]; rem[j]=0
            if rem[0]!=0: return None
            for j,c in enumerate(q):
                if c: Q[(dg-1-j,j)]=c
        return Q
def reduce_k(k):
    e=[0,0]
    for kind in (0,1):
        while True:
            q=div_lin(k,kind)
            if q is None or not q: break
            k=q; e[kind]+=1
    mi=min(i for i,j in k); mj=min(j for i,j in k)
    return {(i-mi,j-mj):c for (i,j),c in k.items()},(e[0],e[1],mi,mj)
if __name__=="__main__":
    rng=random.Random(5)
    for m in range(1,int(sys.argv[1])+1):
        k,e=reduce_k(ktil(m,m))
        assert all(c>=0 for c in k.values()) or print("negative coefficients after reduction")
        dg=max(i+j for i,j in k)
        f=stable_test(k,200,rng) if dg>0 else []
        print("m=%d: k_{m,m}=(1+w)^%d (t'+w)^%d t'^%d w^%d * (cofactor of total degree %d); random-line fails %d"%((m,)+e+(dg,len(f))),f[:1],flush=True)
        if not f and dg>=2 and all(c>=0 for c in k.values()): certify_fast(k,label="   cofactor of k_{%d,%d}(t',w)"%(m,m))
