"""Task 3: fit p_{n+1} = sum_ops c_op(n,k,t) op(p_n), ops incl. summation in k. Mod prime, pooled over n, held-out validation."""
from kl import *
import sys
PR=(1<<61)-1
def polyk_mod(p,n):
    """list over t-power j of k-coefficient lists mod PR"""
    J=n; I=n
    return [[(p.get((i,j),Fr(0)).numerator*pow(p.get((i,j),Fr(1)).denominator,PR-2,PR))%PR if (i,j) in p else 0 for i in range(I)] for j in range(J+1)]
def evk(c,k):
    r=0
    for x in reversed(c): r=(r*k+x)%PR
    return r
def ops_values(n,K,kops,tmax):
    """returns dict opname -> table[j][k] (j t-power index 0..n+2, k=0..K) of op(p_n)"""
    pc=polyk_mod(P(n),n)
    lo=-4; hi=K+4
    val={j:{k:evk(pc[j],k) for k in range(lo,hi+1)} for j in range(len(pc))}
    dk=[[ (i*c)%PR for i,c in enumerate(cj)][1:] or [0] for cj in pc]
    dval={j:{k:evk(dk[j],k) for k in range(lo,hi+1)} for j in range(len(pc))}
    def cum(v,weight=lambda j:1):
        out={-1:0}; s=0
        for k in range(0,hi+1):
            s=(s+weight(k)*v[k])%PR; out[k]=s
        return out
    base={}
    for j in val:
        v=val[j]
        S=cum(v); 
        base.setdefault('I',{})[j]=v
        base.setdefault('E+',{})[j]={k:v[k+1] for k in range(lo,hi)}
        base.setdefault('E-',{})[j]={k:v[k-1] for k in range(lo+1,hi+1)}
        base.setdefault('Dk',{})[j]=dval[j]
        base.setdefault('S',{})[j]=S
        base.setdefault('S-',{})[j]={k:S[k-1] for k in range(0,hi+1)}
        base.setdefault('SS',{})[j]=cum(S)
        base.setdefault('Sk',{})[j]=cum(v,lambda k:k)
        base.setdefault('SS-',{})[j]=cum({k:S[k-1] for k in range(0,hi+1)})
    out={}
    for name in kops:
        tab=base[name]
        for d in range(tmax+1):
            # d-th t-derivative: coefficient of t^j becomes (j+d)!/j! * c_{j+d}
            T={}
            for j in range(len(pc)):
                if j+d<len(pc):
                    f=1
                    for x in range(j+1,j+d+1): f*=x
                    T[j]={k:tab[j+d][k]*f%PR for k in range(0,K+1)}
            out[(name,d)]=T
    return out
def build(ns,kops,tmax,amax,bmax,cmax,Kf=lambda n:n+6):
    rows=[];rhs=[];cols=None
    for n in ns:
        K=Kf(n); ov=ops_values(n,K,kops,tmax)
        qc=polyk_mod(P(n+1),n+1)
        names=sorted(ov)
        cl=[(nm,a,b,c) for nm in names for a in range(amax+1) for b in range(bmax+1+nm[1]) for c in range(cmax+1)]
        if cols is None: cols=cl
        for jt in range(n+bmax+tmax+2):
            for k in range(K+1):
                row=[]
                for (nm,a,b,c) in cols:
                    T=ov[nm]; j=jt-b
                    v=T[j][k] if (j in T) else 0
                    row.append(v*pow(k,a,PR)%PR*pow(n,c,PR)%PR)
                rows.append(row); rhs.append(evk(qc[jt],k) if jt<len(qc) else 0)
    return rows,rhs,cols
def solve(rows,rhs):
    """gaussian elimination mod PR; returns (consistent, rank, solution or None)"""
    m=len(rows); n=len(rows[0])
    A=[r+[b] for r,b in zip(rows,rhs)]
    piv=[];r=0
    for c in range(n):
        pv=next((i for i in range(r,m) if A[i][c]),None)
        if pv is None: continue
        A[r],A[pv]=A[pv],A[r]
        iv=pow(A[r][c],PR-2,PR); A[r]=[x*iv%PR for x in A[r]]
        Ar=A[r]
        for i in range(m):
            if i!=r and A[i][c]:
                f=A[i][c]; A[i]=[(x-f*y)%PR for x,y in zip(A[i],Ar)]
        piv.append(c); r+=1
        if r==m: break
    cons=all(A[i][n]==0 for i in range(r,m))
    sol=None
    if cons:
        sol=[0]*n
        for i,c in enumerate(piv): sol[c]=A[i][n]
    return cons,r,sol
if __name__=="__main__":
    cfgs=[
     ("shifts+Dk, no sums", ['I','E+','E-','Dk'],2,2,1,2),
     ("I,S,S-", ['I','S','S-'],2,2,1,2),
     ("I,E+,E-,S,S-", ['I','E+','E-','S','S-'],2,2,1,2),
     ("I,S,S-,SS,Sk,SS-", ['I','S','S-','SS','Sk','SS-'],2,2,1,2),
     ("all 9 kops, tmax1", ['I','E+','E-','Dk','S','S-','SS','Sk','SS-'],1,2,1,2),
     ("all 9 kops, tmax2 a<=1", ['I','E+','E-','Dk','S','S-','SS','Sk','SS-'],2,1,1,2),
    ]
    sel=sys.argv[1:] 
    for ci,(nm,kops,tmax,amax,bmax,cmax) in enumerate(cfgs):
        if sel and str(ci) not in sel: continue
        import time; t0=time.time()
        # per-n solvability first (c fixed =0): the cheapest refutation
        res=[]
        for n in range(2,11):
            rows,rhs,cols=build([n],kops,tmax,amax,bmax,0)
            cons,rk,sol=solve(rows,rhs)
            res.append((n,len(cols),rk,cons))
        print(nm,": per-n (unknowns,rank,consistent):",res,"%.0fs"%(time.time()-t0),flush=True)
