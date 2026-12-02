"""Level side.  Psi_{m,n}(k,u,v) = sum over (alpha,beta), alpha_i<=beta_i (i<=min): u^{#bad levels} v^{#good levels containing a beta}.
 label-DP (states {0,1,2}^k) for any shape; level-transfer DP (states {unstarted,open,closed}^n) for the diagonal."""
import sys, itertools, pickle, os
from fractions import Fraction as F
sys.path.append('..')
from rr import count_real_roots
def psi_labels(m,n,k):
    cur={tuple([0]*k):1}
    for i in range(max(m,n)):
        nxt={}
        for st,c in cur.items():
            for a in (range(k) if i<m else [None]):
                st1=st
                if a is not None and st[a]>=1: st1=st[:a]+(2,)+st[a+1:]
                if i<n:
                    lo=a if (a is not None) else 0
                    for b in range(lo,k):
                        st2=st1 if st1[b]>=1 else st1[:b]+(1,)+st1[b+1:]
                        nxt[st2]=nxt.get(st2,0)+c
                else: nxt[st1]=nxt.get(st1,0)+c
        cur=nxt
    res={}
    for st,c in cur.items():
        key=(st.count(2),st.count(1)); res[key]=res.get(key,0)+c
    return res   # (j bad, l good-beta) -> count
def psi_diag(n,kmax):
    """returns list over k=0..kmax of dict (j,l)->count, via level transfer"""
    # transitions: for each state (tuple in {0,1,2}^n) list of (newstate, du, dv)
    trans={}
    def gen(st):
        outs=[]
        def rec(i,new,maxA,minB):
            if i==n:
                occ=minB is not None
                bad=occ and maxA is not None and maxA>minB
                outs.append((tuple(new),1 if bad else 0,1 if (occ and not bad) else 0)); return
            s=st[i]
            if s==0:
                rec(i+1,new+[0],maxA,minB)
                rec(i+1,new+[1],i,minB)
                rec(i+1,new+[2],i,minB if minB is not None else i)
            elif s==1:
                rec(i+1,new+[1],maxA,minB)
                rec(i+1,new+[2],maxA,minB if minB is not None else i)
            else: rec(i+1,new+[2],maxA,minB)
        rec(0,[],None,None)
        return outs
    start=tuple([0]*n); end=tuple([2]*n)
    cur={start:{(0,0):1}}; res=[dict(cur.get(end,{}))] if n>0 else [{(0,0):1}]
    for k in range(1,kmax+1):
        nxt={}
        for st,poly in cur.items():
            if st not in trans: trans[st]=gen(st)
            for ns,du,dv in trans[st]:
                tgt=nxt.setdefault(ns,{})
                for (j,l),c in poly.items():
                    key=(j+du,l+dv); tgt[key]=tgt.get(key,0)+c
        cur=nxt; res.append(dict(cur.get(end,{})))
    return res
def interp(xs,ys):
    n=len(xs); res=[F(0)]*n
    for i in range(n):
        num=[F(1)]; den=F(1)
        for j in range(n):
            if j!=i:
                num=[F(0)]+num
                for r in range(len(num)-1): num[r]-=xs[j]*num[r+1]
                den*=xs[i]-xs[j]
        for r in range(n): res[r]+=ys[i]*num[r]/den
    while len(res)>1 and res[-1]==0: res.pop()
    return res
def ev(p,x):
    r=F(0)
    for c in reversed(p): r=r*x+c
    return r
def sturm_count(p,lo,hi):
    """# distinct real roots in (lo,hi] of squarefree-ified p"""
    from rr import trim,pder,pmod
    p=trim([F(x) for x in p]); seq=[p,trim(pder(p))]
    while any(seq[-1]) and len(seq[-1])>=1:
        r=trim(pmod(seq[-2],seq[-1]))
        if not any(r): break
        seq.append([-x for x in r])
    def var(x):
        s=[v for v in (ev(q,x) for q in seq) if v!=0]
        return sum(1 for a,b in zip(s,s[1:]) if (a>0)!=(b>0))
    return var(lo)-var(hi)
if __name__=="__main__":
    # --- validation of operator forms on Psi
    def addx(P,k):  # (k + (u-v) d_v)
        r={}
        for (j,l),c in P.items():
            r[(j,l)]=r.get((j,l),0)+c*(k-l)
            if l: r[(j+1,l-1)]=r.get((j+1,l-1),0)+c*l
        return {a:b for a,b in r.items() if b}
    def addy(P,k):  # (k v + (1-v)(u d_u + v d_v))
        r={}
        for (j,l),c in P.items():
            r[(j,l)]=r.get((j,l),0)+c*(j+l)
            r[(j,l+1)]=r.get((j,l+1),0)+c*(k-j-l)
        return {a:b for a,b in r.items() if b}
    ok=True
    for m in range(1,5):
        for n in range(1,5):
            for k in range(1,5):
                P=psi_labels(m,n,k)
                ex=(addx(P,k)==psi_labels(m+1,n,k)); ey=(addy(P,k)==psi_labels(m,n+1,k))
                if ex!=(m>=n) or ey!=(n>=m): ok=False; print("mismatch",m,n,k,ex,ey)
    print("Psi_{m+1,n}=(k+(u-v)d_v)Psi exact iff m>=n ; Psi_{m,n+1}=(kv+(1-v)(ud_u+vd_v))Psi exact iff n>=m : ",ok,"(m,n<=4,k<=4)")
    for n in (1,2,3):
        pd=psi_diag(n,5)
        assert all(pd[k]==psi_labels(n,n,k) for k in range(1,6)),n
    print("level-transfer DP == label DP for n<=3,k<=5")
    NMAX=int(sys.argv[1]) if len(sys.argv)>1 else 6
    from aj import D_poly
    B={}
    for n in range(1,NMAX+1):
        K=2*n+2
        pd=psi_diag(n,K)
        Dsum=[F(0)]*(2*n+2)
        for j in range(n):
            ys=[F(sum(c for (jj,l),c in pd[k].items() if jj==j)) for k in range(0,K+1)]
            p=interp([F(k) for k in range(K+1)],ys)
            assert len(p)-1==2*n-j, (n,j,len(p)-1)
            B[(n,j)]=p
            d=len(p)-1
            # h*-numerator N_j(t) = (1-t)^{d+1} sum_{k>=1} b(k) t^{k-1}
            Nj=[F(0)]*(d+1)
            binom=[F(1)]
            for r in range(1,d+2): binom.append(binom[-1]*(d+1-r+1)/r*(-1))
            for q in range(d+1):
                for r in range(d+1-q): Nj[q+r]+=ys[q+1]*binom[r]
            for i,x in enumerate(Nj):
                if x: Dsum[i+j]+=(-1)**j*x
            z=0
            while p[z]==0: z+=1
            pr=p[z:]
            rr,dg=count_real_roots(pr)
            inside=sturm_count(pr,F(-1),F(0))+ (1 if ev(pr,F(-1))==0 else 0)
            m1=0; q=list(pr)
            Njt=[x for x in Nj]; 
            while len(Njt)>1 and Njt[-1]==0: Njt.pop()
            nr,nd=count_real_roots(Njt) if len(Njt)>1 else (0,0)
            print("n=%d j=%d deg_k=%d  k^%d * [deg %d: distinct real roots %d of squarefree deg %d, in [-1,0): %d]  | N_j: deg %d, coeffs>=0: %s, real-rooted: %s"%(
                n,j,d,z,len(pr)-1,rr,dg,inside,len(Njt)-1,all(x>=0 for x in Njt),nr==nd), [int(x) for x in Njt] if n<=3 else "")
        Dn=[int(x) for x in Dsum]
        while Dn[-1]==0: Dn.pop()
        print("  D_{%d,%d} = sum_j (-t)^j N_j(t): %s"%(n,n, Dn==list(D_poly((n,n)))),Dn if n<=4 else "")
    pickle.dump(B,open("B.pkl","wb"))
