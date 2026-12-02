"""Unified family U(p;c,q): letters x_1..x_p, y_c..y_q (c may be <=0), x_i before y_i when both exist,
no adjacent x_s y_t with t<s; order all x < all y.  U(m;1,n) = shape (m,n).  Closed under deleting largest x / smallest y."""
from lib import *
def U(p,c,q,memo={}):
    if (p,c,q) in memo: return memo[(p,c,q)]
    ys=list(range(c,q+1));L=[('x',i) for i in range(1,p+1)]+[('y',j) for j in ys];N=len(L)
    xi={i:i-1 for i in range(1,p+1)}
    used=[False]*N;out=[0]*max(N,1)
    def rec(k,last,d):
        if k==N: out[d]+=1;return
        for a in range(N):
            if used[a]: continue
            if a>=p:
                j=L[a][1]
                if j in xi and not used[xi[j]]: continue
                if last is not None and last<p and j<L[last][1]: continue
            used[a]=True
            rec(k+1,a,d+(1 if last is not None and last>a else 0))
            used[a]=False
    rec(0,None,0)
    memo[(p,c,q)]=trim(out);return memo[(p,c,q)]
if __name__=="__main__":
    assert U(2,1,2)==[0,4,1] and U(3,1,3)==[0,3,37,20,1] and U(3,1,2)==[0,1,12,2] and U(2,1,3)==[0,9,15,2]
    import sys
    NM=int(sys.argv[1]) if len(sys.argv)>1 else 9
    tot=0;bad=[];xs=[0,0];ys=[0,0];xf=[];yf=[]
    fam=[(p,c,q) for p in range(0,NM+1) for c in range(-NM,NM+2) for q in range(max(c-1,-NM),NM+1) if p+(q-c+1)<=NM and p+(q-c+1)>=2]
    for (p,c,q) in fam:
        f=U(p,c,q);tot+=1
        if not real_rooted(f): bad.append((p,c,q,f))
    print('family members with total letters <=',NM,':',tot,' non-real-rooted:',len(bad));
    for b in bad[:20]: print('   ',b)
    for (p,c,q) in fam:
        f=U(p,c,q)
        if p+(q-c+1)<NM:
            g=U(p+1,c,q); ok=interl(f,g) and interl(g,[0]+f); xs[ok]+=1
            if not ok: xf.append((p,c,q))
            g=U(p,c-1,q); ok=interl(f,g) and interl(g,[0]+f); ys[ok]+=1
            if not ok: yf.append((p,c,q))
    print('add largest x:  f<<g<<tf  ok/fail',xs[1],xs[0],xf[:40])
    print('add smallest y: f<<g<<tf  ok/fail',ys[1],ys[0],yf[:40])
