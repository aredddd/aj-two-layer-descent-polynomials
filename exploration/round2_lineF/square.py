"""Look for a linear 'square' relation among U(p,c,q) [f0], U(p+1,c,q) [f1], U(p,c-1,q) [f2], U(p+1,c-1,q) [g]."""
from lib import *
from ufam import U
import sys
def solve(A,b):
    """exact least: return solution x of A x = b if consistent (free vars 0) else None; also rank"""
    n=len(A);k=len(A[0]);M=[[F(v) for v in A[i]]+[F(b[i])] for i in range(n)]
    piv=[];r=0
    for c in range(k):
        pr=next((i for i in range(r,n) if M[i][c]!=0),None)
        if pr is None: continue
        M[r],M[pr]=M[pr],M[r];pv=M[r][c];M[r]=[v/pv for v in M[r]]
        for i in range(n):
            if i!=r and M[i][c]!=0:
                fct=M[i][c];M[i]=[a-fct*bb for a,bb in zip(M[i],M[r])]
        piv.append(c);r+=1
    if any(all(v==0 for v in M[i][:k]) and M[i][k]!=0 for i in range(n)): return None,r
    x=[F(0)]*k
    for i,c in enumerate(piv): x[c]=M[i][k]
    return x,r
def cols(basis,L):
    C=[]
    for p in basis:
        C.append([p[i] if i<len(p) else 0 for i in range(L)])
    return C
def tder(f): return [0]+pder(f) if len(f)>1 else [0]   # t f'
def sh(f,k): return [0]*k+list(f)
def test(p,c,q,ans):
    f0,f1,f2,g=U(p,c,q),U(p+1,c,q),U(p,c-1,q),U(p+1,c-1,q)
    if ans=='lin':   basis=[f1,sh(f1,1),f2,sh(f2,1),f0,sh(f0,1),sh(f0,2)]
    if ans=='const': basis=[f1,f2,f0,sh(f0,1)]
    if ans=='der':   basis=[f1,sh(f1,1),f2,sh(f2,1),f0,sh(f0,1),sh(f0,2),padd(tder(f0),sh(tder(f0),1),-1),padd(sh(tder(f0),1),sh(tder(f0),2),-1)]
    if ans=='der1':  # g from f1 only, Eulerian-type: (a+bt) f1 + (c+dt) t(1-t)... 
        d=tder(f1); basis=[f1,sh(f1,1),padd(d,sh(d,1),-1)]
    if ans=='der2':
        d=tder(f2); basis=[f2,sh(f2,1),padd(d,sh(d,1),-1)]
    L=max(len(b) for b in basis+[g])+1
    C=cols(basis,L);A=[[C[j][i] for j in range(len(basis))] for i in range(L)]
    x,r=solve(A,[g[i] if i<len(g) else 0 for i in range(L)])
    return x,r,len(basis),len([1 for i in range(L) if any(A[i]) or (i<len(g) and g[i])])
for ans in ['const','lin','der','der1','der2']:
    print('== ansatz',ans)
    for (p,c,q) in [(2,2,3),(3,2,4),(3,3,4),(4,2,4),(3,2,5),(4,2,5),(4,3,5),(2,3,5),(4,0,3),(5,1,3),(4,1,4),(3,1,5)]:
        x,r,k,ne=test(p,c,q,ans)
        print('  ',(p,c,q),'unknowns',k,'rank',r,'equations',ne,'solution',None if x is None else [str(v) for v in x])
