from hl import *
from stab import *
from state import Pi
import random
def mv(n,k,mode):
    o={}
    for key,c in Pi(n,k).items():
        e=[]
        for s,a,d in key:
            if 'b' in mode: e.append(int(s=='B'))
            if 'r' in mode: e.append(d)
        if 'R' in mode: e.append(sum(d for s,a,d in key))
        if 'U' in mode: e.append(sum(1 for s,a,d in key if s=='B'))
        e=tuple(e); o[e]=o.get(e,0)+c
    return o
if __name__=="__main__":
    rng=random.Random(5)
    print("== per-level variables: b = u_c per level, r = rho_c per level, R = global rho, U = global u ; fails/200")
    for mode in ('b','bR','r','rU','br'):
        for n,k in ((2,2),(3,2),(4,2),(5,2),(2,3),(3,3),(4,3),(3,4)):
            P=mv(n,k,mode); f,ex=fails(P,200,rng)
            print("  mode=%-3s n=%d k=%d: fails %d"%(mode,n,k,f),flush=True)
    print("== positive combinations of Phi_n(k) and Phi_n(k+1) in (rho,u): fails/100 each over 4 weights")
    for n in range(2,6):
        H=H3(n)
        for k in (1,2,3,5):
            A=Phi(n,k,H); B=Phi(n,k+1,H); tot=0
            for lam in (Fr(1,50),Fr(1,3),Fr(2),Fr(40)):
                C=dict(A)
                for e,c in B.items(): C[e]=C.get(e,0)+lam*c
                tot+=fails(C,100,rng)[0]
            print("  n=%d k=%d,%d: fails %d/400"%(n,k,k+1,tot),flush=True)
    print("== H_n(r,t0,w) in (r,w) for fixed t0 ; and in (r,t,w) jointly; fails/200")
    for n in range(2,7):
        H=H3(n)
        res=[]
        for t0 in (Fr(1,10),Fr(1,2),Fr(1),Fr(3),Fr(-1,2),Fr(-3)):
            P={}
            for (a,f,b),c in H.items(): P[(a,b)]=P.get((a,b),0)+c*t0**f
            res.append((str(t0),fails(P,200,rng)[0]))
        print("  n=%d (r,w) at t0:"%n,res," joint (r,t,w):",fails(H,200,rng)[0],flush=True)
