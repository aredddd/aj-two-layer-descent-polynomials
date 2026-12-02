from hw import H_poly
from pl import relation, real_rooted, trim
import itertools
def Hs(m,n):
    Hd=H_poly((m,n)); J=max(j for (_,j) in Hd)
    return [trim([Hd.get((i,j),0) for i in range(max(i for (i,_) in Hd)+1)]) for j in range(J+1)]
if __name__=="__main__":
    for sh in range(0,4):
        print('shift: compare H_j with t^(%d*(k-j)) H_k'%sh)
        for m in range(2,7):
            for n in range(1,8):
                H=Hs(m,n)
                print((m,n),' '.join('%d%d%s'%(a,b,relation(H[a],[0]*(sh*(b-a))+H[b])) for a,b in itertools.combinations(range(len(H)),2))[:120])
