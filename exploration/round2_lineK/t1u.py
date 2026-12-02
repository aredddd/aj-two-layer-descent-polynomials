import pickle
from kl import *
famraw=pickle.load(open('ufam_10.pkl','rb')); fam={}
def norm(pol):
    q=clr(pol); q=strip0(q); q,v=lowstrip(q); return tuple(q)
for key,f in famraw.items(): fam.setdefault(norm(f),[]).append(key)
print("classes",len(famraw),"distinct U polys (normalized):",len(fam))
for n in range(2,7):
    p=P(n)
    for k in range(0,5):
        f=at_k(p,k); nf=norm(f); rv=tuple(reversed(nf))
        tot=sum(f)
        tots=[fam[key][0] for key in fam if sum(key)==tot or sum(key)*k==tot][:3]
        print("n=%d k=%d total=%s  U-match:%s reversed-match:%s  same-total classes:%s"%(n,k,tot,fam.get(nf,[])[:4],fam.get(rv,[])[:4],tots))
