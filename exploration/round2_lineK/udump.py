import sys,pickle
sys.path.insert(0,'../lineF')
import udp
NM=int(sys.argv[1]); fam={}
for p_ in range(0,NM+1):
    for c in range(-NM,p_+3):
        for q in range(max(c-1,-NM),NM+1):
            L=p_+(q-c+1)
            if 1<=L<=NM:
                f=list(udp.Udp(p_,c,q)); fam[(p_,c,q)]=f
pickle.dump(fam,open('ufam_%d.pkl'%NM,'wb')); print(len(fam))
