from lib import *
res=pickle.load(open('scan_res.pkl','rb'))
import sys
names=sys.argv[1].split(','); shapes=[tuple(map(int,s.split('.'))) for s in sys.argv[2].split(',')]
for s in names:
    for (mn,k,st,vals) in res[s]:
        if mn in shapes:
            R=refined(*mn)[s]
            print('##',s,mn,'rr',st['rr'],'fwd',st['fwd'],'bwd',st['bwd'],'order',st['order'])
            for i,v in enumerate(vals):
                print('   ',v,R[v],'  ',''.join('<' if st['M'][i][j] and i!=j else ('.' if i!=j else '=') for j in range(k)) if st['rr'] else '')
