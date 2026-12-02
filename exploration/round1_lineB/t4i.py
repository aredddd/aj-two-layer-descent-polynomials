"""Task 4(i): interlacing between D_{m,n} and neighbours, m,n<=7 (D via exact DP aj.D_poly)."""
from aj import D_poly
from pl import relation, real_rooted
M=7
D={(m,n):D_poly((m,n)) for m in range(1,M+2) for n in range(1,M+2) if m+n<=15}
def strip(p):
    k=0
    while p[k]==0: k+=1
    return p[k:]
print('all real-rooted:',all(real_rooted(p) for p in D.values()), 'shapes',len(D))
for name,dm,dn in [('(m+1,n)',1,0),('(m,n+1)',0,1),('(m+1,n+1)',1,1),('(m+1,n-1)',1,-1),('(m+2,n)',2,0),('(m,n+2)',0,2)]:
    for stripped in (False,True):
        res={}
        for (m,n),p in sorted(D.items()):
            if m>M or n>M or (m+dm,n+dn) not in D: continue
            q=D[(m+dm,n+dn)]
            if stripped: r=relation(strip(p),strip(q))
            else: r=relation(p,q)
            res.setdefault(r,[]).append((m,n))
        print('D_{m,n} vs D_%s, powers of t %s:'%(name,'removed' if stripped else 'kept'))
        for r,l in res.items(): print('    ',r,len(l), l if r in('X','C') or len(l)<=12 else '')
