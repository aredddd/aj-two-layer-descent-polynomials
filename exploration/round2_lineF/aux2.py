from lib import *
import sys
NMAX=int(sys.argv[1])
exec(open('aux.py').read().split("def rel")[0].replace("NMAX=int(sys.argv[1]) if len(sys.argv)>1 else 14",""))
ystep_fail=[];xstep_fail=[];ystep_ok=0;xstep_ok=0;strict=True
for (m,n),f in sorted(D.items()):
    if (m,n+1) in D:
        g=D[(m,n+1)]
        if interl(f,g) and interl(g,[0]+f): ystep_ok+=1
        else: ystep_fail.append(((m,n),interl(f,g),interl(g,[0]+f),real_rooted(padd(f,g))))
    if (m+1,n) in D:
        g=D[(m+1,n)]
        if interl(f,g) and interl(g,[0]+f): xstep_ok+=1
        else: xstep_fail.append(((m,n),interl(f,g),interl(g,[0]+f)))
print('NMAX',NMAX)
print('y-step D_{m,n} << D_{m,n+1} << t D_{m,n}: ok',ystep_ok,'fail',len(ystep_fail))
for x in ystep_fail: print('   ',x)
print('x-step D_{m,n} << D_{m+1,n} << t D_{m,n}: ok',xstep_ok,'fail',len(xstep_fail))
for x in xstep_fail: print('   ',x)
# diagonal chains
for n in range(1,NMAX//2):
    if (n+1,n+1) in D:
        a,b,c,d=D[(n,n)],D[(n,n+1)],D[(n+1,n)],D[(n+1,n+1)]
        print('n=%d'%n,'Dnn<<Dn,n+1',interl(a,b),'Dn,n+1<<Dn+1,n+1',interl(b,d),'Dnn<<Dn+1,n',interl(a,c),'Dn+1,n<<Dn+1,n+1',interl(c,d),
              'Dn,n+1<<Dn+1,n',interl(b,c),'t^2Dnn<<Dn+1,n+1',interl([0,0]+a,d),'tDnn<<Dn+1,n+1',interl([0]+a,d),'Dn+1,n+1<<t^2 Dnn',interl(d,[0,0]+a),
              'rr(Dn,n+1 + Dn+1,n)',real_rooted(padd(b,c)))
