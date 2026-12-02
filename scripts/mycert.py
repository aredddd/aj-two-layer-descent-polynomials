"""Referee's own certificates (own DP, own Sylvester/Sturm)."""
import sys,time
from ref_lib import *
import brute
which=sys.argv[1]; lo=int(sys.argv[2]); hi=int(sys.argv[3])
if which=='selftest':
    # negative controls: must NOT certify
    print(certBD({(0,0):1,(1,1):1},"control 1+rt (unstable)"))
    print(certBD({(1,0):1,(2,0):1,(0,2):3,(1,1):8,(1,2):1,(2,1):1},"control F_{3,2}(r,t) plain (claimed unstable)"))
    print(certBD({(1,0):1,(0,1):3,(1,1):1},"r+3t+rt"))
    print(certify_family([[Fr(1)],[Fr(0),Fr(1)],[Fr(1)]],2,"control u^2+s u+1 (not RR for |s|<2)"))
if which=='A':
    for m in range(lo,hi+1):
        if 2*m<=9: assert H_tuw(m,m)==brute.H(m,m)
        certA(m)
if which=='B':
    for n in range(lo,hi+1):
        P=F_rt(n,n)
        if 2*n<=9: assert P==brute.Frt(n,n)
        certBD(P,"B/D: F_{%d,%d}(r,t)"%(n,n))
