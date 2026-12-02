import sys
sys.path.insert(0,'../referee')
import brute, gen
for m in range(1,6):
    for n in range(1,6):
        if m+n>9: continue
        assert gen.F(m,n)==brute.Frt(m,n),(m,n)
        assert gen.H(m,n)==brute.H(m,n),(m,n)
        assert gen.Dp(m,n)==brute.D(m,n)
        assert gen.Theta_t(m,n)=={(a,b-1):c for (a,b),c in brute.Theta(m,n).items()}
        d=brute.data(m,n); c3={}
        for (xxd,yxd,yyd,xxa,xyg,yya,bad,l),v in d.items():
            if bad==0:
                c3[(xxd,yxd,yyd,l)]=c3.get((xxd,yxd,yyd,l),0)+v
        assert gen.valid(m,n,'3')==c3
        st={}
        for (a,b,c,e),v in c3.items(): st[(a+b,c,e)]=st.get((a+b,c,e),0)+v
        assert gen.valid(m,n,'st')==st
print("all DP modes agree with brute force for m,n<=5, m+n<=9")
print(gen.F(2,2),gen.Dp(3,3))
