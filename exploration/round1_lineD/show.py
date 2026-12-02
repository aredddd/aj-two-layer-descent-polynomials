from full import *
def Phi(m,n):
    P={}
    for e,c in full(m,n).items():
        k=(e[1]+(1 if e[7]==0 else 0), e[2]+(1 if e[7]==1 else 0), e[5])
        P[k]=P.get(k,0)+c
    return P
def fmt(P,names):
    s=[]
    for e,c in sorted(P.items()):
        s.append(str(c)+"".join("*%s^%d"%(n,x) if x>1 else ("*"+n if x==1 else "") for n,x in zip(names,e)))
    return " + ".join(s)
if __name__=="__main__":
    for sh in [(1,1),(1,2),(2,1),(2,2),(1,3),(2,3),(3,2),(3,3),(2,4)]:
        P=Phi(*sh)
        print(sh)
        bysig={}
        for (a,b,c),v in P.items(): bysig.setdefault(b,{})[(a,c)]=v
        for b in sorted(bysig): print("   sig^%d * ["%b, fmt(bysig[b],"rt"),"]")
