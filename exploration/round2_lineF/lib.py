"""lineF library: valid-word enumerator with local statistics, exact interlacing tests."""
import sys, pickle, os
from fractions import Fraction as F
from collections import Counter, defaultdict
sys.path.insert(0,'..')
from rr import count_real_roots, real_rooted, trim, pder, pmod

def valid_words(m,n):
    N=m+n;k=min(m,n);w=[];used=[False]*N
    def rec():
        if len(w)==N:
            yield w;return
        last=w[-1] if w else None
        for c in range(N):
            if used[c]: continue
            if c>=m:
                if c-m<k and not used[c-m]: continue
                if last is not None and last<m and c-m<last: continue   # bad gap x_s y_t, t<s
            used[c]=True;w.append(c)
            yield from rec()
            w.pop();used[c]=False
    yield from rec()

STATS=['last','first','pos_xmax','pos_x1','pos_y1','pos_ymax','after_xmax','before_xmax','after_y1','before_y1',
       'after_ymax','before_ymax','ys_after_last_x','xs_before_first_y','last_x','first_y','gap_k','gap_1','penult',
       'ys_after_xmax','xs_after_y1','ys_before_y1','after_x1','before_x1','after_last_x','before_first_y',
       'lasttype_lastdes','pos_last_x','pos_first_y','xs_after_ymax','letters_after_y1_rev','last2type']
def stats(w,m,n):
    N=m+n;pos=[0]*N
    for i,c in enumerate(w): pos[c]=i
    xm=pos[m-1];x1=pos[0];y1=pos[m];yn=pos[N-1]
    lx=max(i for i,c in enumerate(w) if c<m); fy=min(i for i,c in enumerate(w) if c>=m)
    k=min(m,n)
    g=lambda p:(w[p] if 0<=p<N else -1)
    return (w[-1],w[0],xm,x1,y1,yn,g(xm+1),g(xm-1),g(y1+1),g(y1-1),g(yn+1),g(yn-1),
            N-1-lx,fy,w[lx],w[fy],pos[m+k-1]-pos[k-1],y1-x1,w[-2],
            sum(1 for c in w[xm+1:] if c>=m),sum(1 for c in w[y1+1:] if c<m),sum(1 for c in w[:y1] if c>=m),
            g(x1+1),g(x1-1),g(lx+1),g(fy-1),
            (int(w[-1]>=m),int(w[-2]>w[-1])),lx,fy,sum(1 for c in w[yn+1:] if c<m),N-1-y1,(int(w[-2]>=m),int(w[-1]>=m)))

def refined(m,n,cache_dir='cache'):
    """dict statname -> {value: coeff list}"""
    os.makedirs(cache_dir,exist_ok=True)
    fn=f'{cache_dir}/ref_{m}_{n}.pkl'
    if os.path.exists(fn):
        return pickle.load(open(fn,'rb'))
    N=m+n
    cnt=Counter()
    for w in valid_words(m,n):
        d=sum(1 for a,b in zip(w,w[1:]) if a>b)
        cnt[(stats(w,m,n),d)]+=1
    out={s:defaultdict(lambda:[0]*N) for s in STATS}
    for (st,d),v in cnt.items():
        for s,val in zip(STATS,st): out[s][val][d]+=v
    out={s:{k:trim(v) for k,v in dd.items()} for s,dd in out.items()}
    pickle.dump(out,open(fn,'wb'))
    return out

# ---------- exact polynomial tools
def padd(a,b,c=1):
    r=[0]*max(len(a),len(b))
    for i,x in enumerate(a): r[i]+=x
    for i,x in enumerate(b): r[i]+=c*x
    return trim(r)
def pmul(a,b):
    r=[0]*(len(a)+len(b)-1)
    for i,x in enumerate(a):
        if x:
            for j,y in enumerate(b): r[i+j]+=x*y
    return trim(r)
def pdivexact(p,g):
    p=[F(x) for x in p];q=[F(0)]*(len(p)-len(g)+1)
    while len(p)>=len(g) and any(p):
        c=p[-1]/g[-1];d=len(p)-len(g);q[d]=c
        for i in range(len(g)): p[i+d]-=c*g[i]
        p.pop()
    return trim(q)
def pgcd(a,b):
    a=trim([F(x) for x in a]);b=trim([F(x) for x in b])
    while any(b): a,b=b,trim(pmod(a,b))
    return [x/a[-1] for x in a]
def nonpos_everywhere(W):
    """exact: W(t)<=0 for all real t. W list of coeffs."""
    W=trim([F(x) for x in W])
    if not any(W): return True
    if len(W)%2==0: return False       # odd degree
    if W[-1]>0: return False
    # odd-multiplicity real roots: Yun-style. r = W/gcd(W,W') squarefree; roots of odd multiplicity:
    # iterate: strip squares.  odd part = product of w_i (i odd)
    g=pgcd(W,pder(W)) if len(W)>1 else [F(1)]
    if len(g)==1:
        return count_real_roots(W)[0]==0
    # Yun
    c=pdivexact(W,g); d=padd(pdivexact(pder(W),g),pder(c),-1)
    i=1; odd=[F(1)]
    while len(c)>1:
        a=pgcd(c,d) if any(d) else c
        if any(d)==False: a=[x/c[-1] for x in c]
        if i%2==1: odd=pmul(odd,a)
        c=pdivexact(c,a)
        d=padd(pdivexact(d,a),pder(c),-1) if any(d) else [F(0)]
        i+=1
    return count_real_roots(odd)[0]==0
def wron(f,g): return padd(pmul(pder(f),g),pmul(f,pder(g)),-1)
_rr={}
def rr(f):
    k=tuple(f)
    if k not in _rr: _rr[k]=(not any(f)) or len(trim(list(f)))==1 or real_rooted(f)
    return _rr[k]
def interl(f,g):
    """f << g  (f interlaces g, largest root belongs to g), weak sense; exact."""
    if not any(f) or not any(g): return rr(f) and rr(g)
    if not (rr(f) and rr(g)): return False
    return nonpos_everywhere(wron(f,g))
def seq_status(polys):
    """polys: list. returns (all_rr, forward, backward, pairwise_compatible, exists_order)"""
    k=len(polys)
    allrr=all(rr(p) for p in polys)
    if not allrr: return dict(rr=False,fwd=False,bwd=False,pair=False,order=None)
    M=[[interl(polys[i],polys[j]) if i!=j else True for j in range(k)] for i in range(k)]
    fwd=all(M[i][j] for i in range(k) for j in range(i+1,k))
    bwd=all(M[j][i] for i in range(k) for j in range(i+1,k))
    pair=all(M[i][j] or M[j][i] for i in range(k) for j in range(i+1,k))
    order=None
    if pair:
        o=sorted(range(k),key=lambda i:-sum(M[i]))
        if all(M[o[a]][o[b]] for a in range(k) for b in range(a+1,k)): order=o
    return dict(rr=True,fwd=fwd,bwd=bwd,pair=pair,order=order,M=M)
