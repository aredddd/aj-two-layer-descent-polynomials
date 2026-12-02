"""lineE: multivariate refinements over valid words of shape (n,n); exact line-restriction stability tests."""
import sys, random, itertools
sys.path.insert(0, '..')
from fractions import Fraction as F
from rr import count_real_roots, trim
def valid_words(ns):
    k=len(ns); letters=[(a,i) for a in range(k) for i in range(ns[a])]
    out=[]
    def rec(word,prog):
        if len(word)==len(letters): out.append(tuple(word)); return
        for i in range(max(ns)):
            lay=[a for a in range(k) if ns[a]>i]
            p=prog[i]
            if p>=len(lay): continue
            b=lay[p]
            if word:
                a,s=word[-1]
                if b==a+1 and i<s: continue
            prog[i]+=1; word.append((b,i)); rec(word,prog); word.pop(); prog[i]-=1
    rec([],[0]*max(ns)); return out

TYPES = ['xxd', 'yxd', 'yyd', 'xxa', 'xya', 'yya']   # adjacency types (left class, right class, desc/asc)

_cache = {}
def words(n):
    if n not in _cache: _cache[n] = valid_words((n, n))
    return _cache[n]

def adj_type(u, v):
    cu, cv = 'xy'[u[0]], 'xy'[v[0]]
    return cu + cv + ('d' if v < u else 'a')

def monomials(n, cfg, first=None, last=None, shape=None):
    """cfg: dict type -> None | (family, mode), mode in 'S','L','R','T','B' (scalar/left/right/top/bottom letter).
    first/last: optional (family, mode in 'S','I') variable attached to first / last letter.
    returns dict: sorted tuple of variable keys -> coefficient."""
    W = words(n) if shape is None else valid_words(shape)
    out = {}
    for w in W:
        ks = []
        for u, v in zip(w, w[1:]):
            c = cfg.get(adj_type(u, v))
            if c is None: continue
            fam, mode = c
            if mode == 'S': ks.append((fam,))
            elif mode == 'L': ks.append((fam, u))
            elif mode == 'R': ks.append((fam, v))
            elif mode == 'T': ks.append((fam, max(u, v)))
            elif mode == 'B': ks.append((fam, min(u, v)))
            elif mode == 'LI': ks.append((fam, u[1]))      # index only (x_i and y_i share)
            elif mode == 'RI': ks.append((fam, v[1]))
        if first: ks.append((first[0],) if first[1] == 'S' else (first[0], w[0]))
        if last: ks.append((last[0],) if last[1] == 'S' else (last[0], w[-1]))
        k = tuple(sorted(ks))
        out[k] = out.get(k, 0) + 1
    return out

def pmul_lin(p, a, b):
    r = [0] * (len(p) + 1)
    for i, c in enumerate(p):
        r[i] += c * a; r[i + 1] += c * b
    return r

def restrict(mons, A, B):
    tot = [0]
    for k, c in mons.items():
        p = [c]
        for v in k: p = pmul_lin(p, A[v], B[v])
        if len(tot) < len(p): tot += [0] * (len(p) - len(tot))
        for i, x in enumerate(p): tot[i] += x
    return tot

def line_test(mons, trials=200, seed=1, rng=12):
    """returns None if all restrictions real-rooted, else a counterexample (A,B,poly)."""
    R = random.Random(seed)
    vs = sorted({v for k in mons for v in k}, key=str)
    for _ in range(trials):
        A = {v: R.randint(-rng, rng) for v in vs}
        B = {v: R.randint(1, rng) for v in vs}
        p = trim(restrict(mons, A, B))
        if len(p) <= 1: continue
        r, d = count_real_roots(p)
        if r != d: return (A, B, p)
    return None

def specialize(mons, f):
    """f: variable key -> new key (or None for 1)."""
    out = {}
    for k, c in mons.items():
        nk = tuple(sorted(x for x in (f(v) for v in k) if x is not None))
        out[nk] = out.get(nk, 0) + c
    return out

def partitions(items):
    if not items: yield []; return
    a, rest = items[0], items[1:]
    for p in partitions(rest):
        yield [[a]] + p
        for i in range(len(p)):
            yield p[:i] + [[a] + p[i]] + p[i + 1:]
