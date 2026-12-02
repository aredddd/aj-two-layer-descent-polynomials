"""Scan 3: descent-only refinements with yx-descents split by index comparison (y_i x_j: i<j 'yxU', i>j 'yxD'),
modes S, L, R, LI, RI (index-only: x_i,y_i share variable). All set partitions into shared families."""
import itertools
from mvlib import *
def mono(n, cfg):
    out = {}
    for w in words(n):
        ks = []
        for u, v in zip(w, w[1:]):
            if not v < u: continue
            ty = 'xy'[u[0]] + 'xy'[v[0]]
            if ty == 'yx': ty += 'U' if u[1] < v[1] else 'D'
            fam, mode = cfg[ty]
            if mode == 'S': ks.append((fam,))
            elif mode == 'L': ks.append((fam, u))
            elif mode == 'R': ks.append((fam, v))
            elif mode == 'LI': ks.append((fam, u[1]))
            elif mode == 'RI': ks.append((fam, v[1]))
        k = tuple(sorted(ks, key=str)); out[k] = out.get(k, 0) + 1
    return out
T = ['xx', 'yxU', 'yxD', 'yy']
res = []
for part in partitions(T):
    fam = {t: 'f%d' % i for i, b in enumerate(part) for t in b}
    for ms in itertools.product(['S', 'L', 'R', 'LI', 'RI'], repeat=4):
        cfg = {t: (fam[t], m) for t, m in zip(T, ms)}
        if any(len({cfg[t][1] == 'S' for t in b}) > 1 for b in part): continue
        if any(line_test(mono(n, cfg), tr, seed=n) is not None for n, tr in ((2, 150), (3, 150), (4, 60))): continue
        if line_test(mono(3, cfg), 800, seed=42) is not None: continue
        res.append(' | '.join(','.join('%s:%s' % (t, cfg[t][1]) for t in b) for b in part))
print(len(res), 'survivors (n<=4)')
for r in res: print(r)
