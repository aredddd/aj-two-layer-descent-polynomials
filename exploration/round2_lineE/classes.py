"""Middle-out classes C(k,j;n): letters x_1..x_k, y_j..y_n; chain x_i<y_i for common i; no bad gap x_s y_t (t<s).
For k<j this is ALL permutations.  Building steps: add largest x (x_{k+1}) or smallest y (y_{j-1}).
Test stability of (r,s,t) = (xx-desc, yx-desc, yy-desc) gen. functions with optional sentinels."""
import itertools, sys
from mvlib import *

def cls_words(k, j, n):
    L = [(0, i) for i in range(1, k + 1)] + [(1, i) for i in range(j, n + 1)]
    out = []
    for w in itertools.permutations(L):
        pos = {a: p for p, a in enumerate(w)}
        if any((1, i) in pos and pos[(0, i)] > pos[(1, i)] for i in range(1, k + 1)): continue
        if any(u[0] == 0 and v[0] == 1 and v[1] < u[1] for u, v in zip(w, w[1:])): continue
        out.append(w)
    return out

def gf(W, merge, sent):
    """merge: dict type->var name; sent: '', 'e' (virtual smallest x at end), 's' (virtual largest y at start), 'se'"""
    out = {}
    for w in W:
        w = list(w)
        if 's' in sent: w = [(1, 99)] + w
        if 'e' in sent: w = w + [(0, 0)]
        ks = []
        for u, v in zip(w, w[1:]):
            if v < u:
                ks.append((merge['xy'[u[0]] + 'xy'[v[0]] + 'd'],))
        k = tuple(sorted(ks)); out[k] = out.get(k, 0) + 1
    return out

if __name__ == '__main__':
    merges = {'r|t,t': {'xxd': 'r', 'yxd': 't', 'yyd': 't'}, 's,s|t': {'xxd': 's', 'yxd': 's', 'yyd': 't'},
              'r|s|t': {'xxd': 'r', 'yxd': 's', 'yyd': 't'}, 'r,t|s': {'xxd': 'r', 'yxd': 's', 'yyd': 'r'}}
    for n in (2, 3, 4):
        for k in range(0, n + 1):
            for j in range(1, n + 2):
                if k + (n - j + 1) > 8 or k + (n - j + 1) < 2: continue
                W = cls_words(k, j, n)
                res = []
                for mn, mg in merges.items():
                    for sent in ('', 'e', 's', 'se'):
                        bad = line_test(gf(W, mg, sent), 150, seed=3)
                        res.append('%s/%s:%s' % (mn, sent or '-', 'ok' if bad is None else 'X'))
                print('n=%d k=%d j=%d |W|=%d ' % (n, k, j, len(W)), ' '.join(r for r in res if r.endswith('ok')))
