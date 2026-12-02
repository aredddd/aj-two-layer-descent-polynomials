"""Stronger verification of the surviving candidates (n<=5) and of the middle-out lattice C(k,j;n)."""
import sys, time
from mvlib import *
def gen(k, j, n):
    L = [(0, i) for i in range(1, k + 1)] + [(1, i) for i in range(j, n + 1)]
    has = set(L); used = set(); w = []
    def rec():
        if len(w) == len(L): yield tuple(w); return
        for a in L:
            if a in used: continue
            if a[0] == 1 and (0, a[1]) in has and (0, a[1]) not in used: continue
            if w and w[-1][0] == 0 and a[0] == 1 and a[1] < w[-1][1]: continue
            used.add(a); w.append(a); yield from rec(); w.pop(); used.discard(a)
    yield from rec()
def mono(W, cand, sent=''):
    out = {}
    for w in W:
        w = list(w)
        if 's' in sent: w = [(1, 99)] + w
        if 'e' in sent: w = w + [(0, 0)]
        ks = []
        for u, v in zip(w, w[1:]):
            if not v < u: continue
            ty = 'xy'[u[0]] + 'xy'[v[0]]
            if ty == 'yx': ty += 'U' if u[1] < v[1] else 'D'
            c = cand[ty]
            ks.append((c[0],) if c[1] == 'S' else (c[0], u if c[1] == 'L' else v))
        key = tuple(sorted(ks, key=str)); out[key] = out.get(key, 0) + 1
    return out
C = {
 'F(r,t)':            {'xx': 'rS', 'yxU': 'tS', 'yxD': 'tS', 'yy': 'tS'},
 'E1 r_top|t':        {'xx': 'rL', 'yxU': 'tS', 'yxD': 'tS', 'yy': 'tS'},
 'E1m s|t_bottom':    {'xx': 'sS', 'yxU': 'sS', 'yxD': 'sS', 'yy': 'tR'},
 'bad s|t_top':       {'xx': 'sS', 'yxU': 'sS', 'yxD': 'sS', 'yy': 'tL'},
 'A2 {xx,yxD}|{yxU,yy}': {'xx': 'aS', 'yxU': 'bS', 'yxD': 'aS', 'yy': 'bS'},
 'E2 {xx,yxD}:R|t':   {'xx': 'aR', 'yxU': 'bS', 'yxD': 'aR', 'yy': 'bS'},
 'E2m s|{yxD,yy}:L':  {'xx': 'aS', 'yxU': 'aS', 'yxD': 'bL', 'yy': 'bL'},
 '3var xx|yxD|{yxU,yy}': {'xx': 'aS', 'yxU': 'bS', 'yxD': 'cS', 'yy': 'bS'},
 '3var xx|yxU|yxD,yy': {'xx': 'aS', 'yxU': 'cS', 'yxD': 'bS', 'yy': 'bS'},
}
if __name__ == '__main__':
    t0 = time.time()
    for n in (2, 3, 4, 5):
        W = list(gen(n, 1, n))
        for name, c in C.items():
            m = mono(W, c)
            tr = {2: 3000, 3: 2000, 4: 800, 5: 300}[n]
            bad = line_test(m, tr, seed=100 + n, rng=15)
            print('diag n=%d |W|=%d %-24s vars=%d lines=%d: %s' % (n, len(W), name, len({v for k in m for v in k}), tr, 'survives' if bad is None else 'REFUTED'), flush=True)
    print('time', time.time() - t0)
    # lattice, n=5 (and n=6 off-diagonal small classes), all sentinel options, key candidates
    for n in (5, 6):
        for k in range(0, n + 1):
            for j in range(1, k + 2):
                N = k + n - j + 1
                if N < 2 or (n == 6 and N > 10): continue
                W = list(gen(k, j, n)); res = []
                for name in ('F(r,t)', 'E1 r_top|t', 'A2 {xx,yxD}|{yxU,yy}', 'E2 {xx,yxD}:R|t'):
                    for sent in ('', 'e', 's', 'se'):
                        bad = line_test(mono(W, C[name], sent), 120, seed=n * 100 + k * 10 + j)
                        if bad is not None: res.append(name + '/' + (sent or '-'))
                print('class n=%d k=%d j=%d |W|=%d refuted: %s' % (n, k, j, len(W), res or 'none'), flush=True)
    print('time', time.time() - t0)
