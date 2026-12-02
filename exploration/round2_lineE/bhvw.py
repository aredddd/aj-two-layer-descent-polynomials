"""BHVW-style x-gap variables on valid words (class C(k,j;n), default diagonal), virtual smallest x_0 at the end.
Gap before each x_b (b=0..k): predecessor c.
  c = x_a > x_b : variable r_a (descent top)
  otherwise (c smaller x, c a y, or start): variable q_b (ascent top / 'x_b not preceded by larger x')
t marks descents y->x and y->y (variants below).  Homogeneous of degree k+1 in (r,q)."""
import sys, itertools
from mvlib import *
from classes import cls_words

def W(k, j, n, tmode='t', qsplit=False, sent=True):
    out = {}
    for w in cls_words(k, j, n):
        w = list(w) + ([(0, 0)] if sent else [])
        ks = []
        for p, v in enumerate(w):
            c = w[p - 1] if p else None
            if v[0] == 0:
                if c is not None and c[0] == 0 and c > v: ks.append(('r', c[1]))
                else:
                    if qsplit and (c is None or c[0] == 1): ks.append(('p', v[1]))
                    else: ks.append(('q', v[1]))
            if c is not None and c[0] == 1 and c > v:
                if tmode == 't': ks.append(('t',))
                elif tmode == 'tL': ks.append(('t', c[1]))
                elif tmode == 'tR': ks.append(('t', v))
                elif tmode == 'split': ks.append(('s',) if v[0] == 0 else ('t',))
        key = tuple(sorted(ks, key=str)); out[key] = out.get(key, 0) + 1
    return out

if __name__ == '__main__':
    for n in (2, 3, 4):
        for tmode in ('t', 'none', 'tL', 'tR', 'split'):
            for qsplit in (False, True):
                m = W(n, 1, n, tmode, qsplit)
                bad = line_test(m, 300 if n < 4 else 60, seed=5)
                print('diag n=%d tmode=%s qsplit=%s nvars=%d: %s' % (n, tmode, qsplit, len({v for k in m for v in k}), 'survives' if bad is None else 'REFUTED'))
    # whole lattice, tmode='t'
    for n in (2, 3, 4):
        for k in range(0, n + 1):
            for j in range(1, k + 2):
                if k + n - j + 1 < 2: continue
                m = W(k, j, n)
                bad = line_test(m, 150 if len(m) < 800 else 50, seed=6)
                print('class n=%d k=%d j=%d: %s' % (n, k, j, 'survives' if bad is None else 'REFUTED'))
