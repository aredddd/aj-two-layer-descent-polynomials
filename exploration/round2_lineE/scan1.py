"""Scan: every adjacency type gets its own variable family with mode in {none,S,L,R}. Kill on n=2, then 3, then 4."""
import itertools, sys
from mvlib import *
# sanity: F_{2,2}=r+3t+rt, D_{3,3}
m = monomials(2, {'xxd': ('r', 'S'), 'yxd': ('t', 'S'), 'yyd': ('t', 'S')}); print('F22', m)
m = monomials(3, {'xxd': ('t', 'S'), 'yxd': ('t', 'S'), 'yyd': ('t', 'S')}); print('D33', sorted((len(k), c) for k, c in m.items()))
modes = [None, 'S', 'L', 'R']
surv = []
for combo in itertools.product(modes, repeat=6):
    if all(c is None for c in combo): continue
    cfg = {t: (t, c) for t, c in zip(TYPES, combo) if c}
    ok = True
    for n, tr in ((2, 150), (3, 150)):
        if line_test(monomials(n, cfg), tr) is not None: ok = False; break
    if ok: surv.append(combo)
print(len(surv), 'survive n=2,3')
surv4 = []
for combo in surv:
    cfg = {t: (t, c) for t, c in zip(TYPES, combo) if c}
    if line_test(monomials(4, cfg), 60) is None: surv4.append(combo)
print(len(surv4), 'survive n=4')
# maximal elements under refinement order None < S < L,R
rank = lambda a, b: all(x == y or x is None or (x == 'S' and y in ('L','R')) for x, y in zip(a, b))
mx = [c for c in surv4 if not any(c != d and rank(c, d) for d in surv4)]
print('TYPES', TYPES)
for c in mx: print('maximal', c)
print('all survivors:')
for c in surv4: print(c)
