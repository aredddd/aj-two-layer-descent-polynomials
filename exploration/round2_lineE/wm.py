"""Multivariate W_m(r_1..r_m; t) for shapes (m,n), m>=n: r_a marks 'x_a immediately followed by a smaller x'
(virtual smallest x_0 appended at the end), t marks descents y->x, y->y.
Identity (insert largest x before any x incl. x_0):  W_{m+1} = r_{m+1} ( (m+1) + sum_a (1-r_a) d/dr_a ) W_m
                                                         = r_{m+1} ( W_m + sum_{a=1..m} W_m|_{r_a=1} )."""
from mvlib import *
from final import gen, mono, C
def Wm(m, n): return mono(gen(m, 1, n), C['E1 r_top|t'], 'e')
def op(P, m):
    out = {}
    def add(k, c):
        k = tuple(sorted(k, key=str)); out[k] = out.get(k, 0) + c
    for k, c in P.items():
        add(k + (('r', (0, m + 1)),), c)
        for a in range(1, m + 1):
            v = ('r', (0, a))
            add(tuple(x for x in k if x != v) + (('r', (0, m + 1)),), c)
    return {k: c for k, c in out.items() if c}
for n in (1, 2, 3, 4):
    for m in range(n, min(n + 4, 9 - n)):
        A, B = Wm(m, n), Wm(m + 1, n)
        print('n=%d m=%d->%d identity %s; stability of W_%d: %s' % (n, m, m + 1, op(A, m) == B, m + 1,
              'survives' if line_test(B, 300, seed=m * 7 + n) is None else 'REFUTED'), flush=True)
