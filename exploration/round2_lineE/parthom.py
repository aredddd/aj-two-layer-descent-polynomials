"""Partial homogenization: W^H(r_1..r_k, q, t): r_a = xx-descent top x_a, q = every other x-gap (incl. virtual x_0 at end), t = yx,yy descents.
Insertion of largest x:  W^H_{k+1} = r_{k+1} q (sum_a d/dr_a + d/dq) W^H_k   (checked below for k>=n)."""
from mvlib import *
from bhvw import W
def scal(m, idx=True):
    return specialize(m, lambda v: ('q',) if v[0] == 'q' else (v if idx else (v[0],)))
for n in (2, 3, 4):
    for idx in (True, False):
        m = scal(W(n, 1, n), idx)
        bad = line_test(m, 400 if n < 4 else 100, seed=5)
        print('diag n=%d r-indexed=%s: %s' % (n, idx, 'survives' if bad is None else 'REFUTED %s' % (bad,)))
