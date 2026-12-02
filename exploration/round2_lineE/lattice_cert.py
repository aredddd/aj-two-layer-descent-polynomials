"""Exact certificates (referee's certBD: discriminant + Sturm) for F(r,t) on every middle-out class C(k,j;n), all sentinel options.
r = xx-descents, t = yx,yy descents. Sentinels: e = virtual smallest x at end, s = virtual largest y at start."""
import sys, io, contextlib
sys.path.insert(0, '../referee')
from ref_lib import certBD
from mvlib import line_test
from final import gen, mono, C
nmax = int(sys.argv[1]) if len(sys.argv) > 1 else 5
tot = ok = 0; fails = []
for n in range(2, nmax + 1):
    for k in range(0, n + 1):
        for j in range(1, k + 2):
            if k + n - j + 1 < 2: continue
            W = list(gen(k, j, n))
            for sent in ('', 'e', 's', 'se'):
                m = mono(W, C['F(r,t)'], sent)
                P = {}
                for key, c in m.items():
                    i = sum(1 for v in key if v == ('r',)); P[(i, len(key) - i)] = c
                tot += 1
                try:
                    with contextlib.redirect_stdout(io.StringIO()) as buf: res = certBD(P, '')
                    st = 'CERTIFIED' if res else 'FAILED/INCONCLUSIVE: ' + buf.getvalue().strip()
                except AssertionError as e:
                    lt = line_test(m, 2000, seed=1)
                    st = 'cert n/a (%s); 2000 lines: %s' % (e, 'survive' if lt is None else 'REFUTED')
                    res = None
                if res: ok += 1
                else: fails.append((n, k, j, sent, st))
            print('n=%d k=%d j=%d |W|=%d done' % (n, k, j, len(W)), flush=True)
print('certified %d of %d' % (ok, tot))
for f in fails: print(f)
