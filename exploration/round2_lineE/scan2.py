"""Scan with merged families: all 3 descent types marked; ascents optional; types grouped into shared families
(same family + same letter => same variable; mode S var is family-wide)."""
import itertools, sys
from mvlib import *

def partitions(items):
    if not items: yield []; return
    a, rest = items[0], items[1:]
    for p in partitions(rest):
        yield [[a]] + p
        for i in range(len(p)):
            yield p[:i] + [[a] + p[i]] + p[i + 1:]

modes = ['S', 'L', 'R']
surv = []; cnt = 0
for asc in itertools.product([0, 1], repeat=3):
    used = TYPES[:3] + [t for t, a in zip(TYPES[3:], asc) if a]
    for part in partitions(used):
        fam = {t: 'f%d' % i for i, blk in enumerate(part) for t in blk}
        for ms in itertools.product(modes, repeat=len(used)):
            cfg = {t: (fam[t], m) for t, m in zip(used, ms)}
            # skip redundant: a block mixing S and letter modes is equivalent to a finer partition
            red = False
            for blk in part:
                bm = {cfg[t][1] == 'S' for t in blk}
                if len(bm) > 1: red = True
            if red: continue
            cnt += 1
            ok = True
            for n, tr in ((2, 120), (3, 120)):
                if line_test(monomials(n, cfg), tr) is not None: ok = False; break
            if ok: surv.append((part, cfg))
print(cnt, 'configs;', len(surv), 'survive n=2,3')
out = []
for part, cfg in surv:
    if line_test(monomials(4, cfg), 80, seed=7) is None and line_test(monomials(3, cfg), 600, seed=9) is None \
       and line_test(monomials(2, cfg), 1000, seed=11) is None:
        out.append((part, cfg))
print(len(out), 'survive n=4')
for part, cfg in out:
    print(' | '.join(','.join('%s:%s' % (t, cfg[t][1]) for t in blk) for blk in part))
