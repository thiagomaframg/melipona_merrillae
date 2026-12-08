#!/usr/bin/env python3
"""Uniao no residuo das duas familias menores (HORs) e consensos candidatos. Rodar em triagem/."""
from collections import defaultdict
src = open('../scripts/trf_residuo.py').read()
exec(src.split("allu = defaultdict(list)")[0])   # reusa seq, merge, unmasked, arrays
fams = {'f117': [(112, 118), (228, 243), (348, 356), (455, 470)], 'f145': [(142, 149), (288, 296), (424, 438)]}
sel = {}
for k, rg in fams.items():
    g = [a for a in arrays if any(x <= a[0] <= y for x, y in rg)]
    sel[k] = g
for k, g in sel.items():
    iv = defaultdict(list)
    for p, c, s, e, _ in g:
        iv[c].append((s, e))
    bp = sum(unmasked(c, merge(v)) for c, v in iv.items())
    base = fams[k][0]
    mono = max((a for a in g if base[0] <= a[0] <= base[1]), key=lambda a: a[3] - a[2])
    print(f'{k}: {len(g)} arrays (TRF, com sobreposicao entre periodos), {len(iv)} contigs, uniao {bp/1e6:.3f} Mb '
          f'({100*bp/G:.3f}%); maior array do monomero {mono[3]-mono[2]} pb, consenso {len(mono[4])} pb')
    s = mono[4]
    open(f'candidato_{k}.fa', 'w').write(f'>candidato_{k}_{len(s)}\n{s}\n')
    print('   GC', round(100 * (s.count('G') + s.count('C')) / len(s), 1))
a = defaultdict(list); b = defaultdict(list)
for p, c, s, e, _ in sel['f117']: a[c].append((s, e))
for p, c, s, e, _ in sel['f145']: b[c].append((s, e))
ov = sum(max(0, min(y, w) - max(x, z)) for c in a for x, y in merge(a[c]) for z, w in merge(b.get(c, [])))
print(f'sobreposicao entre as duas familias: {ov/1e6:.3f} Mb')
