#!/usr/bin/env python3
"""Pegada (blastn) dos consensos MmerSat03/04 no residuo x arrays TRF da familia. Rodar em triagem/."""
import subprocess
from collections import defaultdict
src = open('../scripts/trf_residuo.py').read()
exec(src.split("allu = defaultdict(list)")[0])
fams = {'MmerSat03-146': [(142, 149), (288, 296), (424, 438)], 'MmerSat04-115': [(112, 118), (228, 243), (348, 356), (455, 470)]}
for name, rg in fams.items():
    r = subprocess.run(['blastn', '-task', 'blastn', '-query', f'../lib/{name}.fa', '-db', 'maskdb', '-evalue', '1e-5',
                        '-perc_identity', '65', '-dust', 'no', '-soft_masking', 'false', '-max_target_seqs', '100000',
                        '-num_threads', '4', '-outfmt', '6 sseqid sstart send pident'],
                       capture_output=True, text=True, check=True).stdout
    hit, ids = defaultdict(list), []
    for l in r.split('\n'):
        if l:
            c, a, b, i = l.split('\t')
            a, b = sorted((int(a), int(b)))
            hit[c].append((a - 1, b))
            ids.append(float(i))
    arr = defaultdict(list)
    for p, c, s, e, _ in arrays:
        if any(x <= p <= y for x, y in rg):
            arr[c].append((s, e))
    H = {c: merge(v) for c, v in hit.items()}
    A = {c: merge(v) for c, v in arr.items()}
    th = sum(e - s for v in H.values() for s, e in v)
    ta = sum(unmasked(c, v) for c, v in A.items())
    ov = sum(max(0, min(e, y) - max(s, x)) for c, v in H.items() for s, e in v for x, y in A.get(c, []))
    ids.sort()
    print(f'{name}: pegada {th/1e6:.3f} Mb em {len(H)} contigs; arrays TRF {ta/1e6:.3f} Mb; '
          f'{100*ov/ta:.1f}% dos arrays cobertos; {100*(th-ov)/th:.1f}% da pegada fora dos arrays; '
          f'identidade mediana {ids[len(ids)//2]:.1f}%')
