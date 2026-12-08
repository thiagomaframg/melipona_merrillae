#!/usr/bin/env python3
"""Reads ONT com sequencia mitocondrial + flanco: o flanco e satelite? (testa copias no genoma vs artefato)
Rodar em 44_repeats_anotacao/triagem, depois de minimap2 mito_cons.fa x amostra -> mito_reads.paf."""
import gzip
import subprocess
from collections import defaultdict

W = '/home/thiagomafra/projetos/asf/seminigra'
FLANK = 3000

reads = defaultdict(list)
rlen = {}
for l in open('mito_reads.paf'):
    f = l.rstrip().split('\t')
    tags = dict((t[:2], t[5:]) for t in f[12:])
    reads[f[0]].append((int(f[2]), int(f[3]), float(tags.get('de', 1)), int(f[10])))
    rlen[f[0]] = int(f[1])


def merge(v, d=500):
    out = []
    for s, e in sorted(v):
        if out and s <= out[-1][1] + d:
            out[-1][1] = max(out[-1][1], e)
        else:
            out.append([s, e])
    return out


cls = {}
flanks = {}
for r, h in reads.items():
    m = merge([(s, e) for s, e, _, _ in h])
    cov = sum(e - s for s, e in m)
    if cov < 2000:
        continue
    n = rlen[r]
    dv = sum(x[2] * x[3] for x in h) / sum(x[3] for x in h)
    s0, e0 = m[0][0], m[-1][1]
    fl = [(a, b) for a, b in ((0, s0), (e0, n)) if b - a >= FLANK]
    cls[r] = ('juncao' if fl else ('so_mito' if cov >= 0.9 * n else 'parcial'), dv, cov, n)
    for i, (a, b) in enumerate(fl):
        flanks[f'{r}|{i}'] = (a, b)

need = {k.rsplit('|', 1)[0] for k in flanks}
with gzip.open(W + '/32_investigacao/amostra.fa.gz', 'rt') as fh, open('mito_flancos.fa', 'w') as o:
    name, seq = None, []

    def dump():
        if name in need:
            s = ''.join(seq)
            for k, (a, b) in flanks.items():
                if k.rsplit('|', 1)[0] == name:
                    o.write(f'>{k}\n{s[a:b]}\n')
    for l in fh:
        if l[0] == '>':
            dump()
            name, seq = l[1:].split()[0], []
        else:
            seq.append(l.strip())
    dump()

res = subprocess.run(['blastn', '-task', 'blastn', '-query', 'mito_flancos.fa', '-subject',
                      W + '/44_repeats_anotacao/lib/MmerSats_v0.fa', '-evalue', '1e-5', '-num_threads', '1',
                      '-outfmt', '6 qseqid sseqid qstart qend qlen', '-dust', 'no'],
                     capture_output=True, text=True, check=True).stdout
cov = defaultdict(lambda: defaultdict(list))
for l in res.split('\n'):
    if l:
        q, s, a, b, _ = l.split('\t')
        a, b = sorted((int(a), int(b)))
        cov[q][s.split('#')[0]].append((a - 1, b))
satf = defaultdict(int)
frac = []
for k, (a, b) in flanks.items():
    both = [iv for v in cov.get(k, {}).values() for iv in v]
    fr = sum(e - s for s, e in merge(both, 200)) / (b - a)
    frac.append(fr)
    if fr >= 0.5:
        by = {s: sum(e - x for x, e in merge(v, 200)) for s, v in cov[k].items()}
        satf[max(by, key=by.get)] += 1
    else:
        satf['nao_satelite'] += 1

for c in ('so_mito', 'parcial', 'juncao'):
    g = [v for v in cls.values() if v[0] == c]
    if not g:
        print(c, 0)
        continue
    d = sorted(v[1] for v in g)
    print(f'{c}: {len(g)} reads; {sum(v[2] for v in g)/1e6:.2f} Mb de mito; divergencia p10/mediana/p90 = '
          f'{100*d[len(d)//10]:.1f}/{100*d[len(d)//2]:.1f}/{100*d[9*len(d)//10]:.1f}%')
print(f'flancos >={FLANK} pb: {len(flanks)}; classificacao (satelite se >=50% do flanco): {dict(satf)}')
