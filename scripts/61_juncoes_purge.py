#!/usr/bin/env python3
"""Junções criadas pelo get_seqs do purge_dups (trechos internos removidos, pontas unidas com 23 N).
Cópia de 50_juncoes_purge.py (lista de contigs agora derivada de dups.bed). Rodar em 60_purge/<corrida>; argumento: PAF (12 colunas) das reads contra o p_ctg original,
já filtrado para os contigs com remoção interna. Para cada trecho removido: cobertura dentro x flancos,
reads que atravessam cada borda no contig original e reads que apoiam a união direta dos flancos."""
import statistics
import sys
from collections import defaultdict

# contigs com remoção interna, derivados de dups.bed e do tamanho no primário original (PB.base.cov)
_L = {}
for _l in open('PB.base.cov'):
    if _l[0] == '>':
        _f = _l[1:].split()
        _L[_f[0]] = int(_f[1])
CTG = sorted({f[0] for f in (l.split() for l in open('dups.bed')) if int(f[1]) > 1000 and int(f[2]) < _L[f[0]] - 1000})
if len(sys.argv) > 2:      # só listar os contigs, para filtrar o PAF
    print('\n'.join(CTG))
    sys.exit()
L = {}
cov = defaultdict(list)
c = None
for l in open('PB.base.cov'):
    if l[0] == '>':
        f = l[1:].split()
        c = f[0]
        L[c] = int(f[1])
    elif c in CTG:
        s, e, d = map(int, l.split())
        cov[c].append((s, e, d))


def mediana(c, a, b):
    v = []
    for s, e, d in cov[c]:
        n = min(e, b) - max(s, a)
        if n > 0:
            v += [d] * (n // 100 + 1)
    return statistics.median(v) if v else float('nan')


sat = defaultdict(list)
for l in open('sat196_only.bed'):
    f = l.split()
    sat[f[0]].append((int(f[1]), int(f[2])))
seg = [(f[0], int(f[1]), int(f[2]), f[4] if len(f) > 4 else '-') for f in
       (l.split() for l in open('dups.bed')) if f[0] in CTG and int(f[1]) > 1000 and int(f[2]) < L[f[0]] - 1000]
aln = defaultdict(list)
for l in open(sys.argv[1]):
    f = l.split('\t')
    aln[f[5]].append((f[0], int(f[2]), int(f[3]), f[4], int(f[7]), int(f[8]), int(f[11])))

print('contig\tini\tfim\tremovido_bp\tpar\tsat196_pct\tcov_esq\tcov_trecho\tcov_dir\tatravessa_esq(q0/q20)\t'
      'atravessa_dir(q0/q20)\tapoiam_uniao(q0/q20)\tcobrem_inteiro')
for c, a, b, par in seg:
    v = aln[c]
    sp = []
    for x in (a, b):
        r = [q for n, qs, qe, st, s, e, q in v if s <= x - 1000 and e >= x + 1000]
        sp.append((len(r), sum(q >= 20 for q in r)))
    porread = defaultdict(list)
    for n, qs, qe, st, s, e, q in v:
        porread[n].append((qs, qe, st, s, e, q))
    uniao = []
    for n, h in porread.items():
        esq = [x for x in h if abs(x[4] - a) <= 3000 and x[4] - x[3] >= 1000]
        dr = [x for x in h if abs(x[3] - b) <= 3000 and x[4] - x[3] >= 1000]
        for p in esq:
            for r in dr:
                if p[2] != r[2]:
                    continue
                gap = r[0] - p[1] if p[2] == '+' else p[0] - r[1]
                if abs(gap) <= 3000:
                    uniao.append(min(p[5], r[5]))
                    break
            else:
                continue
            break
    inteiro = sum(s <= a - 1000 and e >= b + 1000 for n, qs, qe, st, s, e, q in v)
    ov = sum(max(0, min(e, b) - max(s, a)) for s, e in sat[c])
    print(f'{c}\t{a + 1}\t{b}\t{b - a}\t{par}\t{100 * ov / (b - a):.0f}\t{mediana(c, max(0, a - 50000), a):.0f}\t'
          f'{mediana(c, a, b):.0f}\t{mediana(c, b, min(L[c], b + 50000)):.0f}\t{sp[0][0]}/{sp[0][1]}\t'
          f'{sp[1][0]}/{sp[1][1]}\t{len(uniao)}/{sum(q >= 20 for q in uniao)}\t{inteiro}')
print('total removido (bp):', sum(b - a for _, a, b, _ in seg), 'em', len(seg), 'trechos')
