#!/usr/bin/env python3
"""Triagem de satelites entre familias do RepeatModeler (rodar em 44_repeats_anotacao/triagem).

Por familia mede:
  pegada      bp do genoma (satelites em N) cobertos por hits blastn (merged)
  trf_cons    fracao do consenso em tandem pelo TRF (>=2 copias)
  sim_sat     fracao do consenso alinhada a MmerSat01/02
  tand_trf    fracao da pegada dentro de arrays TRF dos contigs (periodo fora da serie 197)
  tand_cad    fracao da pegada em cadeias cabeca-cauda (>=3 hits contiguos, mesma fita,
              mesma regiao do consenso): cobre unidades > 2000 pb
  conf_gap    fracao da pegada em intersticios entre anotacoes MmerSat (lacunas <= GAP)
  conf_trf    fracao da pegada dentro de arrays TRF da serie 197 (criterio do capixaba)
"""
import os
from collections import defaultdict

W = '/home/thiagomafra/projetos/asf/seminigra'
TRF_CONTIGS = W + '/43_satelites_busca/arrays_contigs.tsv'
RM_OUT = W + '/44_repeats_anotacao/pass1_v0/Mmer.fasta.out'
GAP = 2453
CONS = os.environ.get('CONS', 'consensi_r1-5.fa')


def merge(iv, d=0):
    out = []
    for s, e in sorted(iv):
        if out and s <= out[-1][1] + d:
            if e > out[-1][1]:
                out[-1][1] = e
        else:
            out.append([s, e])
    return out


def total(iv):
    return sum(e - s for s, e in iv)


def inter(a, b):
    i = j = n = 0
    while i < len(a) and j < len(b):
        s = max(a[i][0], b[j][0])
        e = min(a[i][1], b[j][1])
        if e > s:
            n += e - s
        if a[i][1] < b[j][1]:
            i += 1
        else:
            j += 1
    return n


def in_197_series(p):
    k = round(p / 197.3)
    return k >= 1 and abs(p - k * 197.3) <= max(4, 0.015 * p)


# consensos
lens, cur = {}, None
for l in open(CONS):
    if l[0] == '>':
        cur = l[1:].split()[0]
        lens[cur] = 0
    else:
        lens[cur] += len(l.strip())

# TRF nos consensos
trf_c, trf_p, cur = defaultdict(list), defaultdict(list), None
for l in open('consensi.trf.ngs'):
    if l[0] == '@':
        cur = l[1:].split()[0]
        continue
    f = l.split()
    s, e, per, cop = int(f[0]) - 1, int(f[1]), int(f[2]), float(f[3])
    trf_c[cur].append((s, e))
    trf_p[cur].append((e - s, per, cop))

sim = defaultdict(list)
simname = defaultdict(lambda: defaultdict(int))
for l in open('fam_vs_sats.tsv'):
    f = l.split('\t')
    a, b = sorted((int(f[4]), int(f[5])))
    sim[f[0]].append((a - 1, b))
    simname[f[0]][f[1]] += b - a + 1

# arrays TRF dos contigs
trf_other, trf_197 = defaultdict(list), defaultdict(list)
with open(TRF_CONTIGS) as fh:
    next(fh)
    for l in fh:
        f = l.split('\t')
        # TRF foi rodado em janelas 'contig_sliding:ini-fim'; converter para o contig
        c, _, win = f[0].partition('_sliding:')
        off = int(win.split('-')[0]) - 1 if win else 0
        s, e = off + int(f[1]) - 1, off + int(f[2])
        p, cp, m = int(f[3]), float(f[4]), float(f[5])
        if p >= 20 and e - s >= 1000 and cp >= 5 and m >= 80:
            (trf_197 if in_197_series(p) else trf_other)[c].append((s, e))
trf_other = {c: merge(v) for c, v in trf_other.items()}
trf_197 = {c: merge(v) for c, v in trf_197.items()}

# intersticios entre anotacoes de satelite
sat = defaultdict(list)
with open(RM_OUT) as fh:
    for i, l in enumerate(fh):
        f = l.split()
        if i < 3 or len(f) < 11 or 'MmerSat' not in f[9]:
            continue
        sat[f[4]].append((int(f[5]) - 1, int(f[6])))
gaps = {}
for c, v in sat.items():
    m = merge(v)
    gaps[c] = [[a[1], b[0]] for a, b in zip(m, m[1:]) if 0 < b[0] - a[1] <= GAP]

# hits no genoma
hits = defaultdict(lambda: defaultdict(list))
for l in open('fam_vs_genome.tsv'):
    f = l.rstrip().split('\t')
    q, c, ln = f[0], f[1], int(f[3])
    if ln < min(50, 0.8 * lens[q]):
        continue
    qs, qe, ss, se = map(int, f[4:8])
    strand = '+' if se >= ss else '-'
    hits[q][c].append((min(ss, se) - 1, max(ss, se), strand, qs, qe))


def chains(hs, qlen):
    """intervalos em cadeias cabeca-cauda com >=3 copias"""
    out = []
    for st in '+-':
        v = sorted((h for h in hs if h[2] == st and h[4] - h[3] + 1 >= 0.5 * qlen))
        run = []
        for h in v:
            if run:
                p = run[-1]
                gap = h[0] - p[1]
                ov = min(h[4], p[4]) - max(h[3], p[3]) + 1
                minl = min(h[4] - h[3], p[4] - p[3]) + 1
                if -0.2 * qlen <= gap <= max(50, 0.2 * qlen) and ov >= 0.5 * minl:
                    run.append(h)
                    continue
                if len(run) >= 3:
                    out += [(x[0], x[1]) for x in run]
            run = [h]
        if len(run) >= 3:
            out += [(x[0], x[1]) for x in run]
    return out


rows = []
for q, qlen in lens.items():
    fp = nt = nc = ng = n7 = ncopies = 0
    for c, hs in hits.get(q, {}).items():
        m = merge([(h[0], h[1]) for h in hs])
        fp += total(m)
        ncopies += len(m)
        nt += inter(m, trf_other.get(c, []))
        ng += inter(m, gaps.get(c, []))
        n7 += inter(m, trf_197.get(c, []))
        nc += total(merge(chains(hs, qlen)))
    d = fp or 1
    tc = total(merge(trf_c.get(q, []))) / qlen
    main = max(trf_p[q]) if trf_p.get(q) else (0, 0, 0)
    ss = total(merge(sim.get(q, []))) / qlen
    sn = max(simname[q], key=simname[q].get) if q in simname else '-'
    rows.append(dict(fam=q, len=qlen, pegada=fp, locos=ncopies, trf_cons=tc, periodo=main[1],
                     sim_sat=ss, sat=sn.split('#')[0], tand_trf=nt / d, tand_cad=nc / d,
                     conf_gap=ng / d, conf_trf=n7 / d))


def classe(r):
    tandem = max(r['tand_trf'], r['tand_cad'])
    if r['sim_sat'] >= 0.5:
        return 'variante_MmerSat'
    if tandem >= 0.5:
        return 'candidato_satelite'
    if max(r['conf_gap'], r['conf_trf']) >= 0.9:
        return 'intra_array'
    if tandem >= 0.2 or r['trf_cons'] >= 0.5:
        return 'revisar'
    return 'disperso'


rows.sort(key=lambda r: -r['pegada'])
cols = ['fam', 'len', 'pegada', 'locos', 'trf_cons', 'periodo', 'sim_sat', 'sat',
        'tand_trf', 'tand_cad', 'conf_gap', 'conf_trf', 'classe']
with open('triagem_familias.tsv', 'w') as o:
    o.write('\t'.join(cols) + '\n')
    for r in rows:
        r['classe'] = classe(r)
        o.write('\t'.join(f'{r[k]:.3f}' if isinstance(r[k], float) else str(r[k]) for k in cols) + '\n')

# resumo: bp merged por classe (sobreposicao entre familias contada uma vez por classe)
byc = defaultdict(lambda: defaultdict(list))
cnt = defaultdict(int)
for r in rows:
    cnt[r['classe']] += 1
    for c, hs in hits.get(r['fam'], {}).items():
        byc[r['classe']][c] += [(h[0], h[1]) for h in hs]
for k in cnt:
    bp = sum(total(merge(v)) for v in byc[k].values())
    print(f'{k}\t{cnt[k]} familias\t{bp/1e6:.2f} Mb')
