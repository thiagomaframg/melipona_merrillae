#!/usr/bin/env python3
# Paradas internas (st) e frameshifts (fs) do miniprot nos BUSCOs completos, em quatro Melipona; mostra também
# que o BUSCO 6.0.0 conta a etiqueta "da" como parada. Saída: 51_montagem_quebrada/busco_paradas/comparacao.txt
import glob, collections
B = '/home/thiagomafra/projetos/asf'
runs = {
 'merrillae': B + '/seminigra/51_montagem_quebrada/busco/hym12',
 'capixaba': B + '/capixaba/montagem/hifiasm_run9/purge_dups_run_v2/busco_purged_v2',
 'Mquad': B + '/capixaba/sintenia/vs_mquadri/busco_mquad',
 'Mscut': B + '/capixaba/sintenia/vs_mscut/busco_mscut',
}
res = {}
for nome, d in runs.items():
    run, = glob.glob(d + '/run_hymenoptera_odb12')
    paf = collections.defaultdict(list)
    gff, = glob.glob(run + '/miniprot_output/*.gff')
    for l in open(gff):
        if l.startswith('##PAF\t'):
            f = l.rstrip('\n').split('\t')
            if len(f) < 18 or not f[17].startswith('st:i:'):
                continue
            paf[(f[1].split('_')[0], f[6])].append((int(f[8]), int(f[9]), int(f[13][5:]), int(f[16][5:]), int(f[17][5:]), f[18]))
    comp, sem, da = {}, 0, {}
    for l in open(run + '/full_table.tsv'):
        x = l.rstrip('\n').split('\t')
        if l[0] == '#' or x[1] not in ('Complete', 'Duplicated'):
            continue
        a, b = sorted((int(x[3]), int(x[4])))
        seq = x[2].split(':')[0]
        c = [(abs(s + 1 - a) + abs(e - b), -sc, fs, st, t18) for s, e, sc, fs, st, t18 in paf[(x[0], seq)] if s < b and e > a]
        if not c:
            sem += 1
            continue
        _, _, fs, st, t18 = min(c)
        if x[0] not in da: da[x[0]] = t18
        old = comp.get(x[0])
        if old is None or (st, fs) < old:
            comp[x[0]] = (st, fs)
    import re
    print('   etiquetas na posição lida pelo BUSCO:', collections.Counter(t.split(':')[0] for t in da.values()), '| completos com valor > 0 nessa posição:', sum(int(t.split(':')[2]) > 0 for t in da.values()))
    res[nome] = comp
    st = {k for k, v in comp.items() if v[0] > 0}
    fs = {k for k, v in comp.items() if v[1] > 0}
    print(f'{nome}: completos {len(comp)} (sem modelo {sem}); com parada interna {len(st)} ({100*len(st)/len(comp):.1f}%); com frameshift {len(fs)}')
ref = res['merrillae']
for tipo, i in (('parada', 0), ('frameshift', 1)):
    S = {n: {k for k, v in r.items() if v[i] > 0} for n, r in res.items()}
    m = S['merrillae']
    for n in ('capixaba', 'Mquad', 'Mscut'):
        com = {k for k in m if k in res[n]}
        print(f'{tipo}: dos {len(com)} de merrillae também completos em {n}, {len(com & S[n])} também têm')
    outros = S['capixaba'] | S['Mquad'] | S['Mscut']
    print(f'{tipo}: merrillae {len(m)}; em todas as outras três {len(m & S["capixaba"] & S["Mquad"] & S["Mscut"])}; em nenhuma outra {len(m - outros)}')
    for n in ('capixaba', 'Mquad', 'Mscut'):
        o = set().union(*[S[k] for k in S if k != n])
        print(f'   referência: exclusivos de {n}: {len(S[n] - o)}')
