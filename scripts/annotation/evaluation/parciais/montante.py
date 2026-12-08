#!/usr/bin/env python3
"""Procura, até 5 kb além da ponta incompleta, a parte que falta do melhor homólogo (diamond blastx); mede a cobertura
de RNA-seq dos dois lados da ponta. Rodar em 80_anotacao/."""
import csv, glob, subprocess, collections
P = 'avaliacao/parciais/'; D = '/opt/apps/GeneMark-ETP/tools/diamond'; ST = '/opt/apps/GeneMark-ETP/tools/samtools'
ctx = {r['gene']: r for r in csv.DictReader(open(P+'contexto.tsv'), delimiter='\t')}
best = {}
for l in open(P+'diamond_insecta_trembl.tsv'):
    x = l.rstrip('\n').split('\t'); best.setdefault(x[0], x)
want = {x[1] for x in best.values()}; hs = {}; k = None
for l in open('/data/databases/uniprot_jan26/insecta_trembl_sequences.fasta'):
    if l[0] == '>':
        i = l[1:].split()[0]; k = i if i in want else None
        if k: hs[k] = []
    elif k: hs[k].append(l.strip())
seq = {}; n = None
for l in open('../75_final/curado.fa'):
    if l[0] == '>': n = l[1:].split()[0]; seq[n] = []
    else: seq[n].append(l.strip())
seq = {k: ''.join(v).upper() for k, v in seq.items()}
rc = lambda s: s.translate(str.maketrans('ACGTN', 'TGCAN'))[::-1]
bams = sorted(glob.glob('avaliacao/rnaseq/*.bam'))
def depth(s, a, b):
    if b < a: return 0
    tot = 0
    for bam in bams:
        o = subprocess.run([ST, 'depth', '-a', '-r', f'{s}:{a}-{b}', bam], capture_output=True, text=True, check=True).stdout
        tot += sum(int(l.split('\t')[2]) for l in o.split('\n') if l)
    return round(tot/(b-a+1))
print('BAMs:', len(bams))
for g, r in ctx.items():
    s, a, b, st, end = r['scaffold'], int(r['inicio']), int(r['fim']), r['fita'], r['ponta'][0]
    low = (end == '5') == (st == '+')      # ponta incompleta no lado de coordenadas menores
    dentro = depth(s, a, a+49) if low else depth(s, b-49, b)
    fora = depth(s, max(1, a-50), a-1) if low else depth(s, b+1, b+50)
    res = 'sem homólogo'
    if g in best and best[g][1] in hs:
        x = best[g]; h = ''.join(hs[x[1]])
        qs, qe, ql, ss, se, sl = int(x[5]), int(x[6]), int(x[4]), int(x[7]), int(x[8]), int(x[9])
        miss = ss-qs if end == '5' else (sl-se)-(ql-qe)
        res = f'faltam {max(miss,0)} aa'
        if miss > 15:
            w = seq[s][max(0, a-1-5000):a-1] if low else seq[s][b:b+5000]
            if st == '-': w = rc(w)
            part = h[:ss+15] if end == '5' else h[se-15:]
            open(P+'tmp_q.fa', 'w').write(f'>w\n{w}\n'); open(P+'tmp_s.fa', 'w').write(f'>s\n{part}\n')
            subprocess.run([D, 'makedb', '--in', P+'tmp_s.fa', '-d', P+'tmp_s', '--quiet'], check=True)
            o = subprocess.run([D, 'blastx', '-q', P+'tmp_q.fa', '-d', P+'tmp_s', '--strand', 'plus', '--masking', '0', '--comp-based-stats', '0', '-e', '1',
                                '--max-hsps', '5', '-f', '6', 'qstart', 'qend', 'sstart', 'send', 'pident', '--quiet'], capture_output=True, text=True, check=True).stdout
            hits = []
            for l in o.split('\n'):
                if not l: continue
                u, v, i, j, pid = l.split('\t'); u, v = int(u), int(v)
                if float(pid) >= 40 and int(j)-int(i) >= 14:
                    d = f'{len(w)-v} pb acima' if end == '5' else f'{u-1} pb abaixo'
                    hits.append(f'{d}: aa {i}-{j} ({float(pid):.0f}%)')
            res += ' | achado ' + '; '.join(hits) if hits else ' | não achado em 5 kb'
    print(g, r['ponta'], f'RNA dentro {dentro} fora {fora}', res, sep='\t')
