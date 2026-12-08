#!/usr/bin/env python3
"""Contexto dos CDS parciais fora de sítio de splice (Mmer.val do run5). Rodar em 80_anotacao/. Não altera a anotação."""
import re, collections
val = open('submissao/run5/Mmer.val').read().split('\n')
flag = {}
for l in val:
    m = re.search(r'PartialProblemNotSpliceConsensus([35])Prime.*(ADC1G2_\d+)', l)
    if m:
        flag[m.group(2)] = m.group(1)
seq = {}; n = None
for l in open('../75_final/curado.fa'):
    if l[0] == '>': n = l[1:].split()[0]; seq[n] = []
    else: seq[n].append(l.strip())
seq = {k: ''.join(v).upper() for k, v in seq.items()}
rc = lambda s: s.translate(str.maketrans('ACGTN', 'TGCAN'))[::-1]
B = 'TCAG'
AA = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
code = {a+b+c: AA[16*i+4*j+k] for i, a in enumerate(B) for j, b in enumerate(B) for k, c in enumerate(B)}
tr = lambda s: ''.join(code.get(s[i:i+3], 'X') for i in range(0, len(s)-2, 3))
cds = collections.defaultdict(list); mrna = {}; info = {}
for l in open('submissao/Mmer_v2_nomes_ADC1G2.gff3'):
    if l.startswith('#'): continue
    f = l.rstrip('\n').split('\t'); a = dict(x.split('=', 1) for x in f[8].split(';') if '=' in x)
    g = a.get('locus_tag')
    if g not in flag: continue
    if f[2] == 'CDS': cds[g].append((int(f[3]), int(f[4]), f[0], f[6], a.get('product', ''), a.get('exception', '')))
    elif f[2] == 'mRNA':
        mrna[g] = (int(f[3]), int(f[4])); info[g] = a.get('model_evidence', '')
out = open('avaliacao/parciais/contexto.tsv', 'w'); faa = open('avaliacao/parciais/parciais.faa', 'w')
cols = 'gene ponta scaffold inicio fim fita produto n_exons cds_pb dinucleotideo_na_ponta UTR_alem_da_ponta_pb dist_ponta_scaffold_pb N_a_1kb ext_em_fase ATG_interno_perda_pct rna_pct excecao evidencia'.split()
print(*cols, sep='\t', file=out)
for g in sorted(flag):
    v = sorted(cds[g]); s, st = v[0][2], v[0][3]; S = seq[s]; L = len(S)
    iv = [(x[0], x[1]) for x in v]
    q = ''.join(S[a-1:b] for a, b in iv)
    if st == '-': q = rc(q)
    # visão na fita do gene
    T = S if st == '+' else rc(S)
    tiv = iv if st == '+' else sorted((L-b+1, L-a+1) for a, b in iv)
    m = mrna[g] if st == '+' else (L-mrna[g][1]+1, L-mrna[g][0]+1)
    five = flag[g] == '5'
    if five:
        p = tiv[0][0]-1; din = T[p-2:p]; utr = tiv[0][0]-m[0]; dist = p
        ext = 'nada'; k = p-3
        while k >= 0:
            c = T[k:k+3]
            if c == 'ATG': ext = f'ATG {p-k} pb acima'; break
            if c in ('TAA', 'TAG', 'TGA'): ext = f'stop {p-k} pb acima'; break
            if 'N' in c: ext = f'N {p-k} pb acima'; break
            k -= 3
        i = next((i for i in range(0, len(q)-3, 3) if q[i:i+3] == 'ATG'), None)
        loss = '' if i is None else round(100*i/len(q), 1)
        around = T[max(0, p-1000):p+1000]
    else:
        e = tiv[-1][1]; din = T[e:e+2]; utr = m[1]-e; dist = L-e
        r = len(q) % 3; k = e - r; ext = 'nada'
        while k+3 <= L:
            c = T[k:k+3]
            if c in ('TAA', 'TAG', 'TGA'): ext = f'stop {k+3-e} pb abaixo'; break
            if 'N' in c: ext = f'N {k-e} pb abaixo'; break
            k += 3
        loss = ''; around = T[max(0, e-1000):e+1000]
    pct = re.search(r'(\d+)%25 coverage of the annotated genomic feature by RNAseq', info[g])
    print(g, flag[g]+"'", s, iv[0][0], iv[-1][1], st, v[0][4].replace('%2C', ','), len(iv), len(q), din, utr, dist,
          'sim' if 'N'*10 in around else 'não', ext, loss, pct.group(1) if pct else '', v[0][5], info[g].replace('%2C', ',').replace('%25', '%'), sep='\t', file=out)
    print(f'>{g}\n{tr(q)}'.rstrip('*'), file=faa)
print(len(flag), 'genes')
