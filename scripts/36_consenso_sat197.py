#!/usr/bin/env python3
"""Consenso do satélite de ~197 pb de seminigra a partir dos monômeros do TRF (32_investigacao/trf/{alto,medio}.trf.txt).
Passos: (1) monômeros com período 195-199; (2) orientação e rotação para uma fase comum usando blastn contra uma
referência duplicada (o monômero com maior identidade ao McapSat02-197); (3) MSA com mafft; (4) consenso por maioria
(colunas com >50% de gap são descartadas); (5) identidade de cada monômero ao consenso.
Uso: 36_consenso_sat197.py <dir_saida> <dir_trabalho>
"""
import sys, os, subprocess, collections, statistics
from Bio.Seq import Seq

out, tmp = sys.argv[1], sys.argv[2]
os.makedirs(out, exist_ok=True); os.makedirs(tmp, exist_ok=True)
P = os.path.expanduser('~/projetos/asf/seminigra')
T = f'{P}/32_investigacao/trf'
SAT02 = os.path.expanduser('~/projetos/asf/capixaba/satelites/McapSat02-197.fasta')

def sh(cmd):
    return subprocess.run(cmd, shell=True, check=True, capture_output=True, text=True).stdout

# 1) monômeros
mons = []
for f in ('alto', 'medio'):
    for line in open(f'{T}/{f}.trf.txt'):
        if line.startswith('@'): continue
        x = line.split()
        if len(x) >= 14 and 195 <= int(x[2]) <= 199:
            mons.append(x[13].upper())
print('monômeros TRF (período 195-199):', len(mons))
with open(f'{tmp}/mons_raw.fa', 'w') as fh:
    for i, s in enumerate(mons): fh.write(f'>m{i}\n{s}\n')

# 2a) referência = monômero de maior identidade x comprimento ao McapSat02-197
sh(f'makeblastdb -in {SAT02} -dbtype nucl -out {tmp}/sat02 -logfile /dev/null')
res = sh(f'blastn -query {tmp}/mons_raw.fa -db {tmp}/sat02 -outfmt "6 qseqid pident length qlen" -num_threads 8')
best = {}
for l in res.splitlines():
    q, pid, ln, ql = l.split(); pid, ln, ql = float(pid), int(ln), int(ql)
    sc = pid * ln / ql
    if q not in best or sc > best[q]: best[q] = sc
ref_id = max(best, key=best.get)
ref = mons[int(ref_id[1:])]
print('referência', ref_id, 'len', len(ref), 'score', round(best[ref_id], 1))
with open(f'{tmp}/ref2.fa', 'w') as fh: fh.write(f'>ref2\n{ref}{ref}\n')
sh(f'makeblastdb -in {tmp}/ref2.fa -dbtype nucl -out {tmp}/ref2 -logfile /dev/null')

# 2b) orientar (strand do melhor hit) e rotacionar para a fase da referência
res = sh(f'blastn -query {tmp}/mons_raw.fa -db {tmp}/ref2 -task blastn -evalue 1e-5 -outfmt "6 qseqid sstrand length qstart qend sstart send" -num_threads 8')
besthit = {}
for l in res.splitlines():
    q, strand, ln, qs, qe, ss, se = l.split(); ln = int(ln)
    if q not in besthit or ln > besthit[q][1]:
        besthit[q] = (strand, ln, int(qs), int(qe), int(ss), int(se))
L = len(ref)
oriented = {}
for i, s in enumerate(mons):
    h = besthit.get(f'm{i}')
    if not h or h[1] < 100: continue            # sem âncora confiável
    strand = h[0]
    if strand == 'minus':
        s = str(Seq(s).reverse_complement())
        # recalcula a posição no novo sentido: qs' = len-qe+1 ; ss' = menor coord do subject
        qs = len(s) - h[3] + 1; ss = min(h[4], h[5])
    else:
        qs = h[2]; ss = min(h[4], h[5])
    i0 = (qs - 1) - ((ss - 1) % L)               # posição do monômero que alinha ao início da referência
    i0 %= len(s)
    oriented[f'm{i}'] = s[i0:] + s[:i0]
print('monômeros orientados/rotacionados:', len(oriented), 'de', len(mons))
with open(f'{out}/monomeros_orientados.fa', 'w') as fh:
    for k, s in oriented.items(): fh.write(f'>{k}\n{s}\n')

# 3) MSA
sh(f'mafft --auto --thread 8 --quiet {out}/monomeros_orientados.fa > {out}/monomeros.msa.fa 2> {tmp}/mafft.err')
aln = {}; name = None
for l in open(f'{out}/monomeros.msa.fa'):
    l = l.rstrip()
    if l.startswith('>'): name = l[1:]; aln[name] = []
    else: aln[name].append(l.upper())
aln = {k: ''.join(v) for k, v in aln.items()}
ncol = len(next(iter(aln.values())))

# 4) consenso por maioria; colunas com >50% de gap descartadas
cons = []
for c in range(ncol):
    cnt = collections.Counter(s[c] for s in aln.values())
    gap = cnt.pop('-', 0)
    if gap > len(aln) / 2: continue
    cons.append(cnt.most_common(1)[0][0])
cons = ''.join(cons)
print('consenso: comprimento', len(cons))
with open(f'{out}/Sat196_seminigra.fasta', 'w') as fh:
    fh.write(f'>Sat196-seminigra#Satellite/Sat196 n={len(aln)} len={len(cons)}\n{cons}\n')

# 5) identidade de cada monômero ao consenso (coluna a coluna, na MSA, ignorando colunas descartadas)
keep = []
for c in range(ncol):
    cnt = collections.Counter(s[c] for s in aln.values())
    if cnt.get('-', 0) <= len(aln) / 2: keep.append(c)
ids = []
for s in aln.values():
    m = sum(1 for j, c in enumerate(keep) if s[c] == cons[j])
    ids.append(100 * m / len(keep))
ids.sort()
q = lambda p: ids[int(p * (len(ids) - 1))]
print(f'identidade ao consenso: mediana {statistics.median(ids):.1f}%  P10 {q(0.1):.1f}%  P90 {q(0.9):.1f}%  min {ids[0]:.1f}%')
