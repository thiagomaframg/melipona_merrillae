#!/usr/bin/env python3
"""Consenso do satélite de 2523 pb no seminigra: hits quase completos do McapSat01-2523 (capixaba) nos contigs
(43_satelites_busca/blast/q_cap_vs_contigs.tsv: qstart<=150, qend>=2350, id>=75%), extraídos em orientação da query
(mesma fase), amostra aleatória, MSA mafft, consenso por maioria (colunas com >50% gap descartadas).
Uso: consenso_2523.py <N amostra> """
import sys, random, subprocess, collections, os
from Bio.Seq import Seq
N=int(sys.argv[1]); random.seed(1)
P=os.path.expanduser('~/projetos/asf/seminigra'); W=f'{P}/44_repeats_anotacao/work'
hits=[]
for l in open(f'{P}/43_satelites_busca/blast/q_cap_vs_contigs.tsv'):
    q,s,a,b,p,L,qs,qe=l.split()
    if q.startswith('McapSat01') and float(p)>=75 and int(qs)<=150 and int(qe)>=2350: hits.append((s,int(a),int(b)))
print('hits quase completos:',len(hits))
sel=random.sample(hits,min(N,len(hits)))
need=collections.defaultdict(list)
for i,(s,a,b) in enumerate(sel): need[s].append((i,a,b))
seqs={}
cur=None;buf=[]
def flush():
    if cur in need:
        full=''.join(buf).upper()
        for i,a,b in need[cur]:
            x=full[min(a,b)-1:max(a,b)]
            seqs[i]=str(Seq(x).reverse_complement()) if a>b else x
for l in open(f'{P}/41_hic_yahs_C/contigs.fa'):
    if l[0]=='>':
        flush(); cur=l[1:].split()[0]; buf=[]
    else: buf.append(l.strip())
flush()
with open(f'{W}/sat2523_raw.fa','w') as o:
    for i,s in seqs.items(): o.write(f'>h{i}\n{s}\n')
print('extraídas',len(seqs),'comprimento mediano',sorted(len(s) for s in seqs.values())[len(seqs)//2])
subprocess.run(f'mafft --retree 2 --maxiterate 0 --thread 16 {W}/sat2523_raw.fa > {W}/sat2523_msa.fa 2> {W}/mafft.log',shell=True,check=True)
aln={};n=None
for l in open(f'{W}/sat2523_msa.fa'):
    if l[0]=='>': n=l[1:].strip(); aln[n]=[]
    else: aln[n].append(l.strip().upper())
aln={k:''.join(v) for k,v in aln.items()}
L=len(next(iter(aln.values()))); M=len(aln); cons=[]
for j in range(L):
    c=collections.Counter(s[j] for s in aln.values())
    if c['-']/M>0.5: continue
    c.pop('-',None); cons.append(c.most_common(1)[0][0])
cons=''.join(cons); print('consenso',len(cons),'pb  GC %.3f'%((cons.count('G')+cons.count('C'))/len(cons)), 'GATC:',cons.count('GATC'))
open(f'{P}/44_repeats_anotacao/lib/MmerSat01-2523.fa','w').write(f'>MmerSat01-{len(cons)}#Satellite/MmerSat01\n{cons}\n')
