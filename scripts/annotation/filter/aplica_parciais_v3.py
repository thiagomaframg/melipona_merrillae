#!/usr/bin/env python3
"""Aplica a proposta de avaliacao/parciais (aprovada em 04/12/2026) sobre filtro_v2/ (não altera nada lá).
A: estende a CDS de 003845 (5', 390 pb) e 011725 (3', 222 pb); C: 9 genes viram pseudogene; D: 3 viram lncRNA.
Rodar em 80_anotacao/."""
import collections
import csv

grp = {r['gene'].replace('ADC1G2_', 'egapxtmp_'): r['grupo'] for r in csv.DictReader(open('avaliacao/parciais/classificacao.tsv'), delimiter='\t')}
A = {'egapxtmp_003845': 390, 'egapxtmp_011725': 222}
assert {g for g, k in grp.items() if k == 'A'} == set(A)
C = {g for g, k in grp.items() if k == 'C'}
D = {g for g, k in grp.items() if k == 'D'}
assert (len(C), len(D)) == (9, 3)

seq = {}; n = None
for l in open('../75_final/curado.fa'):
    if l[0] == '>': n = l[1:].split()[0]; seq[n] = []
    else: seq[n].append(l.strip())
seq = {k: ''.join(v).upper() for k, v in seq.items()}
rc = lambda s: s.translate(str.maketrans('ACGTN', 'TGCAN'))[::-1]
B = 'TCAG'
AA = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG'
code = {a+b+c: AA[16*i+4*j+k] for i, a in enumerate(B) for j, b in enumerate(B) for k, c in enumerate(B)}

def parse(s):
    return [tuple(x.split('=', 1)) for x in s.rstrip(';').split(';') if '=' in x]

def join(kv):
    return ';'.join(f'{k}={v}' for k, v in kv)

PROT = {'Ontology_term', 'Dbxref', 'SignalP', 'Phobius_SP', 'Phobius_nTM', 'Phobius_TM', 'partial', 'start_range', 'end_range',
        'orig_protein_id', 'orig_transcript_id', 'product', 'Note', 'exception'}
prot_new = {}

def processa(ent, sai):
    lines = open(ent).read().split('\n')
    # lado a estender de cada gene A: 5' na fita '-' e 3' na fita '-' (os dois são '-')
    old = {}
    ntx = collections.Counter()
    for ln in lines:
        f = ln.split('\t')
        if len(f) < 9: continue
        a = dict(parse(f[8])); g = a.get('locus_tag')
        if f[2] == 'gene' and g in A:
            assert f[6] == '-'
            old[g] = (int(f[3]), int(f[4]), f[0])
        if g in C | D and f[2] not in ('gene', 'exon', 'CDS'):
            assert f[2] == 'mRNA'
            ntx[g] += 1
    assert set(ntx) == C | D and set(ntx.values()) == {1}
    out = []; vistos = collections.Counter(); cds = collections.defaultdict(list)
    for ln in lines:
        f = ln.split('\t')
        if len(f) < 9 or ln.startswith('#'):
            out.append(ln); continue
        kv = parse(f[8]); a = dict(kv); g = a.get('locus_tag')
        if g in A:
            lo, hi, s = old[g]
            if g == 'egapxtmp_003845':      # 5' (fita -): coordenada maior
                if int(f[4]) == hi: f[4] = str(hi + A[g])
            else:                            # 3' (fita -): coordenada menor
                if int(f[3]) == lo: f[3] = str(lo - A[g])
            drop = {'partial', 'start_range', 'end_range', 'SignalP', 'Phobius_SP', 'Phobius_nTM', 'Phobius_TM'}
            f[8] = join([(k, v) for k, v in kv if k not in drop])
            if f[2] == 'CDS': cds[g].append((int(f[3]), int(f[4]), f[7], s))
        elif g in C | D:
            if f[2] == 'CDS':
                vistos['CDS'] += 1; continue
            keep = [(k, v) for k, v in kv if k not in PROT]
            if f[2] == 'gene':
                keep = [(k, ('pseudogene' if g in C else 'lncRNA') if k == 'gene_biotype' else v) for k, v in keep]
                if g in C:
                    f[2] = 'pseudogene'; keep.append(('pseudo', 'true'))
                else:
                    keep = [(k, v) for k, v in keep if k != 'description']
                vistos[grp[g]] += 1
            elif g in C:
                keep.append(('pseudo', 'true'))
            else:
                if f[2] == 'mRNA': f[2] = 'lncRNA'
                keep = [(k, 'ncRNA' if k == 'gbkey' else v) for k, v in keep]
                keep.append(('product', 'uncharacterized lncRNA'))
            f[8] = join(keep)
        out.append('\t'.join(f))
    assert vistos['C'] == 9 and vistos['D'] == 3, vistos
    open(sai, 'w').write('\n'.join(out))
    for g, v in cds.items():
        v.sort()
        q = rc(''.join(seq[x[3]][x[0]-1:x[1]] for x in v))
        p = ''.join(code.get(q[i:i+3], 'X') for i in range(0, len(q), 3))
        assert len(q) % 3 == 0 and p[0] == 'M' and p[-1] == '*' and p.count('*') == 1, (g, p)
        prot_new[g] = p[:-1]
    assert set(prot_new) == set(A)
    print(sai, 'ok;', dict(vistos))

processa('filtro_v2/Mmer_egapx_v2.gff3', 'filtro_v3/Mmer_egapx_v3.gff3')
processa('filtro_v2/Mmer_egapx_v2_funcional.gff3', 'filtro_v3/Mmer_egapx_v3_funcional.gff3')

# proteínas (isoforma mais longa)
recs = []
for l in open('filtro_v2/Mmer_proteins_longest_v2.faa'):
    if l[0] == '>': recs.append([l, []])
    else: recs[-1][1].append(l.strip())
n = 0
with open('filtro_v3/Mmer_proteins_longest_v3.faa', 'w') as o:
    for head, s in recs:
        g = head[1:].split()[0].rsplit('-P', 1)[0]
        if g in C | D: continue
        s = ''.join(s)
        if g in A:
            old_s = s.rstrip('*'); new = prot_new[g]
            assert (new.endswith(old_s) if g == 'egapxtmp_003845' else new.startswith(old_s)), g
            print(g, len(old_s), '->', len(new), 'aa')
            s = new
        o.write(head + ''.join(s[i:i+60] + '\n' for i in range(0, len(s), 60))); n += 1
print('proteínas', len(recs), '->', n)

# tabela funcional
n = k = 0
with open('filtro_v3/tabela_funcional_Mmer_v3.tsv', 'w') as o:
    for i, line in enumerate(open('filtro_v2/tabela_funcional_Mmer_v2.tsv')):
        f = line.rstrip('\n').split('\t')
        if i == 0: head = f
        elif f[0] in C | D: n += 1; continue
        elif f[0] in A:
            for j, c in enumerate(head):
                if c.startswith(('SignalP', 'Phobius')): f[j] = 'nao_recalculado'
        o.write('\t'.join(f) + '\n'); k += bool(i)
print('tabela: removidas', n, 'ficaram', k)

acao = {'A': 'CDS estendida', 'C': 'pseudogene', 'D': 'lncRNA (CDS retirada)'}
with open('filtro_v3/genes_alterados_v3.tsv', 'w') as o:
    o.write('gene_id\tgrupo\tacao\n')
    for g, c in sorted(grp.items(), key=lambda x: (x[1], x[0])):
        if c in acao: o.write(f'{g}\t{c}\t{acao[c]}\n')
