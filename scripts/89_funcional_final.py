#!/usr/bin/env python3
"""Peptídeo-sinal (SignalP 6 / Phobius), 10 domínios Pfam e categorias COG no conjunto codificante final (filtro_v3).
Rodar na raiz do projeto."""
import collections
import csv

csv.field_size_limit(10**7)
A = '80_anotacao/'
tab = list(csv.DictReader(open(A + 'filtro_v3/tabela_funcional_Mmer_v3.tsv'), delimiter='\t', quoting=csv.QUOTE_NONE))
N = len(tab)
assert N == 10553, N
O = '89_manuscrito/tabelas/'

for col in ('SignalP_tipo', 'Phobius_SP'):
    print(col, collections.Counter(r[col] for r in tab))
rec = [r for r in tab if 'nao_recalculado' in (r['SignalP_tipo'], r['Phobius_SP'])]
sp = {r['gene_id'] for r in tab if r['SignalP_tipo'] not in ('-', '', 'nao_recalculado')}
ph = {r['gene_id'] for r in tab if r['Phobius_SP'] not in ('-', '', 'nao_recalculado', 'nao', 'no', 'N', '0')}
tm = [int(r['Phobius_n_TM']) for r in tab if r['Phobius_n_TM'].isdigit()]
linhas = [('coding genes', N), ('not recalculated (extended CDS)', len(rec)),
          ('SignalP 6.0 signal peptide', len(sp)), ('Phobius signal peptide', len(ph)), ('both', len(sp & ph)),
          ('SignalP only', len(sp - ph)), ('Phobius only', len(ph - sp)),
          ('Phobius >=1 TM helix', sum(x >= 1 for x in tm)), ('Phobius >=2 TM helices', sum(x >= 2 for x in tm))]
with open(O + 'peptideo_sinal.tsv', 'w') as o:
    for k, v in linhas:
        o.write('%s\t%d\t%.1f%%\n' % (k, v, 100 * v / N))
print(open(O + 'peptideo_sinal.tsv').read())

prot = {r['protein_id']: r['gene_id'] for r in tab}
IPS = A + 'funcional/interproscan6/interproscan6/Mmer_go_pathways_out/Mmer_proteins_longest.faa.tsv'
dom, desc, com_pfam = collections.defaultdict(set), {}, set()
for l in open(IPS):
    f = l.rstrip('\n').split('\t')
    if f[3] == 'Pfam' and f[0] in prot:
        dom[f[4]].add(prot[f[0]])
        desc[f[4]] = f[5]
        com_pfam.add(prot[f[0]])
with open(O + 'pfam_top10.tsv', 'w') as o:
    o.write('Pfam\tdescription\tgenes\n')
    for k, v in sorted(dom.items(), key=lambda x: (-len(x[1]), x[0]))[:10]:
        o.write('%s\t%s\t%d\n' % (k, desc[k], len(v)))
print('genes com Pfam:', len(com_pfam), 'domínios distintos:', len(dom))
print(open(O + 'pfam_top10.tsv').read())

COG = {'J': 'Translation, ribosomal structure and biogenesis', 'A': 'RNA processing and modification',
       'K': 'Transcription', 'L': 'Replication, recombination and repair', 'B': 'Chromatin structure and dynamics',
       'D': 'Cell cycle control, cell division, chromosome partitioning', 'Y': 'Nuclear structure',
       'V': 'Defense mechanisms', 'T': 'Signal transduction mechanisms', 'M': 'Cell wall/membrane/envelope biogenesis',
       'N': 'Cell motility', 'Z': 'Cytoskeleton', 'W': 'Extracellular structures',
       'U': 'Intracellular trafficking, secretion and vesicular transport',
       'O': 'Posttranslational modification, protein turnover, chaperones', 'C': 'Energy production and conversion',
       'G': 'Carbohydrate transport and metabolism', 'E': 'Amino acid transport and metabolism',
       'F': 'Nucleotide transport and metabolism', 'H': 'Coenzyme transport and metabolism',
       'I': 'Lipid transport and metabolism', 'P': 'Inorganic ion transport and metabolism',
       'Q': 'Secondary metabolites biosynthesis, transport and catabolism', 'R': 'General function prediction only',
       'S': 'Function unknown'}
cog, com_cog, hdr = collections.Counter(), 0, None
for l in open(A + 'funcional/eggnog/Mmer_eggnog.emapper.annotations'):
    if l.startswith('#query'):
        hdr = l.lstrip('#').rstrip('\n').split('\t')
        continue
    if l[0] == '#':
        continue
    r = dict(zip(hdr, l.rstrip('\n').split('\t')))
    if r['query'] in prot and r['COG_category'] not in ('-', ''):
        com_cog += 1
        cog.update(set(r['COG_category']) & set(COG))
with open(O + 'cog_categorias.tsv', 'w') as o:
    o.write('COG\tcategory\tgenes\tpct_of_genes_with_COG\n')
    for k, v in cog.most_common():
        o.write('%s\t%s\t%d\t%.1f\n' % (k, COG[k], v, 100 * v / com_cog))
print('genes com categoria COG:', com_cog)
print(open(O + 'cog_categorias.tsv').read())
