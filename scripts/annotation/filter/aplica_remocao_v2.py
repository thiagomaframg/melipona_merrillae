#!/usr/bin/env python3
"""Remove os genes de avaliacao/marcados/proposta_remover.tsv (aprovado em 03/12/2026).
Lê filtro/ (não altera nada lá) e escreve em filtro_v2/. Rodar em 80_anotacao/."""
import csv

rm = {r['gene_id']: r['motivo'] for r in csv.DictReader(open('avaliacao/marcados/proposta_remover.tsv'), delimiter='\t')}

def attrs(s):
    return dict(kv.split('=', 1) for kv in s.rstrip(';').split(';') if '=' in kv)

def filtra_gff(ent, sai, fora=None):
    ids = set(); vistos = set(); n = 0
    out = open(sai, 'w'); rem = open(fora, 'w') if fora else None
    if rem: rem.write('##gff-version 3\n')
    for line in open(ent):
        f = line.rstrip('\n').split('\t')
        if line[0] == '#' or len(f) < 9:
            out.write(line); continue
        a = attrs(f[8])
        tira = a.get('locus_tag') in rm or any(p in ids for p in a.get('Parent', '').split(','))
        if tira:
            if 'ID' in a: ids.add(a['ID'])
            if f[2] == 'gene': vistos.add(a.get('locus_tag'))
            n += 1
            if rem: rem.write(line)
        else:
            out.write(line)
    assert vistos == set(rm), (ent, len(vistos), set(rm) - vistos)
    # nenhum filho pode ter ficado sem pai
    seen = set(); orf = 0
    for line in open(sai):
        f = line.rstrip('\n').split('\t')
        if line[0] == '#' or len(f) < 9: continue
        a = attrs(f[8])
        if 'ID' in a: seen.add(a['ID'])
    for line in open(sai):
        f = line.rstrip('\n').split('\t')
        if line[0] == '#' or len(f) < 9: continue
        p = attrs(f[8]).get('Parent')
        if p and any(x not in seen for x in p.split(',')): orf += 1
    print(sai, 'genes removidos', len(vistos), 'linhas removidas', n, 'órfãos', orf)

filtra_gff('filtro/Mmer_egapx_filtrado.gff3', 'filtro_v2/Mmer_egapx_v2.gff3', 'filtro_v2/Mmer_egapx_v2_removidos.gff3')
filtra_gff('filtro/Mmer_egapx_filtrado_funcional.gff3', 'filtro_v2/Mmer_egapx_v2_funcional.gff3')

# proteínas (isoforma mais longa) e tabela funcional
n = k = 0; w = True
with open('filtro_v2/Mmer_proteins_longest_v2.faa', 'w') as o:
    for line in open('filtro/Mmer_proteins_longest_filtrado.faa'):
        if line[0] == '>':
            w = line[1:].split()[0].rsplit('-P', 1)[0] not in rm
            n += 1; k += w
        if w: o.write(line)
print('proteínas', n, '->', k)

n = k = 0
with open('filtro_v2/tabela_funcional_Mmer_v2.tsv', 'w') as o:
    for i, line in enumerate(open('filtro/tabela_funcional_Mmer.tsv')):
        if i and line.split('\t', 1)[0] in rm: n += 1; continue
        o.write(line); k += bool(i)
print('tabela: removidas', n, 'ficaram', k)

with open('filtro_v2/genes_removidos_v2.tsv', 'w') as o:
    o.write('gene_id\tetapa\tmotivo\n')
    for i, line in enumerate(open('filtro/genes_removidos.tsv')):
        f = line.rstrip('\n').split('\t')
        if f[0].startswith('egapxtmp'): o.write(f'{f[0]}\tfiltro_01-12\t{f[1] if len(f) > 1 else ""}\n')
    for g, m in rm.items(): o.write(f'{g}\trevisao_03-12\t{m}\n')

with open('filtro_v2/genes_marcados_v2.tsv', 'w') as o:
    o.write('gene_id\tmarca\tclasse_revisao\tmotivo\n')
    for r in csv.DictReader(open('avaliacao/marcados/marcados_120_classificados.tsv'), delimiter='\t'):
        if r['gene_id'] not in rm: o.write('\t'.join([r['gene_id'], r['marca'], r['classe'], r['motivo']]) + '\n')
