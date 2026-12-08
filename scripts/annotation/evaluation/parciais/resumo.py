#!/usr/bin/env python3
"""Monta classificacao.tsv e RESUMO.md a partir das tabelas desta pasta (grupos definidos após leitura dos resultados)."""
import csv, collections, statistics
ctx = list(csv.DictReader(open('contexto.tsv'), delimiter='\t'))
up = {l.split('\t')[0]: l.rstrip('\n').split('\t') for l in open('montante.tsv') if l.startswith('ADC')}
ont = {r['gene']: r for r in csv.DictReader(open('ont_stop.tsv'), delimiter='\t')}
H = collections.defaultdict(list)
for l in open('diamond_insecta_trembl.tsv'):
    x = l.rstrip('\n').split('\t'); H[x[0]].append(x)
G = {'A': 'pode ser completado', 'B': 'proteína cobre os homólogos; falta só o início', 'C': 'falta parte dos homólogos (fragmento ou interrompido)', 'D': 'sem homólogo informativo'}
grp = {}
for k, ids in {'A': '003845 011725', 'B': '001901 001959 002240 002629 003748 004123 004964 006412 008134 008659 009225 010201 011853',
               'C': '001371 001385 002420 003789 003848 005320 008939 009524 010078', 'D': '001094 003599 005266'}.items():
    for i in ids.split(): grp['ADC1G2_' + i] = k
assert set(grp) == {r['gene'] for r in ctx}
rows = []
for r in sorted(ctx, key=lambda r: (grp[r['gene']], r['gene'])):
    g = r['gene']; h = H[g][:15]
    if h:
        m = statistics.median((int(x[7])-int(x[5])) if r['ponta'] == "5'" else (int(x[9])-int(x[8]))-(int(x[4])-int(x[6])) for x in h)
        best = h[0][11].split(' ', 1)[1].split(' OS=')[0]; ident = h[0][2]; falta = f'{m:.0f}'
    else:
        best = ident = falta = '-'
    d = up[g][2].replace('RNA dentro ', '').replace(' fora ', '/')
    rows.append([g, grp[g], r['ponta'], r['produto'], str(int(r['cds_pb'])//3), best, ident, falta, d, r['ext_em_fase'], up[g][3]])
head = 'gene grupo ponta produto_atual aa melhor_hit identidade_pct falta_mediana_aa RNA_dentro/fora limite_na_ponta parte_faltante_melhor_hit'.split()
with open('classificacao.tsv', 'w') as f:
    for x in [head] + rows: print(*x, sep='\t', file=f)
n = collections.Counter(grp.values())
md = ['# Revisão dos 27 parciais fora de sítio de splice (04/12/2026)', '',
      'Nada foi alterado na anotação nem no depósito. Origem: `PartialProblemNotSpliceConsensus*` em `submissao/run5/Mmer.val`.', '',
      '## Achados gerais', '',
      '- Em nenhum dos 27 a ponta incompleta termina em AG/GT; não há lacuna (N) a menos de 1 kb.',
      f'- Dos 5\', {len(ont)} têm um códon de parada em fase pouco acima do início atual, e ele está nas leituras ONT',
      '  (`ont_stop.tsv`): não é erro de consenso nessas três bases. Exceção parcial: em `ADC1G2_002420`, 27 de 53 leituras têm',
      '  TGG (Trp) em vez de TGA (variação entre haplótipos); há outra parada 6 códons acima.',
      '- `ADC1G2_003845` e `ADC1G2_011725` têm fase aberta contínua além da ponta.', '',
      '## Grupos', '', '| Grupo | Genes | Proposta (não aplicada) |', '|---|---:|---|',
      f"| A. {G['A']} | {n['A']} | estender a CDS: 003845 até o ATG 390 pb acima (106 → 236 aa); 011725 até a parada 222 pb abaixo (694 → 767 aa) |",
      f"| B. {G['B']} | {n['B']} | manter como parciais, aceitando o aviso |",
      f"| C. {G['C']} | {n['C']} | marcar como pseudogene |",
      f"| D. {G['D']} | {n['D']} | tirar a CDS (gene passa a ncRNA) |", '',
      '## Genes', '', '"Falta" = mediana, nos 15 melhores hits do TrEMBL de insetos, de resíduos do homólogo além da ponta (negativo: a nossa',
      'proteína passa do homólogo). "RNA" = profundidade nos 50 pb de cada lado da ponta (dentro/fora, soma das 3 amostras).', '',
      '| Gene | Grupo | Ponta | códons | Melhor hit | id% | Falta | RNA |', '|---|---|---|---:|---|---:|---:|---|']
md += [f'| {x[0]} | {x[1]} | {x[2]} | {x[4]} | {x[5][:55]} | {x[6]} | {x[7]} | {x[8]} |' for x in rows]
md += ['', '## Limites', '',
       '- A divisão entre os grupos B e C foi feita por mim a partir da mediana (cerca de 25 aa) e dos alinhamentos; 009524',
       '  (37 aa, separados por uma única parada) ficou em C. Em 001901, 002629 e 011853 o melhor hit é bem mais longo que os demais.',
       '- As extensões do grupo A foram conferidas só pela fase de leitura e pelo alinhamento; sítios, genes vizinhos e o',
       '  `table2asn` ainda não foram testados. Não conferi se algum dos genes dos grupos C e D conta no BUSCO.', '',
       '## Arquivos', '', '`classificacao.tsv`, `contexto.tsv`, `montante.tsv`, `ont_stop.tsv`, `diamond_insecta_*.tsv`, `parciais.faa`;',
       'scripts `contexto.py`, `montante.py` (rodar em `80_anotacao/`), `ont_stop.py` (raiz do projeto), `resumo.py` (nesta pasta);',
       '`tmp_*` são temporários do `montante.py`.']
open('RESUMO.md', 'w').write('\n'.join(md) + '\n')
print(dict(n))
