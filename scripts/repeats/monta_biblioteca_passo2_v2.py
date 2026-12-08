#!/usr/bin/env python3
"""Biblioteca do passo 2, versão 2 (curadoria manual aprovada pelo usuário em 2026-11-27).

rnd-4_family-799 (rRNA, 6437 pb) começa com uma variante repetida relacionada ao MmerSat04
(posições 1-183; os genes 18S e 5.8S começam em 1370). Na v1 esse trecho levava ~0,34 Mb dos
arrays do MmerSat04 para a classe rRNA. Aqui:
  - a família passa a ser as posições 184-6437 (classe rRNA mantida);
  - o trecho 1-183 entra como MmerSat04-var183 (#Satellite/MmerSat04).
Lê ../lib/Mmer_passo2.fa e grava ../lib/Mmer_passo2_v2.fa.
"""
W = '/home/thiagomafra/projetos/asf/seminigra/44_repeats_anotacao'
FAM, CORTE = 'rnd-4_family-799', 183

recs = []
for l in open(W + '/lib/Mmer_passo2.fa'):
    if l[0] == '>':
        recs.append([l[1:].rstrip('\n'), ''])
    else:
        recs[-1][1] += l.strip()

alvo = [r for r in recs if r[0].split('#')[0] == FAM]
assert len(alvo) == 1 and len(alvo[0][1]) == 6437
seg = alvo[0][1][:CORTE]
alvo[0][1] = alvo[0][1][CORTE:]
recs.append(['MmerSat04-var183#Satellite/MmerSat04', seg])

with open(W + '/lib/Mmer_passo2_v2.fa', 'w') as o:
    for h, s in recs:
        o.write(f'>{h}\n')
        for i in range(0, len(s), 60):
            o.write(s[i:i + 60] + '\n')
print(f'{len(recs)} sequências; {FAM}: {len(alvo[0][1])} pb; MmerSat04-var183: {len(seg)} pb')
print(seg)
