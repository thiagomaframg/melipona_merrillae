#!/usr/bin/env python3
"""Cópia de 44_repeats_anotacao/scripts/lift_scaffolds.py para 75_final (só mudam as entradas e a saída).

Converte a anotação de repetições dos contigs para os scaffolds.

Entradas: AGP e FASTA de 49_mitocondria/07_montagem_sem_organela; .out do passo 1 e do passo 2 v2.
Para outra montagem: variáveis AGP (componentes = contigs originais, aceita coordenadas parciais), FASTA e OUT.
Saídas (padrão 44_repeats_anotacao/scaffolds_v2):
  Mmer_scaffolds.repeats.out           os dois passos reunidos, formato RepeatMasker (IDs do passo 2 deslocados)
  Mmer_scaffolds.repeats.gff3          idem em GFF3; famílias intra-array (critério B) marcadas
  Mmer_scaffolds.softmask.fasta        repetições em minúsculas
  categorias.tsv                       cenário B com percentuais sobre a montagem de scaffolds
"""
import csv
import os

P = '/home/thiagomafra/projetos/asf/seminigra'
W = P + '/44_repeats_anotacao'
M = P + '/49_mitocondria/07_montagem_sem_organela'
OUT = os.environ.get('OUT', P + '/75_final/repeticoes')
AGP = os.environ.get('AGP', P + '/75_final/curado.agp')
FASTA = os.environ.get('FASTA', P + '/75_final/curado.fa')
OUTS = [P + '/75_final/repeats/passo1.out', P + '/75_final/repeats/passo2.out']
os.makedirs(OUT, exist_ok=True)

pos, ordem, slen = {}, [], {}
for l in open(AGP):
    if l[0] == '#' or not l.strip():
        continue
    f = l.rstrip('\n').split('\t')
    if f[0] not in slen:
        ordem.append(f[0])
    slen[f[0]] = max(slen.get(f[0], 0), int(f[2]))
    if f[4] == 'W':
        assert f[8] in '+-', f
        # (início e fim no contig, scaffold, deslocamento no scaffold, fita)
        pos.setdefault(f[5], []).append((int(f[6]), int(f[7]), f[0], int(f[1]) - 1, f[8]))
rank = {s: i for i, s in enumerate(ordem)}

clen, c = {}, None
for l in open(P + '/75_final/contigs.fa'):
    if l[0] == '>':
        c = l[1:].split()[0]
        clen[c] = 0
    else:
        clen[c] += len(l.strip())
for c, v in pos.items():
    assert all(1 <= a <= z <= clen[c] for a, z, *_ in v), (c, clen[c], v)
removidos = set(clen) - set(pos)
print(f'{len(pos)} contigs em {len(ordem)} scaffolds; fora da montagem: {sorted(removidos)}')

intra = {r['familia'] for r in csv.DictReader(open(P + '/75_final/repeats/tabelas/familias_intra_array.tsv'), delimiter='\t')
         if r['intra_B'] == '1'}

recs, base, fora, cruzam, cabecalho = [], 0, 0, 0, []
for passo, path in enumerate(OUTS, 1):
    maior = 0
    with open(path) as fh:
        for i, l in enumerate(fh):
            if i < 3:
                if passo == 1:
                    cabecalho.append(l)
                continue
            f = l.split()
            if len(f) < 15:
                continue
            ident = int(f[14])
            maior = max(maior, ident)
            if f[4] not in pos:
                fora += 1
                continue
            b, e = int(f[5]), int(f[6])
            parte = [p for p in pos[f[4]] if p[0] <= b and e <= p[1]]
            if not parte:
                cruzam += 1
                continue
            a, z, s, off, o = parte[0]
            n, b, e = z - a + 1, b - a + 1, e - a + 1
            if o == '-':
                b, e = n - e + 1, n - b + 1
                f[8] = 'C' if f[8] == '+' else '+'
                f[11], f[13] = f[13], f[11]
            b, e = b + off, e + off
            f[4], f[5], f[6], f[7] = s, str(b), str(e), f'({slen[s] - e})'
            f[14] = str(ident + base)
            recs.append((rank[s], b, e, passo, f))
    base += maior
recs.sort(key=lambda r: r[:3])
print(f'{len(recs)} anotações convertidas; {fora} em contigs removidos; {cruzam} cruzam uma quebra ou trecho ausente')

with open(OUT + '/Mmer_scaffolds.repeats.out', 'w') as o:
    o.writelines(cabecalho)
    for *_, f in recs:
        o.write('{:>6} {:>5} {:>4} {:>4}  {:<14} {:>10} {:>10} {:>12} {} {:<22} {:<22} {:>7} {:>7} {:>7} {:>7}{}\n'
                .format(*f[:15], ' ' + f[15] if len(f) > 15 else ''))

with open(OUT + '/Mmer_scaffolds.repeats.gff3', 'w') as o:
    o.write('##gff-version 3\n')
    for s in ordem:
        o.write(f'##sequence-region {s} 1 {slen[s]}\n')
    for k, (_, b, e, passo, f) in enumerate(recs, 1):
        fita = '-' if f[8] == 'C' else '+'
        # .out: fita '+' = início, fim, (resto); fita 'C' = (resto), fim, início
        rb, re_ = (f[13], f[12]) if f[8] == 'C' else (f[11], f[12])
        attr = (f'ID=rep{k};Name={f[9]};class={f[10]};Target={f[9]} {min(int(rb), int(re_))} {max(int(rb), int(re_))};'
                f'perc_div={f[1]};rm_pass={passo};rm_id={f[14]}')
        if f[9] in intra:
            attr += ';intra_array_family=yes'
        tipo = 'satellite_DNA' if f[10].startswith('Satellite') else 'repeat_region'
        o.write(f'{f[4]}\tRepeatMasker\t{tipo}\t{b}\t{e}\t{f[0]}\t{fita}\t.\t{attr}\n')

iv = {}
for _, b, e, _, f in recs:
    iv.setdefault(f[4], []).append((b - 1, e))


def fasta(path):
    n, s = None, []
    for l in open(path):
        if l[0] == '>':
            if n:
                yield n, ''.join(s)
            n, s = l[1:].split()[0], []
        else:
            s.append(l.strip())
    yield n, ''.join(s)


masc = total = 0
with open(OUT + '/Mmer_scaffolds.softmask.fasta', 'w') as o:
    for nome, seq in fasta(FASTA):
        assert len(seq) == slen[nome], nome
        a = bytearray(seq.upper().encode())
        for b, e in iv.get(nome, []):
            a[b:e] = a[b:e].lower()
        x = a.decode()
        masc += sum(map(str.islower, x))
        total += len(x)
        o.write(f'>{nome}\n')
        for i in range(0, len(x), 60):
            o.write(x[i:i + 60] + '\n')
print(f'soft-mask: {masc} pb em minúsculas de {total} ({100 * masc / total:.3f}%)')

with open(OUT + '/categorias.tsv', 'w') as o:
    o.write('categoria\tpb\tpct_scaffolds\n')
    nao = total
    for r in csv.DictReader(open(P + '/75_final/repeats/tabelas/categorias.tsv'), delimiter='\t'):
        if r['categoria'] in ('Contigs da organela', 'Não anotado'):
            continue
        v = int(r['B_pb'])
        o.write(f"{r['categoria']}\t{v}\t{100 * v / total:.3f}\n")
        if r['categoria'] == 'Total repetitivo (sem organela)':
            nao = total - v
    o.write(f'Não anotado (inclui lacunas)\t{nao}\t{100 * nao / total:.3f}\n')
