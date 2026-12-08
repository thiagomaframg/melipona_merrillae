#!/usr/bin/env python3
"""Busca restos de adaptador ONT nos primários brutos antigo e novo, com o mesmo critério. Não altera as montagens.

Busca sensível (blastn-short, >= 18 pb, >= 90%) + motivo exato de 17 pb; o adaptador invertido é o controle de acaso.
"ponta" = a menos de 100 pb de uma extremidade. Os achados internos da montagem nova são comparados com os 7 sítios
que 51-68 leituras confirmaram como sequência genuína (53_triagem_contaminantes/adaptador/internos/sitios.tsv).

Uso (na raiz do projeto):  python3 -I scripts/58_restos_primarios.py
"""
import collections
import concurrent.futures
import os
import re
import subprocess

P = os.getcwd()
D = P + '/57_hifiasm_porechop/restos'
FASTA = {'antiga': P + '/37_grade/C_hc62_nhap6_s040/ont_q25.bp.p_ctg.fa',
         'nova': P + '/57_hifiasm_porechop/C_hc62_nhap6_s040/ont_q25.bp.p_ctg.fa'}
BLAST = os.path.expanduser('~/bin/anaconda3/envs/busco/bin/')
ADAPT = 'CCTGTACTTCGTTCAGTTACGTATTGCT'
MOTIVO = 'GTTCAGTTACGTATTGC'
os.makedirs(D, exist_ok=True)


def rc(x):
    return x[::-1].translate(str.maketrans('ACGT', 'TGCA'))


def fasta(path):
    n, v = None, []
    for l in open(path):
        if l[0] == '>':
            if n is not None:
                yield n, ''.join(v).upper()
            n, v = l[1:].split()[0], []
        else:
            v.append(l.strip())
    yield n, ''.join(v).upper()


open(D + '/consulta.fa', 'w').write(f'>adaptador\n{ADAPT}\n>controle_invertido\n{ADAPT[::-1]}\n')


def busca(nome):
    out = f'{D}/{nome}.blast.tsv'
    if not os.path.exists(out):
        subprocess.run([BLAST + 'makeblastdb', '-in', FASTA[nome], '-dbtype', 'nucl', '-out', f'{D}/db_{nome}'],
                       check=True, stdout=subprocess.DEVNULL)
        subprocess.run([BLAST + 'blastn', '-task', 'blastn-short', '-db', f'{D}/db_{nome}', '-query', D + '/consulta.fa',
                        '-dust', 'no', '-soft_masking', 'false', '-evalue', '1000', '-max_target_seqs', '5000',
                        '-num_threads', '8', '-outfmt', '6 qseqid sseqid sstart send length pident qstart qend',
                        '-out', out + '.tmp'], check=True)
        os.rename(out + '.tmp', out)


with concurrent.futures.ThreadPoolExecutor(2) as ex:
    list(ex.map(busca, FASTA))

seqs = {n: dict(fasta(f)) for n, f in FASTA.items()}
internos_novos = []
print('montagem\tconsulta\tsitios_ponta\tsitios_internos\tcontigs_com_sitio')
for nome in FASTA:
    achados = collections.defaultdict(list)
    for l in open(f'{D}/{nome}.blast.tsv'):
        q, c, x, y, n, pid = l.split()[:6]
        if int(n) >= 18 and float(pid) >= 90:
            a, b = sorted((int(x), int(y)))
            achados[q, c].append((a - 1, b))
    for c, s in seqs[nome].items():
        for q, m in (('adaptador', MOTIVO), ('controle_invertido', MOTIVO[::-1])):
            for alvo in (m, rc(m)):
                achados[q, c] += [(x.start(), x.start() + len(m)) for x in re.finditer(alvo, s)]
    cont = collections.Counter()
    contigs = collections.defaultdict(set)
    with open(f'{D}/{nome}.sitios.tsv', 'w') as o:
        o.write('consulta\tcontig\tinicio\tfim\ttamanho\tlocal\n')
        for (q, c), v in sorted(achados.items()):
            juntos = []
            for a, b in sorted(v):
                if juntos and a <= juntos[-1][1] + 10:
                    juntos[-1][1] = max(juntos[-1][1], b)
                else:
                    juntos.append([a, b])
            tam = len(seqs[nome][c])
            for a, b in juntos:
                local = 'ponta' if a < 100 or tam - b < 100 else 'interno'
                cont[q, local] += 1
                contigs[q].add(c)
                o.write(f'{q}\t{c}\t{a + 1}\t{b}\t{tam}\t{local}\n')
                if nome == 'nova' and q == 'adaptador' and local == 'interno':
                    internos_novos.append((c, a, b, tam))
    for q in ('adaptador', 'controle_invertido'):
        print(nome, q, cont[q, 'ponta'], cont[q, 'interno'], len(contigs[q]), sep='\t')

# sítios genuínos (confirmados por leituras na montagem 51)
linhas = [l.rstrip('\n').split('\t') for l in open(P + '/53_triagem_contaminantes/adaptador/internos/sitios.tsv')]
cab = linhas[0]
genuinos = [x for x in linhas[1:] if x[cab.index('interpretacao')] == 'leituras_confirmam']
ref = dict(fasta(P + '/51_montagem_quebrada/scaffolds.fa'))
trechos = []
for x in genuinos:
    sc, a, b = x[0], int(x[1]) - 1, int(x[2])
    trechos.append((f'{sc}:{a + 1}-{b}', ref[sc][max(0, a - 40):b + 40]))
print(f'\nsítios genuínos de referência: {len(trechos)}')
presentes = set()
print('\ncontig_novo\tinicio\tfim\tdist_ponta\tigual_a_sitio_genuino\tsequencia_com_20pb_de_cada_lado')
for c, a, b, tam in internos_novos:
    s = seqs['nova'][c]
    janela = s[max(0, a - 100):b + 100]
    iguais = [n for n, t in trechos if t in janela or rc(t) in janela]
    presentes.update(iguais)
    print(c, a + 1, b, min(a, tam - b), ','.join(iguais) or '-', s[max(0, a - 20):b + 20], sep='\t')
for n, t in trechos:
    if n not in presentes:
        onde = [c for c, s in seqs['nova'].items() if t in s or rc(t) in s]
        print(f'genuíno {n}: sem correspondência exata entre os achados; trecho presente em: {onde or "nenhum contig"}')
