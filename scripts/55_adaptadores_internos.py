#!/usr/bin/env python3
"""Confere com as leituras ONT os restos de adaptador no interior da montagem. Não altera a montagem.

Sítios: (a) os internos do FCS-adaptor; (b) achados de uma busca blastn-short (>= 18 pb, >= 90%) fora dos
trechos do FCS, com o adaptador invertido como controle de acaso.

Uso (na raiz do projeto):  python3 -I scripts/55_adaptadores_internos.py
0. busca sensível do adaptador na montagem;
1. de 53_triagem_contaminantes/reads.paf.gz, separa as leituras que encostam em cada sítio;
2. realinha essas leituras contra a montagem inteira com alinhamento de bases (minimap2 -c --eqx);
3. por sítio, conta leituras que atravessam (com ou sem o adaptador) e leituras cujo alinhamento para ali.
"""
import collections
import gzip
import json
import os
import re
import subprocess

P = os.getcwd()
W = P + '/53_triagem_contaminantes'
D = W + '/adaptador/internos'
ASM = P + '/51_montagem_quebrada/scaffolds.fa'
READS = P + '/02_trim/ont/ONT_clean.q25.l1000.fa.gz'
MM = '/opt/apps/minimap2/minimap2'
FLANCO = 500         # pb exigidos de cada lado (menos, se a ponta do scaffold estiver mais perto)
PERTO = 200          # distância do sítio para contar fim de alinhamento
SOBRA = 500          # pb da leitura sem alinhar para contar como interrompida
os.makedirs(D, exist_ok=True)

sitios = []
for l in open(W + '/adaptador/saida/skipped_trims.jsonl'):
    j = json.loads(l)
    for s in j['spans']:
        a, b = int(s['range']['start']), int(s['range']['stop'])
        sitios.append((j['seqId'], a - 1, b, int(j['seqLength'])))   # 0-based, meio aberto
sitios = [x + ('fcs',) for x in sitios]

# busca sensível
BLAST = os.path.expanduser('~/bin/anaconda3/envs/busco/bin/')
ADAPT = 'CCTGTACTTCGTTCAGTTACGTATTGCT'
if not os.path.exists(D + '/busca_sensivel.tsv'):
    open(D + '/consulta.fa', 'w').write(f'>adaptador\n{ADAPT}\n>controle_invertido\n{ADAPT[::-1]}\n')
    subprocess.run([BLAST + 'makeblastdb', '-in', ASM, '-dbtype', 'nucl', '-out', D + '/db_montagem'],
                   check=True, stdout=subprocess.DEVNULL)
    subprocess.run([BLAST + 'blastn', '-task', 'blastn-short', '-db', D + '/db_montagem', '-query', D + '/consulta.fa',
                    '-dust', 'no', '-soft_masking', 'false', '-evalue', '1000', '-max_target_seqs', '5000',
                    '-num_threads', '8', '-outfmt', '6 qseqid sseqid sstart send length pident qstart qend',
                    '-out', D + '/busca_sensivel.tsv'], check=True)
fcs = collections.defaultdict(list)
for l in open(W + '/adaptador/saida/fcs_adaptor_report.txt'):
    if l[0] != '#':
        f = l.split('\t')
        fcs[f[0]] += [tuple(map(int, x.split('..'))) for x in f[3].split(',')]
comp = {}
for l in open(P + '/51_montagem_quebrada/scaffolds.agp'):
    if l[0] != '#':
        f = l.split('\t')
        comp[f[0]] = max(comp.get(f[0], 0), int(f[2]))
controle = 0
extras = collections.defaultdict(list)
for l in open(D + '/busca_sensivel.tsv'):
    q, sc, x, y, n, pid = l.split()[:6]
    a, b = sorted((int(x), int(y)))
    if int(n) < 18 or float(pid) < 90:
        continue
    if q != 'adaptador':
        controle += 1
    elif not any(a <= v + 10 and b >= u - 10 for u, v in fcs.get(sc, ())):
        extras[sc].append((a - 1, b))
for sc, v in extras.items():
    juntos = []
    for a, b in sorted(v):
        if juntos and a <= juntos[-1][1] + 10:
            juntos[-1][1] = max(juntos[-1][1], b)
        else:
            juntos.append([a, b])
    sitios += [(sc, a, b, comp[sc], 'busca') for a, b in juntos]
print(f'sítios do FCS: {sum(x[4] == "fcs" for x in sitios)}; da busca sensível: '
      f'{sum(x[4] == "busca" for x in sitios)}; achados do controle invertido (acaso): {controle}')

por_sc = collections.defaultdict(list)
for i, s in enumerate(sitios):
    por_sc[s[0]].append(i)

if not os.path.exists(D + '/leituras.fa'):
    ids = set()
    with gzip.open(W + '/reads.paf.gz', 'rt') as fh:
        for l in fh:
            f = l.split('\t', 9)
            for i in por_sc.get(f[5], ()):
                _, a, b, _, _ = sitios[i]
                if int(f[7]) < b + PERTO and int(f[8]) > a - PERTO:
                    ids.add(f[0])
    open(D + '/leituras.ids', 'w').write('\n'.join(sorted(ids)) + '\n')
    cmd = (f"pigz -dc '{READS}' | awk 'NR==FNR{{w[$1];next}} /^>/{{p=(substr($1,2) in w)}} p' "
           f"'{D}/leituras.ids' - > '{D}/leituras.fa.tmp'")
    subprocess.run(['bash', '-o', 'pipefail', '-c', cmd], check=True)
    os.rename(D + '/leituras.fa.tmp', D + '/leituras.fa')
    n = sum(l[0] == '>' for l in open(D + '/leituras.fa'))
    assert n == len(ids), f'{n} leituras extraídas, esperado {len(ids)}'

if not os.path.exists(D + '/realinhamento.paf'):
    with open(D + '/realinhamento.paf.tmp', 'w') as o, open(D + '/minimap2.log', 'w') as e:
        subprocess.run([MM, '-x', 'map-ont', '-c', '--eqx', '-t', '8', '-f', '0.002', '--secondary=no',
                        ASM, D + '/leituras.fa'], stdout=o, stderr=e, check=True)
    os.rename(D + '/realinhamento.paf.tmp', D + '/realinhamento.paf')

res = [collections.Counter() for _ in sitios]
detalhe = []
for l in open(D + '/realinhamento.paf'):
    f = l.rstrip('\n').split('\t')
    for i in por_sc.get(f[5], ()):
        nome, a, b, tam, _ = sitios[i]
        qlen, qs, qe = int(f[1]), int(f[2]), int(f[3])
        ts, te, mapq = int(f[7]), int(f[8]), int(f[11])
        r = res[i]
        # cobertura a 2 kb de cada lado (ou na ponta, se mais perto)
        r['cov_antes'] += ts <= max(0, a - 2000) < te
        r['cov_depois'] += ts <= min(tam - 1, b + 2000) < te
        esq, dir_ = min(FLANCO, max(0, a - 20)), min(FLANCO, max(0, tam - b - 20))
        if ts <= a - esq and te >= b + dir_:
            cg = next(x[5:] for x in f[12:] if x.startswith('cg:Z:'))
            pos, iguais = ts, 0
            for n, op in re.findall(r'(\d+)([=XIDM])', cg):
                n = int(n)
                if op != 'I':
                    if op == '=':
                        iguais += max(0, min(pos + n, b) - max(pos, a))
                    pos += n
            frac = iguais / (b - a)
            classe = 'com' if frac >= 0.8 else 'difere'
            r['atravessa_' + classe] += 1
            r['atravessa_mapq20'] += mapq >= 20
            detalhe.append((nome, a + 1, b, f[0], classe, f'{frac:.2f}', mapq, ts + 1, te, f[4]))
        else:
            # fim de alinhamento perto do sítio, com sobra de leitura daquele lado
            sobra_ini, sobra_fim = (qs, qlen - qe) if f[4] == '+' else (qlen - qe, qs)
            if a - PERTO <= te <= b + PERTO and sobra_fim >= SOBRA:
                r['para_vindo_da_esquerda'] += 1
            if a - PERTO <= ts <= b + PERTO and sobra_ini >= SOBRA:
                r['para_vindo_da_direita'] += 1

# leitura de origem: contém, idênticos, o trecho do adaptador e 40 pb vizinhos
def fasta(path, quer=None):
    n, v = None, []
    for l in open(path):
        if l[0] == '>':
            if n is not None and (quer is None or n in quer):
                yield n, ''.join(v)
            n, v = l[1:].split()[0], []
        else:
            v.append(l.strip())
    if n is not None and (quer is None or n in quer):
        yield n, ''.join(v)


def rc(x):
    return x[::-1].translate(str.maketrans('ACGTacgt', 'TGCAtgca'))


ref = dict(fasta(ASM, set(por_sc)))
leituras = dict(fasta(D + '/leituras.fa'))
origem = []
for nome, a, b, tam, _ in sitios:
    r = ref[nome].upper()
    motivos = ([r[a:b + 40]] if b + 40 <= tam else []) + ([rc(r[a - 40:b])] if a >= 40 else [])
    achou = []
    for i, q in leituras.items():
        pos = [p for p in (q.find(m) for m in motivos) if p >= 0]
        if pos:
            achou.append((min(pos), i))
    origem.append(min(achou) if achou else None)

cols = ['cov_antes', 'cov_depois', 'atravessa_com', 'atravessa_difere', 'atravessa_mapq20',
        'para_vindo_da_esquerda', 'para_vindo_da_direita']
classes = collections.Counter()
with open(D + '/sitios.tsv', 'w') as o:
    o.write('\t'.join(['scaffold', 'inicio', 'fim', 'tamanho_scaffold', 'dist_ponta', 'fonte'] + cols +
                      ['leitura_origem', 'posicao_na_origem', 'interpretacao']) + '\n')
    for (nome, a, b, tam, fonte), r, org in sorted(zip(sitios, res, origem),
                                                 key=lambda x: (x[0][4] != 'fcs', -min(x[0][1], x[0][3] - x[0][2]))):
        com, dif = r['atravessa_com'], r['atravessa_difere']
        if dif > com:
            interp = 'leituras_diferem'                 # trecho da montagem não representa o genoma
        elif com >= 2:
            interp = 'leituras_confirmam'               # sequência apoiada por outras leituras
        elif com == 1:
            interp = 'so_uma_leitura_com_o_trecho'
        else:
            interp = 'sem_leitura_atravessando'
        classes[fonte, interp] += 1
        linha = [nome, a + 1, b, tam, min(a, tam - b), fonte] + [r[c] for c in cols]
        linha += [org[1], org[0], interp] if org else ['-', '-', interp]
        o.write('\t'.join(map(str, linha)) + '\n')
with open(D + '/leituras_que_atravessam.tsv', 'w') as o:
    o.write('scaffold\tinicio\tfim\tleitura\tclasse\tfracao_identica\tmapq\tali_inicio\tali_fim\tfita\n')
    for x in detalhe:
        o.write('\t'.join(map(str, x)) + '\n')
print(open(D + '/sitios.tsv').read())
for k, v in sorted(classes.items()):
    print(*k, v)
