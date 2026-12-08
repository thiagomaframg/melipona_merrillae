#!/usr/bin/env python3
"""Identifica os contigs da organela na montagem quebrada (61_) e grava uma cópia sem eles.

Busca como em 49_mito_busca.sh (mesmo banco e parâmetros do blastn). Critério de organela igual à classe (a) de
49_mito_analise.py + 49_mito_classifica.py: fração mitocondrial >= 0,8; todos os loci com menos de 1 kb de flanco
não mitocondrial; identidade >= 97,4% com o mitogenoma v1 da espécie, fora da repetição em tandem, em todos os loci.
As outras etapas daquela análise (satélites, genes, cobertura) não são refeitas. hap.fa é só relatado.
Saídas em 62_sem_organela: contigs.fa, organela_removida.fa, candidatos.tsv, verificacao.txt. Entradas não mudam.
Uso: python3 -I -B scripts/62_organela.py
"""
import concurrent.futures
import hashlib
import subprocess
from collections import defaultdict
from pathlib import Path

P = Path.home() / 'projetos/asf/seminigra'
FA = P / '61_juncoes_purge/contigs_quebrados.fa'
HAP = P / '60_purge/C_hc62_nhap6_s040/hap.fa'
DB = P / '49_mitocondria/00_refs/mito_db'
ORG = P / '49_mitocondria/06_mitogenoma/Mmer_mitogenoma_v1.fa'
TANDEM = (14686, 18124)
O = P / '62_sem_organela'
FMT = ('6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen')


def merge(iv, gap=0):
    res = []
    for s, e in sorted(iv):
        if res and s <= res[-1][1] + gap:
            res[-1][1] = max(res[-1][1], e)
        else:
            res.append([s, e])
    return [tuple(x) for x in res]


def length(iv):
    return sum(e - s for s, e in iv)


def clip(iv, a, b):
    return [(max(s, a), min(e, b)) for s, e in iv if e > a and s < b]


def subtract(a, b):
    out = []
    for s, e in a:
        for x, y in clip(b, s, e):
            if x > s:
                out.append((s, x))
            s = max(s, y)
        if e > s:
            out.append((s, e))
    return out


def fasta(path):
    n, v = None, []
    for l in open(path):
        if l[0] == '>':
            if n:
                yield n, ''.join(v)
            n, v = l[1:].split()[0], []
        else:
            v.append(l.strip())
    yield n, ''.join(v)


def busca(nome, path):
    out = O / f'{nome}.vs_mito.tsv'
    if out.exists():
        return out
    d = O / 'partes' / nome
    d.mkdir(parents=True, exist_ok=True)
    subprocess.run(['seqkit', 'split2', '-p', '40', '-O', str(d), '-f', str(path)], check=True,
                   stderr=subprocess.DEVNULL)

    def um(f):
        subprocess.run(['blastn', '-task', 'blastn', '-query', str(f), '-db', str(DB), '-searchsp', '20000000000000',
                        '-evalue', '1e-5', '-dust', 'yes', '-soft_masking', 'true', '-outfmt', FMT,
                        '-out', f'{f}.tsv'], check=True)
        return Path(f'{f}.tsv').read_text()

    partes = sorted(x for x in d.iterdir() if not x.name.endswith('.tsv'))
    with concurrent.futures.ThreadPoolExecutor(10) as ex:
        txt = ''.join(ex.map(um, partes))
    tmp = O / f'{nome}.vs_mito.tmp'
    tmp.write_text(txt)
    tmp.rename(out)
    return out


O.mkdir(exist_ok=True)
(O / 'org_x2.fa').write_text('>org\n{0}{0}\n'.format(''.join(s for _, s in fasta(ORG))))
M = sum(len(s) for _, s in fasta(ORG))
candidatos, org = [], []
for nome, path in (('contigs', FA), ('hap', HAP)):
    hits = defaultdict(list)
    for l in open(busca(nome, path)):
        f = l.rstrip('\n').split('\t')
        if float(f[2]) >= 80 and int(f[3]) >= 50 and not f[1].startswith('REV_'):
            hits[f[0]].append((int(f[6]) - 1, int(f[7])))
    for c, s in fasta(path):
        if c not in hits:
            continue
        mito = merge(hits[c])
        L, frac = len(s), length(mito) / len(s)
        if frac < 0.5:
            continue
        loci = []
        for a, b in merge(mito, 2000):
            flancos = [(max(0, a - 10000), a), (b, min(L, b + 10000))]
            livre = sum(length(subtract([(x, y)], mito)) for x, y in flancos if y > x)
            (O / 'locus.fa').write_text(f'>l\n{s[a:b]}\n')
            r = subprocess.run(['blastn', '-task', 'blastn', '-query', str(O / 'locus.fa'), '-subject', str(O / 'org_x2.fa'),
                                '-evalue', '1e-8', '-dust', 'yes', '-soft_masking', 'true',
                                '-outfmt', '6 pident qstart qend sstart send bitscore'],
                               capture_output=True, text=True, check=True).stdout
            hh = []
            for x in r.splitlines():
                pid, qa, qb, sa, sb, bs = x.split('\t')
                meio = ((int(sa) + int(sb)) // 2) % M
                if float(pid) >= 75 and not (TANDEM[0] <= meio < TANDEM[1]):
                    hh.append((float(bs), int(qa) - 1, int(qb), float(pid)))
            feito, num, den = [], 0.0, 0
            for bs, qa, qb, pid in sorted(hh, reverse=True):
                n = length(subtract([(qa, qb)], feito))
                num += n * pid
                den += n
                feito = merge(feito + [(qa, qb)])
            loci.append((livre, num / den if den else 0.0, den))
        classe_a = frac >= 0.8 and all(fl < 1000 and i >= 97.4 for fl, i, _ in loci)
        candidatos.append([nome, c, L, f'{frac:.3f}', len(loci), max(x[0] for x in loci),
                           f'{min(x[1] for x in loci):.2f}', sum(x[2] for x in loci), 'sim' if classe_a else 'nao'])
        if classe_a and nome == 'contigs':
            org.append(c)
(O / 'locus.fa').unlink(missing_ok=True)
cab = 'origem contig pb frac_mito loci flanco_livre_max id_min bp_comparados organela'.split()
(O / 'candidatos.tsv').write_text(''.join('\t'.join(map(str, x)) + '\n' for x in [cab] + candidatos))

fora = set(org)
tam, rem = [], []
with open(O / 'contigs.fa', 'x') as a, open(O / 'organela_removida.fa', 'x') as b:
    for c, s in fasta(FA):
        o = b if c in fora else a
        o.write(f'>{c}\n')
        for i in range(0, len(s), 80):
            o.write(s[i:i + 80] + '\n')
        (rem if c in fora else tam).append(len(s))
orig = dict(fasta(FA))
novo = dict(fasta(O / 'contigs.fa'))
assert set(novo) == set(orig) - fora and all(novo[c] == orig[c] for c in novo)


def n50(v):
    s, acc = sum(v), 0
    for x in sorted(v, reverse=True):
        acc += x
        if 2 * acc >= s:
            return x


rel = ['metrica\tantes\tsem_organela', f'contigs\t{len(orig)}\t{len(tam)}',
       f'pb\t{sum(map(len, orig.values()))}\t{sum(tam)}',
       f'N50\t{n50([len(v) for v in orig.values()])}\t{n50(tam)}', f'maior\t{max(map(len, orig.values()))}\t{max(tam)}', '',
       f'removidos: {len(rem)} contigs, {sum(rem)} pb',
       'md5 ' + hashlib.md5((O / "contigs.fa").read_bytes()).hexdigest() + '  contigs.fa']
(O / 'verificacao.txt').write_text('\n'.join(rel) + '\n')
print((O / 'candidatos.tsv').read_text())
print('\n'.join(rel))
