#!/usr/bin/env python3
"""Cria uma cópia da montagem estrita sem os scaffolds da organela (classe (a) em mito_classificacao.tsv).
Não altera nenhuma entrada. Os nomes e a ordem dos scaffolds restantes são mantidos (a numeração fica com lacunas).
Uso: python3 -I -B scripts/49_separa_organela.py
"""
import csv
import hashlib
from pathlib import Path

P = Path.home() / "projetos/asf/seminigra"
FA = P / "47_curadoria_C/estrita/curado.fa"
AGP = P / "47_curadoria_C/estrita/curado.agp"
CTG = P / "45_yahs_noec_C/contigs.fa"
CLS = P / "49_mitocondria/02_tabelas/mito_classificacao.tsv"
O = P / "49_mitocondria/07_montagem_sem_organela"


def fasta(path):
    """Gera (nome, linhas brutas do registro)."""
    nome, linhas = None, []
    with open(path) as f:
        for l in f:
            if l.startswith(">"):
                if nome:
                    yield nome, linhas
                nome, linhas = l[1:].split()[0], [l]
            else:
                linhas.append(l)
    if nome:
        yield nome, linhas


seq = lambda linhas: "".join(x.strip() for x in linhas[1:])
md5 = lambda s: hashlib.md5(s.encode()).hexdigest()


def md5_arquivo(p):
    h = hashlib.md5()
    with open(p, "rb") as f:
        for b in iter(lambda: f.read(1 << 22), b""):
            h.update(b)
    return h.hexdigest()


def n50(v):
    s, acc = sum(v), 0
    for x in sorted(v, reverse=True):
        acc += x
        if 2 * acc >= s:
            return x


org = {r["contig"] for r in csv.DictReader(open(CLS), delimiter="\t") if r["classe"] == "a" and r["origem"] != "hap"}
assert len(org) == 7, org

agp = open(AGP).read().splitlines(keepends=True)
linhas = [l.rstrip("\n").split("\t") for l in agp if not l.startswith("#")]
comp = {}
for f in linhas:
    comp.setdefault(f[0], []).append(f)
fora = {f[0]: f for f in linhas if f[4] == "W" and f[5] in org}
assert len(fora) == 7, "cada contig de organela deve estar em um scaffold próprio"
for s, f in fora.items():
    assert len(comp[s]) == 1 and f[6] == "1" and f[2] == f[7], f"{s} tem outra sequência junto"

entradas = {p: md5_arquivo(p) for p in (FA, AGP)}
O.mkdir(exist_ok=True)
novo_fa, novo_agp, rem_fa = O / "curado_sem_organela.fa", O / "curado_sem_organela.agp", O / "organela_removida.fa"
with open(novo_fa, "x") as a, open(rem_fa, "x") as b:
    for nome, ls in fasta(FA):
        (b if nome in fora else a).writelines(ls)
with open(novo_agp, "x") as a:
    a.writelines(l for l in agp if l.startswith("#") or l.split("\t")[0] not in fora)

# verificação a partir dos arquivos gravados
orig = {n: (md5(seq(ls)), len(seq(ls))) for n, ls in fasta(FA)}
novo = {n: (md5(seq(ls)), len(seq(ls))) for n, ls in fasta(novo_fa)}
rem = {n: seq(ls) for n, ls in fasta(rem_fa)}
assert set(rem) == set(fora) and not set(rem) & set(novo) and set(novo) | set(rem) == set(orig)
assert all(novo[n] == orig[n] for n in novo), "sequência mantida difere da original"
assert all((md5(s), len(s)) == orig[n] for n, s in rem.items())
assert [n for n, _ in fasta(novo_fa)] == [n for n, _ in fasta(FA) if n not in fora], "ordem alterada"

contigs = {n: seq(ls) for n, ls in fasta(CTG) if n in org}
rc = lambda s: s[::-1].translate(str.maketrans("ACGTacgtNn", "TGCAtgcaNn"))
for s, f in fora.items():
    c = contigs[f[5]]
    assert rem[s].upper() == (rc(c) if f[8] == "-" else c).upper(), f"{s} difere do contig {f[5]}"

nl = [l.rstrip("\n").split("\t") for l in open(novo_agp) if not l.startswith("#")]
fim = {}
for f in nl:
    fim[f[0]] = max(fim.get(f[0], 0), int(f[2]))
assert fim == {n: v[1] for n, v in novo.items()}, "AGP e FASTA discordam"
assert not {f[5] for f in nl if f[4] == "W"} & org

with open(O / "scaffolds_removidos.tsv", "x") as f:
    f.write("scaffold\tcontig\torientacao\tpb\n")
    for s, x in fora.items():
        f.write(f"{s}\t{x[5]}\t{x[8]}\t{x[2]}\n")

rel = ["metrica\testrita\tsem_organela"]
so = [v[1] for v in orig.values()]
sn = [v[1] for v in novo.values()]
co = [int(f[7]) - int(f[6]) + 1 for f in linhas if f[4] == "W"]
cn = [int(f[7]) - int(f[6]) + 1 for f in nl if f[4] == "W"]
for nome, a, b in (("scaffolds", len(so), len(sn)), ("pb_total", sum(so), sum(sn)), ("N50_scaffolds", n50(so), n50(sn)),
                   ("maior_scaffold", max(so), max(sn)), ("contigs", len(co), len(cn)), ("pb_em_contigs", sum(co), sum(cn)),
                   ("N50_contigs", n50(co), n50(cn)),
                   ("lacunas", sum(f[4] != "W" for f in linhas), sum(f[4] != "W" for f in nl))):
    rel.append(f"{nome}\t{a}\t{b}")
assert entradas == {p: md5_arquivo(p) for p in entradas}, "entrada mudou durante a execução"
rel.append("")
rel.append("md5 (entradas e saídas)")
for p in (FA, AGP, novo_fa, novo_agp, rem_fa):
    rel.append(f"{md5_arquivo(p)}  {p.relative_to(P)}")
rel.append("verificações: sequências mantidas idênticas e na mesma ordem; removidas idênticas aos 7 contigs; AGP = FASTA")
(O / "verificacao.txt").write_text("\n".join(rel) + "\n")
print("\n".join(rel))
print("49 separa organela ok")
