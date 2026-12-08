#!/usr/bin/env python3
"""Classifica cada sequência com similaridade mitocondrial: (a) mitogenoma (organela), (b) contig nuclear com
inserção de origem mitocondrial, (c) elemento mitocondrial em arrays de satélite. Lê 49_mitocondria/02_tabelas.
Uso: python3 -I -B scripts/49_mito_classifica.py
"""
import csv
from collections import Counter, defaultdict
from pathlib import Path

P = Path.home() / "projetos/asf/seminigra"
O = P / "49_mitocondria/02_tabelas"
rd = lambda p: list(csv.DictReader(open(p), delimiter="\t"))
C, L = rd(O / "mito_contigs.tsv"), rd(O / "mito_loci.tsv")
by = defaultdict(list)
for l in L:
    by[(l["src"], l["contig"])].append(l)


def flanco(l):
    fl = int(l["flancoE"]) + int(l["flancoD"])
    if fl < 1000:
        return "sem"
    return "sat" if int(l["sat_flancos"]) / fl >= 0.5 else "naosat"


out = []
for r in C:
    ls = by[(r["origem"], r["contig"])]
    big = [l for l in ls if int(l["mito_bp"]) >= 1000]
    sat = [l for l in big if flanco(l) == "sat"]
    nao = [l for l in big if flanco(l) == "naosat"]
    if float(r["frac_mito"]) >= 0.8 and all(flanco(l) == "sem" and float(l["id_org"]) >= 97.4 for l in ls):
        cls, sub, ref = "a", "organela", ls
    elif sat:
        cls, sub, ref = "c", "em satélite" + ("; também locus >=1 kb sem satélite no flanco" if nao else ""), sat
    elif nao:
        cls, sub, ref = "b", "inserção >=1 kb, flancos sem satélite", nao
    elif not big:
        cls, sub, ref = "b", "só fragmentos <1 kb", ls
    else:
        cls, sub, ref = "?", "revisar", ls
    w = sum(int(l["bp_comparados_org"]) for l in ref)
    ido = sum(float(l["id_org"]) * int(l["bp_comparados_org"]) for l in ref) / w if w else 0
    out.append(dict(classe=cls, detalhe=sub, origem=r["origem"], contig=r["contig"], scaffold=r["scaffold"], tamanho=r["tamanho"],
                    mito_bp=r["mito_bp"], frac_mito=r["frac_mito"], id_organela=f"{ido:.2f}" if w else "NA",
                    sat01=r["frac_sat01"], sat02=r["frac_sat02"], cov_contig=r["cov_contig"], cov_mito=r["cov_mito"],
                    circular=r["circular"], loci=r["n_loci"], loci_sat=len(sat), loci_naosat=len(nao),
                    loci_ge15kb=r["loci_ge15kb"], max_genes_integros=r["max_genes_integros"],
                    genes_integros=",".join(sorted({g for l in ls for g in l["lista_integros"].split(",") if g != "-"})) or "-"))
out.sort(key=lambda r: (r["origem"], r["classe"], -int(r["mito_bp"])))
with open(O / "mito_classificacao.tsv", "w") as f:
    w = csv.DictWriter(f, list(out[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(out)

med = lambda v: sorted(v)[len(v) // 2] if v else 0
res = ["origem\tclasse\tdetalhe\tsequencias\ttamanho_total\tmito_bp\tloci_>=1kb\tid_organela_mediana\tcov_mito_mediana\tgenes_integros_max_mediana"]
G = defaultdict(list)
for r in out:
    G[(r["origem"], r["classe"], r["detalhe"])].append(r)
for k, v in sorted(G.items()):
    res.append("\t".join(map(str, [*k, len(v), sum(int(r["tamanho"]) for r in v), sum(int(r["mito_bp"]) for r in v),
                                   sum(int(r["loci_sat"]) + int(r["loci_naosat"]) for r in v) if k[1] != "a" else "-",
                                   med([float(r["id_organela"]) for r in v if r["id_organela"] != "NA"]),
                                   med([int(r["cov_mito"]) for r in v]), med([int(r["max_genes_integros"]) for r in v])])))
# por locus (todas as sequências)
res.append("")
res.append("origem\ttipo_de_locus\tfaixa\tloci\tmito_bp\tid_organela_mediana\tgenes_integros_mediana")
T = defaultdict(list)
cls = {(r["origem"], r["contig"]): r["classe"] for r in out}
for l in L:
    k = (l["src"], l["contig"])
    t = "organela" if cls[k] == "a" else {"sat": "em satélite", "naosat": "flanco sem satélite", "sem": "sem flanco"}[flanco(l)]
    m = int(l["mito_bp"])
    T[(l["src"], t, "<1kb" if m < 1000 else "1-15kb" if m < 15000 else ">=15kb")].append(l)
for k, v in sorted(T.items()):
    res.append("\t".join(map(str, [*k, len(v), sum(int(l["mito_bp"]) for l in v),
                                   med([float(l["id_org"]) for l in v if float(l["id_org"]) > 0]),
                                   med([int(l["genes_integros"]) for l in v])])))
(O / "mito_resumo.tsv").write_text("\n".join(res) + "\n")
print("\n".join(res))
