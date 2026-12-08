#!/usr/bin/env python3
"""Fração da CDS (união de todas as isoformas) de cada gene que cai em cada classe de repetição.
Entrada: complete.genomic.gff (EGAPx) + Mmer_scaffolds.repeats.gff3. Saída: TSV por gene."""
import re, sys
from collections import defaultdict

GFF = "../egapx/out_run/complete.genomic.gff"
REP = "../../75_final/repeticoes/Mmer_scaffolds.repeats.gff3"
OUT = "gene_sobreposicao_repeticoes.tsv"

def attrs(s):
    d = {}
    for kv in s.rstrip(";").split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1); d[k] = v
    return d

def merge(iv):
    iv.sort(); out = []
    for s, e in iv:
        if out and s <= out[-1][1] + 1:
            if e > out[-1][1]: out[-1][1] = e
        else: out.append([s, e])
    return out

cats = ["sat", "intra", "numt", "te"]
rep = {c: defaultdict(list) for c in cats}
for line in open(REP):
    if line[0] == "#": continue
    f = line.rstrip("\n").split("\t")
    a = attrs(f[8]); cl = a.get("class", "")
    s, e = int(f[3]), int(f[4])
    if cl.startswith("Satellite"): c = "sat"
    elif cl.startswith("Mitochondrial"): c = "numt"
    elif a.get("intra_array_family") == "yes": c = "intra"
    elif cl.split("/")[0] in ("LINE", "SINE", "LTR", "DNA", "RC"): c = "te"
    else: continue
    rep[c][f[0]].append((s, e))
for c in cats:
    for k in rep[c]: rep[c][k] = merge(rep[c][k])

# CDS por gene (mRNA -> gene)
rna2gene = {}; cds = defaultdict(list); gchr = {}; gbio = {}
for line in open(GFF):
    if line[0] == "#": continue
    f = line.rstrip("\n").split("\t")
    if len(f) < 9: continue
    a = attrs(f[8])
    if f[2] == "gene":
        gchr[a["ID"]] = f[0]; gbio[a["ID"]] = a.get("gene_biotype", "")
    elif f[2] in ("mRNA", "transcript") and "Parent" in a:
        rna2gene[a["ID"]] = a["Parent"]
    elif f[2] == "CDS":
        g = rna2gene.get(a["Parent"].split(",")[0])
        if g: cds[g].append((int(f[3]), int(f[4])))

def overlap(m, s, e):
    # m: lista mesclada ordenada; soma de sobreposição com [s,e]
    import bisect
    i = bisect.bisect_left(m, [s, -1]) - 1
    tot = 0
    for j in range(max(i, 0), len(m)):
        a, b = m[j]
        if a > e: break
        lo, hi = max(a, s), min(b, e)
        if hi >= lo: tot += hi - lo + 1
    return tot

with open(OUT, "w") as fo:
    fo.write("gene_id\tscaffold\tcds_bp\t" + "\t".join(f"frac_{c}" for c in cats) + "\n")
    for g, iv in cds.items():
        iv = merge(iv); chrom = gchr[g]; L = sum(e - s + 1 for s, e in iv)
        fr = []
        for c in cats:
            m = rep[c].get(chrom, [])
            o = sum(overlap(m, s, e) for s, e in iv) if m else 0
            fr.append(o / L)
        fo.write(f"{g[5:]}\t{chrom}\t{L}\t" + "\t".join(f"{x:.3f}" for x in fr) + "\n")
print("genes com CDS:", len(cds))
