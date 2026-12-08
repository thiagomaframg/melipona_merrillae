#!/usr/bin/env python3
"""Filtro pós-EGAPx (aprovado em 01/12/2026). Rodar em 80_anotacao/filtro/.
Regras:
  * Mmer_mt: sequência isca removida do GFF (não recebeu genes).
  * NUMT: >=50% da CDS em NUMT  -> removido (fragmento nuclear de mtDNA).
  * Satélite/intra-array: >=50% da CDS e sem homologia (diamond Swiss-Prot insetos, id>=40% e cob. query>=50%) -> removido;
    com homologia -> mantido e marcado.
  * TE: >=50% da CDS em TE anotado E domínio de TE no InterProScan -> removido (guardado à parte);
    sem domínio -> mantido e marcado.
"""
import re
from collections import defaultdict

GFF = "../egapx/out_run/complete.genomic.gff"
OVL = "gene_sobreposicao_repeticoes.tsv"
DMD = "../funcional/sprot_insecta.tsv"
IPS = "../funcional/interproscan6/interproscan6/Mmer_go_pathways_out/Mmer_proteins_longest.faa.tsv"
MAP = "../avaliacao/isoforma_longa/gene2protein_longest.tsv"

TE_RE = re.compile(r"reverse transcriptase|transposase|integrase|retrotranspos|retrovir|\bgag\b|\bpol\b polyprotein|"
                   r"transposon|piggybac|tc1|mariner|\bhat\b|jockey|endonuclease.*reverse|\bDDE\b|Mu transposase|"
                   r"Gypsy|Copia|LINE-1|ORF2|helitron", re.I)

gene2prot = {}
for l in list(open(MAP))[1:]:
    g, p, *_ = l.split("\t"); gene2prot[g] = p

homol = {}
for l in open(DMD):
    f = l.split("\t")
    if float(f[2]) >= 40 and float(f[4]) >= 50: homol[f[0]] = f[1]

te_dom = defaultdict(set)
for l in open(IPS):
    f = l.rstrip("\n").split("\t")
    txt = " ".join([f[5] if len(f) > 5 else "", f[12] if len(f) > 12 else ""])
    if TE_RE.search(txt): te_dom[f[0]].add(f[3] + ":" + f[4])

remove, flag = {}, {}
rows = [l.rstrip("\n").split("\t") for l in open(OVL)][1:]
for g, chrom, cds, sat, intra, numt, te in rows:
    sat, intra, numt, te = map(float, (sat, intra, numt, te))
    p = gene2prot.get(g); h = p in homol
    if numt >= 0.5: remove[g] = "NUMT"
    elif max(sat, intra, sat + intra) >= 0.5:
        if h: flag[g] = "satelite_com_homologia"
        else: remove[g] = "satelite_sem_homologia"
    elif te >= 0.5:
        if p in te_dom: remove[g] = "TE_com_dominio:" + ",".join(sorted(te_dom[p])[:3])
        else: flag[g] = "TE_sem_dominio"
    elif sat + intra >= 0.25 and not h: flag[g] = "satelite_25_50_sem_homologia"

# GFF
out = open("Mmer_egapx_filtrado.gff3", "w"); rem = open("Mmer_egapx_removidos.gff3", "w")
rna2gene = {}; kept_genes = set()
def attrs(s):
    d = {}
    for kv in s.rstrip(";").split(";"):
        if "=" in kv: k, v = kv.split("=", 1); d[k] = v
    return d
for l in open(GFF):
    if l[0] == "#":
        if "Mmer_mt" in l: continue
        out.write(l); continue
    f = l.rstrip("\n").split("\t")
    if f[0] == "Mmer_mt": continue
    a = attrs(f[8]); gid = None
    if f[2] == "gene": gid = a["ID"]
    elif "Parent" in a:
        p = a["Parent"].split(",")[0]
        if p.startswith("gene-"): gid = p
        elif p in rna2gene: gid = rna2gene[p]
    if f[2] in ("mRNA", "transcript", "lnc_RNA", "ncRNA", "tRNA", "rRNA", "snoRNA", "snRNA", "pseudogenic_transcript") and "Parent" in a:
        rna2gene[a["ID"]] = a["Parent"].split(",")[0]
    g = gid[5:] if gid and gid.startswith("gene-") else gid
    (rem if g in remove else out).write(l)
    if g not in remove and f[2] == "gene": kept_genes.add(g)

with open("genes_removidos.tsv", "w") as o:
    o.write("gene_id\tmotivo\n"); [o.write(f"{g}\t{m}\n") for g, m in sorted(remove.items())]
with open("genes_marcados.tsv", "w") as o:
    o.write("gene_id\tmarca\n"); [o.write(f"{g}\t{m}\n") for g, m in sorted(flag.items())]
# proteínas filtradas (isoforma longa)
keep = {g: p for g, p in gene2prot.items() if g not in remove}
w = False
with open("../avaliacao/isoforma_longa/Mmer_proteins_longest.faa") as fi, open("Mmer_proteins_longest_filtrado.faa", "w") as fo:
    ok = {p for p in keep.values()}
    for l in fi:
        if l[0] == ">": w = l[1:].split()[0] in ok
        if w: fo.write(l)
from collections import Counter
print("removidos:", Counter(m.split(":")[0] for m in remove.values()))
print("marcados:", Counter(flag.values()))
print("genes codificantes mantidos:", len(keep))
