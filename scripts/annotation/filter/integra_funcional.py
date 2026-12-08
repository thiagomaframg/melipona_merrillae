#!/usr/bin/env python3
"""Integra EGAPx + eggNOG + InterProScan + diamond em tabela e no GFF3 filtrado (atributos no gene)."""
import re
from collections import defaultdict
IPS = "../funcional/interproscan6/interproscan6/Mmer_go_pathways_out/Mmer_proteins_longest.faa.tsv"
EGG = "../funcional/eggnog/Mmer_eggnog.emapper.annotations"
DMD = "../funcional/sprot_insecta.tsv"
MAP = "../avaliacao/isoforma_longa/gene2protein_longest.tsv"
GFF = "Mmer_egapx_filtrado.gff3"

g2p = {}
for l in list(open(MAP))[1:]:
    g, p = l.split("\t")[:2]; g2p[g] = p
ipr, go_ips, desc_ipr = defaultdict(set), defaultdict(set), {}
for l in open(IPS):
    f = l.rstrip("\n").split("\t")
    if len(f) > 11 and f[11] not in ("-", ""):
        ipr[f[0]].add(f[11]); desc_ipr[f[11]] = f[12]
    if len(f) > 13 and "GO:" in f[13]:
        go_ips[f[0]].update(re.findall(r"GO:\d+", f[13]))
egg = {}
hdr = None
for l in open(EGG):
    if l.startswith("#query"): hdr = l.lstrip("#").rstrip("\n").split("\t"); continue
    if l[0] == "#": continue
    f = l.rstrip("\n").split("\t"); egg[f[0]] = dict(zip(hdr, f))
sp = {}
for l in open(DMD):
    f = l.rstrip("\n").split("\t"); sp[f[0]] = (f[1].split("|")[1], f[2], f[4], f[8].split(" OS=")[0].split(" ", 1)[-1])
prod = {}; 
for l in open(GFF):
    if l[0] == "#": continue
    f = l.split("\t")
    if f[2] == "gene":
        m = re.search(r"ID=gene-([^;]+).*?description=([^;]*)", f[8]); 
        if m: prod[m.group(1)] = m.group(2)
        else:
            m = re.search(r"ID=gene-([^;]+)", f[8]); prod[m.group(1)] = ""
GOs = {}
with open("tabela_funcional_Mmer.tsv", "w") as o:
    o.write("gene_id\tprotein_id\tproduto_EGAPx\teggNOG_preferred_name\teggNOG_descricao\tGO\tKEGG_ko\tInterPro\tSwissProt_insecta\tSP_ident\tSP_cobertura\n")
    for g, p in g2p.items():
        if g not in prod: continue
        e = egg.get(p, {}); gos = set(go_ips.get(p, set()))
        if e.get("GOs", "-") not in ("-", ""): gos.update(e["GOs"].split(","))
        GOs[g] = (sorted(gos), sorted(ipr.get(p, [])))
        s = sp.get(p, ("-", "-", "-", "-"))
        o.write("\t".join([g, p, prod[g], e.get("Preferred_name", "-"), e.get("Description", "-"), ",".join(sorted(gos)) or "-",
                           e.get("KEGG_ko", "-"), ",".join(sorted(ipr.get(p, []))) or "-", s[0], s[1], s[2]]) + "\n")
n_go = n_ipr = 0
with open("Mmer_egapx_filtrado_funcional.gff3", "w") as o:
    for l in open(GFF):
        f = l.rstrip("\n").split("\t")
        if l[0] != "#" and len(f) > 8 and f[2] == "gene":
            g = re.search(r"ID=gene-([^;]+)", f[8]).group(1)
            gos, iprs = GOs.get(g, ([], []))
            add = ""
            if gos: add += ";Ontology_term=" + ",".join(gos); n_go += 1
            if iprs: add += ";Dbxref=" + ",".join("InterPro:" + i for i in iprs); n_ipr += 1
            f[8] += add; l = "\t".join(f) + "\n"
        o.write(l)
print("genes codificantes com GO:", n_go, "| com InterPro:", n_ipr, "| total:", len(GOs))
