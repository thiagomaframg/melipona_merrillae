#!/usr/bin/env python3
"""Contagens por banco para o gráfico interativo da página funcional (rodar depois do 86 e antes do 89).

Grava portal_mmerrillae/data/functional_charts.json: um gráfico (painel b) para cada barra de cobertura (painel a).
Só genes codificantes; cada gene conta uma vez por categoria. No GO ficam de fora as três raízes e os termos
obsoletos (vêm nas anotações propagadas do eggNOG), e os termos são separados por ontologia.
"""
import collections
import json
import pathlib
import re

P = pathlib.Path.home() / "projetos/asf/seminigra"
DATA = P / "portal_mmerrillae/data"
IPS = P / "80_anotacao/funcional/interproscan6/interproscan6/Mmer_go_pathways_out/Mmer_proteins_longest.faa.tsv"
SPROT = P / "80_anotacao/funcional/sprot_insecta.tsv"
OBO = pathlib.Path.home() / "projetos/data/TRINOTATE_DATA_DIR/go-basic.obo"
KEGG = pathlib.Path.home() / "projetos/data/kegg_pathway_list.txt"
TOP = 20

S = json.load(open(DATA / "stats.json"))["annotation"]
by_gene = json.load(open(DATA / "functional_by_gene.json"))
coding = {k: g for k, g in by_gene.items() if g["biotype"] == "protein_coding"}
assert len(coding) == S["protein_coding"]

pfam_name = {}
for line in open(IPS):
    f = line.rstrip("\n").split("\t")
    if len(f) > 5 and f[3].lower() == "pfam":
        pfam_name.setdefault(f[4], f[5])

go_name, go_ns, obsolete, cur = {}, {}, set(), None
for line in open(OBO):
    if line.startswith("["):
        cur = None
    elif line.startswith("id: GO:"):
        cur = line[4:].strip()
    elif cur and line.startswith("name:"):
        go_name[cur] = line[6:].strip()
    elif cur and line.startswith("namespace:"):
        go_ns[cur] = {"molecular_function": "MF", "biological_process": "BP",
                      "cellular_component": "CC"}[line.split()[1]]
    elif cur and line.startswith("is_obsolete: true"):
        obsolete.add(cur)
GO_ROOTS = {"GO:0008150", "GO:0003674", "GO:0005575"}
GO_PER_NS = 7

kegg_name = {}
for line in open(KEGG):
    f = line.rstrip("\n").split("\t")
    if len(f) >= 2:
        kegg_name[re.sub(r"\D", "", f[0])[-5:]] = f[1]
OVERVIEW = {"01100", "01110", "01120", "01130", "01200", "01210", "01212", "01220", "01230", "01232",
            "01240", "01250"}

# espécie do melhor hit no Swiss-Prot (campo OS= do título)
sp_species = {}
for line in open(SPROT):
    f = line.rstrip("\n").split("\t")
    gid = f[0].replace("egapxtmp_", "ADC1G2_").rsplit("-", 1)[0]
    m = re.search(r" OS=(.+?) OX=", f[-1])
    sp_species.setdefault(gid, (f[1].split("|")[1], m.group(1)))


def count(field):
    c = collections.Counter()
    for g in coding.values():
        c.update(set(field(g)))
    return c


def top(c, n=TOP):
    return sorted(c.items(), key=lambda kv: (-kv[1], kv[0]))[:n]


def having(field):
    return sum(1 for g in coding.values() if field(g))


# InterPro
ipr_name = {}
for g in coding.values():
    for x in filter(None, g["interpro"].split("|")):
        k, _, v = x.partition(":")
        ipr_name[k] = v
ipr = count(lambda g: [x.partition(":")[0] for x in g["interpro"].split("|") if x])
pfam = count(lambda g: [x for x in g["pfam"].split("|") if x])
go = count(lambda g: [x for x in g["go"].split("|") if x])
kegg = count(lambda g: {re.sub(r"\D", "", t)[-5:] for t in g["kegg_pathway"].split(",") if t} - OVERVIEW)
cog = count(lambda g: [c for c in g["cog_category"] if c.isalpha()])

go_kept = {k: v for k, v in go.items() if k in go_name and k not in obsolete and k not in GO_ROOTS}
go_bars = [[f"{ns} · {go_name[k]}", v, f"https://www.ebi.ac.uk/QuickGO/term/{k}"]
           for ns in ("BP", "MF", "CC")
           for k, v in top({k: v for k, v in go_kept.items() if go_ns[k] == ns}, GO_PER_NS)]

with_sp = {k: g for k, g in coding.items() if g["swissprot"]}
assert all(g["swissprot"].split("|")[0] == sp_species[k][0] for k, g in with_sp.items()), "hit diferente"
species = collections.Counter(sp_species[k][1] for k in with_sp)
sp_bars = [[k, v, None] for k, v in top(species, 12)]
sp_bars.append([f"Other species ({len(species) - 12})", len(with_sp) - sum(v for _, v, _ in sp_bars), None])

# SignalP: comprimento do peptídeo sinal (posição do sítio de clivagem)
lengths = [int(re.search(r"residues 1-(\d+)", g["signalp"]).group(1)) for g in coding.values() if g["signalp"]]
BINS = [(1, 15), (16, 18), (19, 21), (22, 24), (25, 27), (28, 30), (31, 40), (41, 999)]
sig_bars = [[f"{a}–{b} aa" if 1 < a and b < 999 else (f"≤ {b} aa" if a == 1 else f"≥ {a} aa"),
             sum(a <= x <= b for x in lengths), None] for a, b in BINS]
secreted = sum(1 for g in coding.values() if g["signalp"] and g["tm_helices"] == "0")

# Phobius: número de hélices transmembrana
tm = collections.Counter()
for g in coding.values():
    n = int(g["tm_helices"] or 0)
    if n:
        tm[min(n, 15)] += 1
tm_bars = [[f"{n} helix" if n == 1 else (f"{n} helices" if n < 15 else "15 or more"), tm[n], None]
           for n in range(1, 16)]

C = S["coverage"]
COG = {"J": "Translation, ribosomal structure", "A": "RNA processing and modification", "K": "Transcription",
       "L": "Replication, recombination, repair", "B": "Chromatin structure and dynamics",
       "D": "Cell cycle control, division", "Y": "Nuclear structure", "V": "Defense mechanisms",
       "T": "Signal transduction", "M": "Cell wall/membrane biogenesis", "N": "Cell motility",
       "Z": "Cytoskeleton", "W": "Extracellular structures", "U": "Intracellular trafficking, secretion",
       "O": "Protein modification, turnover, chaperones", "C": "Energy production and conversion",
       "G": "Carbohydrate metabolism", "E": "Amino acid metabolism", "F": "Nucleotide metabolism",
       "H": "Coenzyme metabolism", "I": "Lipid metabolism", "P": "Inorganic ion metabolism",
       "Q": "Secondary metabolites", "R": "General function prediction", "S": "Function unknown"}

charts = [
    ("InterPro", having(lambda g: g["interpro"]), "Most frequent InterPro entries",
     f"Top {TOP} of {len(ipr):,} entries.",
     [[f"{ipr_name[k]} ({k})", v, f"https://www.ebi.ac.uk/interpro/entry/InterPro/{k}/"] for k, v in top(ipr)]),
    ("Pfam", having(lambda g: g["pfam"]), "Most frequent Pfam domains", f"Top {TOP} of {len(pfam):,} domains.",
     [[f"{pfam_name.get(k, k)} ({k})", v, f"https://www.ebi.ac.uk/interpro/entry/pfam/{k}/"] for k, v in top(pfam)]),
    ("GO", having(lambda g: g["go"]), "Most frequent GO terms",
     f"Top {GO_PER_NS} per ontology (BP: biological process; MF: molecular function; CC: cellular component). Root "
     "and obsolete terms are left out; broad terms still rank high because annotations include parent terms.",
     go_bars),
    ("KEGG KO", having(lambda g: g["kegg_ko"]), "Most frequent KEGG pathways",
     f"Top {TOP} pathways, global and overview maps excluded. Disease maps appear because KEGG pathways are shared "
     "across organisms.",
     [[kegg_name.get(k, f"map{k}"), v, f"https://www.kegg.jp/pathway/map{k}"] for k, v in top(kegg)]),
    ("eggNOG", C["eggNOG"], "COG categories (eggNOG)",
     f"{having(lambda g: any(c.isalpha() for c in g['cog_category'])):,} genes have a COG category; a gene may "
     "have more than one.",
     [[f"{k}  {COG.get(k, '')}", v, None] for k, v in top(cog, len(cog))]),
    ("Swiss-Prot (insects)", len(with_sp), "Species of the best Swiss-Prot hit",
     "Reflects which insects are best represented in Swiss-Prot, not only relatedness.", sp_bars),
    ("SignalP", len(lengths), "Signal peptide length (SignalP 6.0)",
     f"All {len(lengths):,} predictions are Sec/SPI; {secreted:,} of them have no transmembrane helix (Phobius).",
     sig_bars),
    ("Transmembrane helix (Phobius)", sum(tm.values()), "Number of transmembrane helices (Phobius)",
     "Genes with at least one predicted helix.", tm_bars),
]
for name, n, *_ in charts:
    assert n == C[name], (name, n, C[name])
assert [c[0] for c in charts] == list(C)
assert sum(v for _, v, _ in sig_bars) == len(lengths)

out = {"total": S["protein_coding"],
       "sources": [{"name": a, "n": b, "title": c, "note": d, "bars": e} for a, b, c, d, e in charts]}
json.dump(out, open(DATA / "functional_charts.json", "w"), ensure_ascii=False, separators=(",", ":"))
for s in out["sources"]:
    print(f"{s['name']:32s} {s['n']:6,d}  {len(s['bars']):2d} barras  1ª: {s['bars'][0][0][:60]} = {s['bars'][0][1]:,}")
