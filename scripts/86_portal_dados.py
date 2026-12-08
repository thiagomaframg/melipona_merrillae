#!/usr/bin/env python3
"""Dados do portal de Melipona merrillae: JSONs de busca e ficha de gene, tabelas, estatísticas e downloads.

Entradas: montagem 75_final, anotação filtro_v3 (IDs do depósito, ADC1G2_N), eggNOG, InterProScan 6,
repetições da 75_final e mitogenoma v4. Nada é alterado nas entradas.
Saídas: portal_mmerrillae/{data,downloads}/
"""
import collections
import csv
import gzip
import hashlib
import json
import pathlib
import re
import shutil
import subprocess
from urllib.parse import unquote

P = pathlib.Path.home() / "projetos/asf/seminigra"
PORTAL = P / "portal_mmerrillae"
DATA, DOWN = PORTAL / "data", PORTAL / "downloads"
for d in (DATA, DOWN):
    d.mkdir(parents=True, exist_ok=True)

GENOME = P / "75_final/curado.fa"
GFF = P / "80_anotacao/submissao/Mmer_v3_nomes_ADC1G2.gff3"
FUNC = P / "80_anotacao/filtro_v3/tabela_funcional_Mmer_v3.tsv"
PROT = P / "80_anotacao/filtro_v3/Mmer_proteins_longest_v3.faa"
EGG = P / "80_anotacao/funcional/eggnog/Mmer_eggnog.emapper.annotations"
IPS = P / "80_anotacao/funcional/interproscan6/interproscan6/Mmer_go_pathways_out/Mmer_proteins_longest.faa.tsv"
REP = P / "75_final/repeticoes/Mmer_scaffolds.repeats.gff3"
CATS = P / "75_final/repeticoes/categorias.tsv"
CLASSES = P / "75_final/repeats/tabelas/classes.tsv"
MITO = P / "49_mitocondria/10_final"
OBO = pathlib.Path.home() / "projetos/data/TRINOTATE_DATA_DIR/go-basic.obo"
KEGG = pathlib.Path.home() / "projetos/data/kegg_pathway_list.txt"


def new_id(x):
    return x.replace("egapxtmp_", "ADC1G2_")


def attrs(c9):
    return dict(kv.split("=", 1) for kv in c9.rstrip(";").split(";") if "=" in kv)


def clean(x):
    return "" if x in ("-", None) else x


def bgzip_to(text_bytes_iter, dest):
    with open(dest, "wb") as out:
        p = subprocess.Popen(["bgzip", "-c", "-@", "8"], stdin=subprocess.PIPE, stdout=out)
        for chunk in text_bytes_iter:
            p.stdin.write(chunk)
        p.stdin.close()
        assert p.wait() == 0


# ---------- montagem ----------
lengths = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(f"{GENOME}.fai")}
total = sum(lengths.values())
assert total == 870892031 and len(lengths) == 2130, (total, len(lengths))

# ---------- GFF ----------
genes, products, ncrnas, rna_gene = {}, {}, [], {}
NC = {"ncRNA", "transcript", "rRNA", "tRNA", "snRNA", "snoRNA", "pseudogenic_rRNA", "RNase_MRP_RNA",
      "RNase_P_RNA", "SRP_RNA", "scaRNA"}
for line in open(GFF):
    if line.startswith("#"):
        continue
    f = line.rstrip("\n").split("\t")
    if len(f) < 9:
        continue
    seqid, typ, s, e, strand, A = f[0], f[2], f[3], f[4], f[6], attrs(f[8])
    if typ in ("gene", "pseudogene"):
        assert seqid in lengths, seqid
        gid = A["ID"].removeprefix("gene-")
        genes[gid] = {"gene_id": gid, "seqid": seqid, "start": s, "end": e, "strand": strand,
                      "biotype": A.get("gene_biotype", typ), "gene_symbol": A.get("gene", ""),
                      "product": unquote(A.get("description", ""))}
        continue
    if typ == "mRNA" or typ in NC:
        gid = A.get("Parent", "").removeprefix("gene-")
        product = unquote(A.get("product", ""))
        product = re.sub(r", transcript variant X\d+$", "", product)
        if product:
            products.setdefault(gid, product)
        if gid in genes and not genes[gid]["gene_symbol"] and A.get("gene"):
            genes[gid]["gene_symbol"] = A["gene"]
    if typ in NC:
        if typ == "ncRNA":
            cls = A.get("ncRNA_class", "ncRNA")
        elif typ == "transcript":
            cls = "misc_RNA"
        else:
            cls = typ
        ncrnas.append({"rna_id": A["ID"].removeprefix("rna-"), "gene_id": A.get("Parent", "").removeprefix("gene-"),
                       "type": cls, "seqid": seqid, "start": s, "end": e, "strand": strand,
                       "product": unquote(A.get("product", ""))})
for gid, g in genes.items():
    g["product"] = g["product"] or products.get(gid, "")
coding = {g for g, v in genes.items() if v["biotype"] == "protein_coding"}
assert len(coding) == 10553 and len(genes) == 12456, (len(coding), len(genes))

# ---------- tabela funcional do projeto (Swiss-Prot, GO, SignalP, Phobius) ----------
func = {new_id(r["gene_id"]): r for r in csv.DictReader(open(FUNC), delimiter="\t")}

# ---------- eggNOG ----------
egg, hdr = {}, None
for line in open(EGG):
    if line.startswith("#query"):
        hdr = line[1:].rstrip("\n").split("\t")
    elif not line.startswith("#"):
        f = line.rstrip("\n").split("\t")
        egg[new_id(f[0])] = dict(zip(hdr, f))

# ---------- InterProScan ----------
ips = collections.defaultdict(lambda: {"interpro": {}, "pfam": set(), "go": set(), "path": set()})
pfam_desc, ipr_desc = {}, {}
for line in open(IPS):
    f = line.rstrip("\n").split("\t")
    if len(f) < 5:
        continue
    d = ips[new_id(f[0])]
    if f[3].lower() == "pfam" and f[4].startswith("PF"):
        d["pfam"].add(f[4])
        pfam_desc.setdefault(f[4], f[5])
    if len(f) > 12 and f[11] not in ("", "-"):
        d["interpro"][f[11]] = f[12]
        ipr_desc[f[11]] = f[12]
    if len(f) > 13:
        d["go"].update(re.findall(r"GO:\d+", f[13]))

# ---------- tabela por gene ----------
by_gene = {}
for gid in sorted(genes):
    g = dict(genes[gid])
    if gid in coding:
        r = func[gid]
        pid = new_id(r["protein_id"])
        e, i = egg.get(pid, {}), ips.get(pid, {"interpro": {}, "pfam": set()})
        sp = ""
        if clean(r["SwissProt_insecta"]):
            sp = f'{r["SwissProt_insecta"]}|{r["SP_ident"]}|{r["SP_cobertura"]}'
        signal = ""
        if clean(r["SignalP_tipo"]) and r["SignalP_tipo"] != "nao_recalculado":
            signal = f'{r["SignalP_tipo"]} (residues {r["SignalP_posicao"]})'
        tm = r["Phobius_n_TM"] if r["Phobius_n_TM"].isdigit() else ""
        g.update({
            "rep_protein": pid,
            "interpro": "|".join(f"{k}:{v}" for k, v in sorted(i["interpro"].items())),
            "pfam": "|".join(sorted(i["pfam"])),
            "go": clean(r["GO"]).replace(",", "|"),
            "kegg_ko": clean(e.get("KEGG_ko")),
            "kegg_pathway": clean(e.get("KEGG_Pathway")),
            "ec": clean(e.get("EC")),
            "cazy": clean(e.get("CAZy")),
            "cog_category": clean(e.get("COG_category")),
            "eggnog_name": clean(e.get("Preferred_name")),
            "eggnog_desc": clean(e.get("Description")),
            "swissprot": sp,
            "signalp": signal,
            "tm_helices": tm,
        })
        g["_egg"] = bool(e)
    by_gene[gid] = g

cov = {
    "InterPro": sum(1 for g in coding if by_gene[g]["interpro"]),
    "Pfam": sum(1 for g in coding if by_gene[g]["pfam"]),
    "GO": sum(1 for g in coding if by_gene[g]["go"]),
    "KEGG KO": sum(1 for g in coding if by_gene[g]["kegg_ko"]),
    "eggNOG": sum(1 for g in coding if by_gene[g]["_egg"]),
    "Swiss-Prot (insects)": sum(1 for g in coding if by_gene[g]["swissprot"]),
    "SignalP": sum(1 for g in coding if by_gene[g]["signalp"]),
    "Transmembrane helix (Phobius)": sum(1 for g in coding if by_gene[g]["tm_helices"] not in ("", "0")),
}
annotated = sum(1 for g in coding if by_gene[g]["_egg"] or by_gene[g]["interpro"] or by_gene[g]["swissprot"])
for g in by_gene.values():
    g.pop("_egg", None)
json.dump(by_gene, open(DATA / "functional_by_gene.json", "w"), separators=(",", ":"))

# ---------- índice de busca ----------
search = []
for gid, g in by_gene.items():
    x = " ".join(filter(None, [g["gene_symbol"], g.get("eggnog_name"),
                               " ".join(k.split(":")[0] for k in g.get("interpro", "").split("|") if k),
                               g.get("pfam", "").replace("|", " "), g.get("go", "").replace("|", " "),
                               g.get("kegg_ko", "")]))
    search.append({"i": gid, "k": "gene", "n": g["gene_symbol"] or gid, "c": g["seqid"], "s": g["start"],
                   "e": g["end"], "t": g["strand"], "b": g["biotype"], "p": g["product"], "x": x})
for n in ncrnas:
    search.append({"i": n["rna_id"], "k": "ncRNA", "n": n["rna_id"], "c": n["seqid"], "s": n["start"],
                   "e": n["end"], "t": n["strand"], "b": n["type"], "p": n["product"], "x": ""})
json.dump(search, open(DATA / "gene_search_index.json", "w"), separators=(",", ":"))

# ---------- resumos para as páginas ----------
cog, pfam, go, kegg = (collections.Counter() for _ in range(4))
OVERVIEW = {"01100", "01110", "01120", "01130", "01200", "01210", "01212", "01220", "01230", "01232",
            "01240", "01250"}
for gid in coding:
    g = by_gene[gid]
    cog.update(c for c in set(g["cog_category"]) if c.isalpha())
    pfam.update(x for x in g["pfam"].split("|") if x)
    go.update(x for x in g["go"].split("|") if x)
    kegg.update({re.sub(r"\D", "", t)[-5:] for t in g["kegg_pathway"].split(",") if t} - OVERVIEW)
go_name, cur = {}, None
for line in open(OBO):
    if line.startswith("["):
        cur = None
    elif line.startswith("id: GO:"):
        cur = line[4:].strip()
    elif line.startswith("name:") and cur:
        go_name[cur] = line[6:].strip()
kegg_name = {}
for line in open(KEGG):
    f = line.rstrip("\n").split("\t")
    if len(f) >= 2:
        kegg_name[re.sub(r"\D", "", f[0])[-5:]] = f[1]

sc_genes = collections.Counter(by_gene[g]["seqid"] for g in coding)
order = sorted(lengths, key=lambda s: -lengths[s])
desc = sorted(lengths.values(), reverse=True)


def nx(frac):
    acc = 0
    for i, v in enumerate(desc, 1):
        acc += v
        if acc >= total * frac:
            return v, i


cats = [(r["categoria"], int(r["pb"]), float(r["pct_scaffolds"]))
        for r in csv.DictReader(open(CATS), delimiter="\t")]
sats = {r["classe"]: (int(r["pb"]), float(r["pct_genoma"]))
        for r in csv.DictReader(open(CLASSES), delimiter="\t") if r["categoria"] == "Satélite"}
nc_gene_biotype = collections.Counter(genes[n["gene_id"]]["biotype"] for n in ncrnas if n["type"] == "misc_RNA")

stats = {
    "assembly": {"total_bp": total, "n_scaffolds": len(lengths), "n_contigs": 2131,
                 "n50": nx(0.5)[0], "l50": nx(0.5)[1], "n90": nx(0.9)[0], "largest": desc[0], "smallest": desc[-1],
                 "scaffolds": [{"name": s, "bp": lengths[s], "genes": sc_genes[s]} for s in order[:30]],
                 "scaffolds_with_genes": len(sc_genes)},
    "annotation": {"protein_coding": len(coding), "genes_total": len(genes),
                   "pseudogenes": sum(1 for v in genes.values() if "pseudogene" in v["biotype"]),
                   "mrna": sum(1 for l in open(GFF) if "\tmRNA\t" in l),
                   "annotated": annotated, "coverage": cov,
                   "cog": cog.most_common(),
                   "top_pfam": [(k, pfam_desc.get(k, "—"), n) for k, n in pfam.most_common(25)],
                   "top_go": [(k, go_name.get(k, "—"), n) for k, n in go.most_common(25)],
                   "top_kegg": [(k, kegg_name.get(k, "—"), n) for k, n in kegg.most_common(25)]},
    "ncrna": {"total": len(ncrnas), "by_type": collections.Counter(n["type"] for n in ncrnas).most_common(),
              "misc_rna_in_coding_genes": nc_gene_biotype["protein_coding"]},
    "repeats": {"categories": cats, "satellites": sats},
}
assert abs(sum(p for c, _, p in cats if c not in ("Total repetitivo (sem organela)", "Não anotado (inclui lacunas)"))
           - 75.112) < 0.01
stats["records"] = len(search)

# ---------- mitogenoma ----------
mito_rows = list(csv.DictReader(open(MITO / "genes_v4.tsv"), delimiter="\t"))
stats["mito"] = {"length": 18359, "genes": mito_rows}
json.dump(stats, open(DATA / "stats.json", "w"), indent=1, ensure_ascii=False)

# ---------- downloads ----------
with open(GENOME, "rb") as fh:
    bgzip_to(iter(lambda: fh.read(1 << 22), b""), DOWN / "Mmerrillae_genome.fasta.gz")

with open(GFF) as fh:
    bgzip_to((l.replace("gnl|WGS:ZZZZ|", "").encode() for l in fh), DOWN / "Mmerrillae_genes.gff3.gz")

recs, name = {}, None
for line in open(PROT):
    if line.startswith(">"):
        name = new_id(line[1:].split()[0])
        recs[name] = []
    else:
        recs[name].append(line)
assert len(recs) == len(coding), (len(recs), len(coding))
assert all(by_gene[g]["rep_protein"] in recs for g in coding)
bgzip_to((f">{n} {by_gene[n.rsplit('-P', 1)[0]]['product']}\n{''.join(s)}".encode() for n, s in recs.items()),
         DOWN / "Mmerrillae_proteins.faa.gz")

COLS = ["gene_id", "gene_symbol", "seqid", "start", "end", "strand", "biotype", "product", "rep_protein",
        "interpro", "pfam", "go", "kegg_ko", "kegg_pathway", "ec", "cazy", "cog_category", "eggnog_name",
        "eggnog_desc", "swissprot", "signalp", "tm_helices"]
with open(DOWN / "Mmerrillae_functional_annotation.tsv", "w", newline="") as out:
    w = csv.DictWriter(out, COLS, delimiter="\t", restval="", extrasaction="ignore", lineterminator="\n")
    w.writeheader()
    w.writerows(by_gene.values())
with open(DOWN / "Mmerrillae_ncRNA.tsv", "w", newline="") as out:
    w = csv.DictWriter(out, list(ncrnas[0]), delimiter="\t", lineterminator="\n")
    w.writeheader()
    w.writerows(ncrnas)
with open(REP, "rb") as fh:
    bgzip_to(iter(lambda: fh.read(1 << 22), b""), DOWN / "Mmerrillae_repeats.gff3.gz")

shutil.copy(MITO / "Mmer_mitogenoma_v4.fasta", DOWN / "Mmerrillae_mitogenome.fasta")
gb = (MITO / "Mmer_mitogenoma_v4.gb").read_text()
# o usuário declarou o v4 final (07/12/2026): só a palavra "draft" sai da DEFINITION desta cópia
gb, n = re.subn(r"\(draft;\s+", "(", gb)
assert n == 1
(DOWN / "Mmerrillae_mitogenome.gb").write_text(gb)
shutil.copy(MITO / "Mmer_mitogenoma_v4_mapa.pdf", DOWN / "Mmerrillae_mitogenome_map.pdf")

with open(DOWN / "md5sums.txt", "w") as out:
    for f in sorted(DOWN.iterdir()):
        if f.name != "md5sums.txt":
            h = hashlib.md5()
            with open(f, "rb") as fh:
                for c in iter(lambda: fh.read(1 << 22), b""):
                    h.update(c)
            out.write(f"{h.hexdigest()}  {f.name}\n")

print("genes", len(genes), "codificantes", len(coding), "ncRNA", len(ncrnas), "busca", len(search))
print("cobertura", cov, "algum", annotated)
print("misc_RNA em genes codificantes", nc_gene_biotype)
print("N50/L50/N90", nx(0.5), nx(0.9))
