#!/usr/bin/env python3
"""Extrai a isoforma proteica mais longa por gene a partir da saida do EGAPx.

Entrada : complete.genomic.gff + complete.proteins.faa
Saida   : Mmer_proteins_longest.faa  (IDs limpos, sem '*')
          gene2protein_longest.tsv   (locus_tag -> protein_id -> tamanho)
"""

import sys
from collections import defaultdict

GFF = "../../egapx/out_run/complete.genomic.gff"
FAA = "../../egapx/out_run/complete.proteins.faa"
OUT = "Mmer_proteins_longest.faa"
MAP = "gene2protein_longest.tsv"


def attrs(col9):
    """Parseia o campo 9 do GFF3 em dicionario."""
    d = {}
    for kv in col9.rstrip(";").split(";"):
        if "=" in kv:
            k, v = kv.split("=", 1)
            d[k.strip()] = v.strip()
    return d


# --- 1. GFF: proteina -> mRNA -> gene ---------------------------------------
rna2gene, prot2rna = {}, {}
with open(GFF) as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        f = line.rstrip("\n").split("\t")
        if len(f) < 9:
            continue
        a = attrs(f[8])
        if f[2] in ("mRNA", "transcript"):
            if "ID" in a and "Parent" in a:
                rna2gene[a["ID"]] = a["Parent"]
        elif f[2] == "CDS":
            pid = a.get("protein_id") or a.get("ID")
            par = a.get("Parent")
            if pid and par:
                prot2rna[pid] = par.split(",")[0]

prot2gene = {p: rna2gene[r] for p, r in prot2rna.items() if r in rna2gene}
if not prot2gene:
    sys.exit("ERRO: nenhum vinculo CDS->mRNA->gene extraido do GFF. "
             "Confira os tipos de feature e as chaves do campo 9.")

# --- 2. FASTA: le sequencias (remove '*' -- InterProScan aborta com eles) ---
seqs, sid, buf = {}, None, []
with open(FAA) as fh:
    for line in fh:
        if line.startswith(">"):
            if sid:
                seqs[sid] = "".join(buf).replace("*", "")
            sid, buf = line[1:].split()[0], []
        else:
            buf.append(line.strip())
    if sid:
        seqs[sid] = "".join(buf).replace("*", "")

# --- 3. guarda: IDs do FASTA batem com os do GFF? (usa IDs originais) -------
hit = sum(1 for s in seqs if s in prot2gene)
frac = hit / len(seqs) if seqs else 0
sys.stderr.write(f"proteinas no FASTA : {len(seqs)}\n"
                 f"mapeadas a um gene : {hit} ({frac:.1%})\n")
if frac < 0.95:
    sys.exit(f"ERRO: so {frac:.1%} das proteinas casaram.\n"
             f"  exemplos FASTA: {list(seqs)[:3]}\n"
             f"  exemplos GFF  : {list(prot2gene)[:3]}\n"
             "IDs incompativeis - ajuste a extracao antes de prosseguir.")

# --- 4. escolhe a mais longa por gene (desempate: menor ID) -----------------
best = {}
for pid, seq in seqs.items():
    g = prot2gene.get(pid)
    if g is None:
        continue
    cur = best.get(g)
    if cur is None or len(seq) > len(seqs[cur]) or \
       (len(seq) == len(seqs[cur]) and pid < cur):
        best[g] = pid

# --- 5. saida (IDs limpos: gnl|WGS:ZZZZ| e gene- removidos) ----------------
n_iso = defaultdict(int)
for pid in seqs:
    if pid in prot2gene:
        n_iso[prot2gene[pid]] += 1

with open(OUT, "w") as fo, open(MAP, "w") as fm:
    fm.write("gene_id\tprotein_id\tlength_aa\tn_isoforms\n")
    for g in sorted(best):
        pid = best[g]
        s = seqs[pid]
        pid_out = pid.split("|")[-1]
        gene_out = g[5:] if g.startswith("gene-") else g
        fo.write(f">{pid_out}\n")
        for i in range(0, len(s), 60):
            fo.write(s[i:i + 60] + "\n")
        fm.write(f"{gene_out}\t{pid_out}\t{len(s)}\t{n_iso[g]}\n")

multi = sum(1 for g in best if n_iso[g] > 1)
sys.stderr.write(f"genes com proteina : {len(best)}\n"
                 f"genes multi-isoforma: {multi}\n"
                 f"escrito            : {OUT}\n")
