#!/usr/bin/env python3
"""Cruza a similaridade mitocondrial (49_mito_busca.sh) com satélites, cobertura ONT, circularidade e genes.

Coordenadas internas 0-based semiabertas. Só lê as pastas de origem; escreve em 49_mitocondria/02_tabelas.
Uso: python3 -I -B scripts/49_mito_analise.py
"""
import re
import subprocess
from collections import defaultdict
from pathlib import Path

P = Path.home() / "projetos/asf/seminigra"
W = P / "49_mitocondria"
R, B, O = W / "00_refs", W / "01_busca", W / "02_tabelas"
D = P / "38_purge_sat_grade/C_hc62_nhap6_s040"
O.mkdir(parents=True, exist_ok=True)
MINID, MINLEN = 80.0, 50     # filtro principal (igual ao do capixaba)
GAP = 2000                   # lacuna para unir trechos em um locus
FLANK = 10000                # flanco examinado de cada lado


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
    d, n = {}, None
    for line in open(path):
        if line[0] == ">":
            n = line[1:].split()[0]
            d[n] = []
        else:
            d[n].append(line.strip())
    return {k: "".join(v) for k, v in d.items()}


# ---------- sequências ----------
seqs = {("contigs", k): v for k, v in fasta(P / "45_yahs_noec_C/contigs.fa").items()}
seqs.update({("hap", k): v for k, v in fasta(D / "hap.fa").items()})

# ---------- BLASTN ----------
hits, rev = defaultdict(list), defaultdict(list)
for src in ("contigs", "hap"):
    for line in open(B / f"{src}.vs_mito.tsv"):
        f = line.rstrip("\n").split("\t")
        q, ref, pid, ln = f[0], f[1], float(f[2]), int(f[3])
        if pid < MINID or ln < MINLEN:
            continue
        s, e = int(f[6]) - 1, int(f[7])
        if ref.startswith("REV_"):
            rev[(src, q)].append((s, e))
        else:
            hits[(src, q)].append((s, e, ref, pid, ln, min(int(f[8]), int(f[9])) - 1, max(int(f[8]), int(f[9])), float(f[11])))
mito = {k: merge([(h[0], h[1]) for h in v]) for k, v in hits.items()}

# ---------- satélites (RepeatMasker, só contigs) ----------
sat = defaultdict(lambda: defaultdict(list))
for line in open(P / "44_repeats_anotacao/pass1_v0/Mmer.fasta.out"):
    f = line.split()
    if len(f) < 11 or not f[0].isdigit() or not f[9].startswith("MmerSat"):
        continue
    sat[("contigs", f[4])][f[9].split("-")[0]].append((int(f[5]) - 1, int(f[6])))
# haplótigos não estão no pass1: satélites por blastn próprio
SATLIB = P / "44_repeats_anotacao/lib"
if any(k[0] == "hap" for k in mito):
    for name, lib in (("MmerSat01", "MmerSat01-2453.fa"), ("MmerSat02", "MmerSat02-196.fa")):
        res = subprocess.run(["blastn", "-task", "blastn", "-query", str(D / "hap.fa"), "-subject", str(SATLIB / lib),
                              "-evalue", "1e-5", "-dust", "no", "-outfmt", "6 qseqid qstart qend pident"],
                             capture_output=True, text=True, check=True).stdout
        for line in res.splitlines():
            q, a, b, pid = line.split("\t")
            if float(pid) >= 70:
                sat[("hap", q)][name].append((int(a) - 1, int(b)))
sat = {k: {n: merge(v) for n, v in d.items()} for k, d in sat.items()}

# ---------- cobertura ONT (purge_dups, nomes do p_ctg) ----------
orig = lambda k: re.sub(r"^hap_", "", k[1])
want = defaultdict(list)
for k in mito:
    want[orig(k)].append(k)
cov, covlen, keep = {}, {}, None
allhist = defaultdict(int)
with open(D / "PB.base.cov") as fh:
    for line in fh:
        if line[0] == ">":
            n, L = line[1:].split()
            keep = n if n in want else None
            covlen[n] = int(L)
            if keep:
                cov[n] = []
        else:
            a, b, d = line.split()
            allhist[int(d)] += int(b) - int(a) + 1
            if keep:
                cov[keep].append((int(a) - 1, int(b), int(d)))


def depth(name, regions):
    """mediana da cobertura nas regiões (lista de intervalos)."""
    h, i = defaultdict(int), 0
    rows = cov.get(name, [])
    for s, e, d in rows:
        while i < len(regions) and regions[i][1] <= s:
            i += 1
        j = i
        while j < len(regions) and regions[j][0] < e:
            n = min(e, regions[j][1]) - max(s, regions[j][0])
            if n > 0:
                h[d] += n
            j += 1
    tot, acc = sum(h.values()), 0
    for d in sorted(h):
        acc += h[d]
        if acc * 2 >= tot:
            return d
    return "NA"


# ---------- circularidade e rd (GFA do p_ctg) e AGP ----------
circ, rd = {}, {}
for line in open(P / "37_grade/C_hc62_nhap6_s040/ont_q25.bp.p_ctg.noseq.gfa"):
    f = line.rstrip("\n").split("\t")
    if f[0] == "S":
        m = re.search(r"rd:i:(\d+)", line)
        rd[f[1]] = m.group(1) if m else "NA"
    elif f[0] == "L" and f[1] == f[3] and f[2] == f[4] == "+":
        circ[f[1]] = int(f[5].rstrip("M"))
agp = {}
for line in open(P / "47_curadoria_C/estrita/curado.agp"):
    f = line.rstrip("\n").split("\t")
    if line[0] != "#" and f[4] == "W":
        agp.setdefault(f[5], []).append(f[0])

# ---------- loci ----------
loci = []
for k in sorted(mito):
    L = len(seqs[k])
    satk = sat.get(k, {})
    satall = merge([x for v in satk.values() for x in v])
    for n, (a, b) in enumerate(merge(mito[k], GAP), 1):
        m = clip(mito[k], a, b)
        fl = [(max(0, a - FLANK), a), (b, min(L, b + FLANK))]
        info = []
        for x, y in fl:
            free = subtract([(x, y)], mito[k]) if y > x else []
            s01 = length([i for s, e in free for i in clip(satk.get("MmerSat01", []), s, e)])
            sall = length([i for s, e in free for i in clip(satall, s, e)])
            info.append((length(free), s01, sall))
        h = [h for h in hits[k] if h[0] >= a and h[1] <= b]
        ids = {}
        for ref in ("Mcap_org_CQ947", "Mscut_KP202303"):
            hh = [x for x in h if x[2] == ref]
            ids[ref] = sum(x[3] * x[4] for x in hh) / sum(x[4] for x in hh) if hh else 0
        refcov = length(merge([(x[5], x[6]) for x in h if x[2] == "Mscut_KP202303"])) / 14862
        loci.append(dict(src=k[0], contig=k[1], locus=f"{k[1]}.L{n}", start=a, end=b, span=b - a, mito_bp=length(m),
                         id_cap=ids["Mcap_org_CQ947"], id_scut=ids["Mscut_KP202303"], refcov_scut=refcov,
                         dist_ponta=min(a, L - b), flancoE=info[0][0], flancoD=info[1][0],
                         sat01_flancos=info[0][1] + info[1][1], sat_flancos=info[0][2] + info[1][2],
                         cov_locus=depth(orig(k), m)))

# ---------- genes (tblastn, código 5) nos loci com >=1 kb de sequência mitocondrial ----------
gb = open(R / "Mscutellaris_mtDNA_full.gb").read()
mtseq = re.sub(r"[^acgtn]", "", gb.split("ORIGIN")[1].lower()).upper()
rc = lambda s: s.translate(str.maketrans("ACGT", "TGCA"))[::-1]
bases = "TCAG"
aas = "FFLLSSSSYY**CCWWLLLLPPPPHHQQRRRRIIMMTTTTNNKKSSSSVVVVAAAADDEEGGGG"
CODE = {x + y + z: aas[16 * i + 4 * j + l] for i, x in enumerate(bases) for j, y in enumerate(bases) for l, z in enumerate(bases)}
CODE.update({"TGA": "W", "ATA": "M", "AGA": "S", "AGG": "S"})
prots = {}
for m in re.finditer(r"^     CDS\s+(\S+)\n((?:                     .*\n)+)", gb, re.M):
    gene = re.search(r'/gene="([^"]+)"', m.group(2)).group(1)
    a, b = [int(x) for x in re.findall(r"\d+", m.group(1))][:2]
    nt = mtseq[a - 1:b]
    if m.group(1).startswith("complement"):
        nt = rc(nt)
    prots[gene] = "".join(CODE.get(nt[i:i + 3], "X") for i in range(0, len(nt) - len(nt) % 3, 3)).split("*")[0]
assert len(prots) == 13, prots.keys()
(O / "prot_Mscut.faa").write_text("".join(f">{g}\n{p}\n" for g, p in prots.items()))
G = [l for l in loci if l["mito_bp"] >= 1000]
with open(O / "loci_ge1kb.fa", "w") as fo:
    for l in G:
        k = (l["src"], l["contig"])
        a, b = max(0, l["start"] - 1000), min(len(seqs[k]), l["end"] + 1000)
        fo.write(f">{l['locus']}\n{seqs[k][a:b]}\n")
subprocess.run(["makeblastdb", "-in", str(O / "loci_ge1kb.fa"), "-dbtype", "nucl", "-out", str(O / "loci_db")],
               check=True, capture_output=True)
res = subprocess.run(["tblastn", "-db_gencode", "5", "-seg", "no", "-comp_based_stats", "0", "-evalue", "1e-3",
                      "-num_threads", "8", "-mt_mode", "1", "-max_target_seqs", "100000",
                      "-query", str(O / "prot_Mscut.faa"), "-db", str(O / "loci_db"),
                      "-outfmt", "6 qseqid sseqid qstart qend pident qlen sseq bitscore"],
                     capture_output=True, text=True, check=True).stdout
anyg, intact = defaultdict(dict), defaultdict(set)
for line in res.splitlines():
    g, s, a, b, pid, ql, sseq, bs = line.split("\t")
    c = (int(b) - int(a) + 1) / int(ql)
    # os HSPs espúrios entre proteínas mitocondriais ricas em AT ficam em 15-30% de identidade; ortólogos, >=60%
    if float(pid) < 60:
        continue
    anyg[s][g] = max(anyg[s].get(g, 0), c)
    # íntegro: um único HSP cobrindo >=90% da proteína, sem parada interna (a última posição pode ser a parada)
    if c >= 0.90 and "*" not in sseq.rstrip("*"):
        intact[s].add(g)
# ---------- identidade com o mitogenoma de verificação da própria espécie (fora da repetição em tandem) ----------
ORG = W / "06_mitogenoma/Mmer_mitogenoma_v1.fa"
TANDEM = (14686, 18124)   # repetição de 52 pb (trf) na região controle, excluída da identidade
idorg = {}
if ORG.exists():
    org = "".join(list(fasta(ORG).values()))
    M = len(org)
    (O / "org_x2.fa").write_text(f">org\n{org}{org}\n")
    with open(O / "loci_todos.fa", "w") as fo:
        for l in loci:
            fo.write(f">{l['locus']}\n{seqs[(l['src'], l['contig'])][l['start']:l['end']]}\n")
    res_o = subprocess.run(["blastn", "-task", "blastn", "-query", str(O / "loci_todos.fa"), "-subject", str(O / "org_x2.fa"),
                            "-evalue", "1e-8", "-dust", "yes", "-soft_masking", "true",
                            "-outfmt", "6 qseqid pident qstart qend sstart send bitscore"],
                           capture_output=True, text=True, check=True).stdout
    H = defaultdict(list)
    for line in res_o.splitlines():
        q, pid, a, b, s, e, bs = line.split("\t")
        mid = ((int(s) + int(e)) // 2) % M
        if float(pid) >= 75 and not (TANDEM[0] <= mid < TANDEM[1]):
            H[q].append((float(bs), int(a) - 1, int(b), float(pid)))
    for q, hh in H.items():
        done, num, den = [], 0.0, 0
        for bs, a, b, pid in sorted(hh, reverse=True):
            new = subtract([(a, b)], done)
            n = length(new)
            num += n * pid
            den += n
            done = merge(done + new)
        if den:
            idorg[q] = (num / den, den)
for l in loci:
    n = l["locus"]
    l["id_org"] = idorg.get(n, (0.0, 0))[0]
    l["bp_comparados_org"] = idorg.get(n, (0.0, 0))[1]
    l["genes_presentes"] = sum(c >= 0.5 for c in anyg.get(n, {}).values())
    l["genes_integros"] = len(intact.get(n, ()))
    l["lista_integros"] = ",".join(sorted(intact.get(n, ()))) or "-"

cols = list(loci[0])
with open(O / "mito_loci.tsv", "w") as fo:
    fo.write("\t".join(cols) + "\n")
    for l in loci:
        fo.write("\t".join(f"{l[c]:.3f}" if isinstance(l[c], float) else str(l[c]) for c in cols) + "\n")

# ---------- contigs ----------
tot, acc = sum(allhist.values()), 0
for d in sorted(allhist):
    acc += allhist[d]
    if acc * 2 >= tot:
        print("mediana de cobertura do genoma:", d)
        break
rows = []
for k in sorted(mito):
    src, c = k
    L, o = len(seqs[k]), orig(k)
    ls = [l for l in loci if (l["src"], l["contig"]) == k]
    h = hits[k]
    wid = lambda ref: (lambda hh: sum(x[3] * x[4] for x in hh) / sum(x[4] for x in hh) if hh else 0)([x for x in h if x[2] == ref])
    satk = sat.get(k, {})
    nonm = subtract([(0, L)], mito[k])
    gint = set().union(*[intact.get(l["locus"], set()) for l in ls])
    rows.append(dict(
        origem=src, contig=c, scaffold=",".join(agp.get(c, [])) if src == "contigs" else "-", tamanho=L,
        circular="sim" if o in circ and src == "contigs" else "nao", sobrep_circ=circ.get(o, 0) if src == "contigs" else 0,
        rd=rd.get(o, "NA"), mito_bp=length(mito[k]), frac_mito=length(mito[k]) / L,
        rev_bp=length(merge(rev.get(k, []))), id_cap=wid("Mcap_org_CQ947"), id_scut=wid("Mscut_KP202303"),
        refcov_scut=length(merge([(x[5], x[6]) for x in h if x[2] == "Mscut_KP202303"])) / 14862,
        frac_sat01=length(satk.get("MmerSat01", [])) / L, frac_sat02=length(satk.get("MmerSat02", [])) / L,
        cov_contig=depth(o, [(0, L)]), cov_mito=depth(o, mito[k]), cov_fora=depth(o, nonm) if nonm else "NA",
        n_loci=len(ls), loci_ge1kb=sum(l["mito_bp"] >= 1000 for l in ls), loci_ge15kb=sum(l["mito_bp"] >= 15000 for l in ls),
        maior_locus=max(l["span"] for l in ls), max_genes_presentes=max(l["genes_presentes"] for l in ls),
        max_genes_integros=max(l["genes_integros"] for l in ls), genes_integros_uniao=len(gint)))
cols = list(rows[0])
with open(O / "mito_contigs.tsv", "w") as fo:
    fo.write("\t".join(cols) + "\n")
    for r in sorted(rows, key=lambda r: -r["mito_bp"]):
        fo.write("\t".join(f"{r[c]:.3f}" if isinstance(r[c], float) else str(r[c]) for c in cols) + "\n")
print(f"{len(rows)} sequências com similaridade mitocondrial; {len(loci)} loci; "
      f"mito {sum(r['mito_bp'] for r in rows if r['origem']=='contigs')/1e6:.2f} Mb nos contigs; "
      f"controle invertido {sum(length(merge(v)) for v in rev.values())} pb")
