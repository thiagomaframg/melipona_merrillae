#!/usr/bin/env python3
"""Figuras do portal de Melipona merrillae (textos em inglês) em portal_mmerrillae/figures/.

Copia as que já existiam em inglês (snail, composição, mapa do mitogenoma), redesenha as que estavam em
português a partir dos mesmos dados (espectro de k-mers, paisagem de divergência), recorta o título do mapa
Hi-C e gera as que faltavam (visão circular, resumo funcional, sintenia BUSCO com M. capixaba).
"""
import bisect
import collections
import csv
import json
import pathlib
import shutil

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from PIL import Image

P = pathlib.Path.home() / "projetos/asf/seminigra"
CAP = pathlib.Path.home() / "projetos/asf/capixaba"
PORTAL = P / "portal_mmerrillae"
FIG = PORTAL / "figures"
FIG.mkdir(parents=True, exist_ok=True)
S = json.load(open(PORTAL / "data/stats.json"))
lengths = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(P / "75_final/curado.fa.fai")}
plt.rcParams.update({"font.size": 9, "pdf.fonttype": 42})
INK, MUTED, GRID = "#1c2024", "#6b7280", "#e6e5df"


def save(fig, name, dpi=170):
    fig.savefig(FIG / name, dpi=dpi, bbox_inches="tight", facecolor="white")
    plt.close(fig)
    print("ok", name)


def clean_axes(ax):
    ax.spines[["top", "right"]].set_visible(False)


# ---------- cópias ----------
for src, dst in [(P / "81_blobtools/Mmerrillae_75final.snail.png", "snail_plot.png"),
                 (P / "78_satelites_figura/Figure1_composition_and_architecture_Mmer.png",
                  "composition_architecture.png"),
                 (P / "49_mitocondria/10_final/Mmer_mitogenoma_v4_mapa.png", "mitogenome_map.png")]:
    shutil.copy(src, FIG / dst)
    print("ok", dst)

# ---------- mapa Hi-C: só retira o título em português ----------
im = Image.open(P / "69_final/mapa/mapa_geral_250kb.png").convert("RGB")
dark = (np.asarray(im).min(axis=2) < 200).mean(axis=1)
frame = int(np.argmax(dark > 0.7))  # primeira linha longa = borda superior do mapa
assert 40 < frame < 200, frame
im.crop((0, frame - 8, im.width, im.height)).save(FIG / "hic_contact_map.png")
print("ok hic_contact_map.png (topo recortado em", frame - 8, "px)")

# ---------- espectro de k-mers (ONT >= Q25) ----------
fig, (a, b) = plt.subplots(1, 2, figsize=(10, 3.4))
for k, color in ((21, "#2a78d6"), (31, "#eb6834")):
    h = np.loadtxt(P / f"05_kmer_ont/k{k}/ont_k{k}.hist")
    h = h[h[:, 1] > 0]
    m = h[:, 0] <= 300
    a.semilogy(h[m, 0], h[m, 1], color=color, lw=1.4, label=f"k = {k}")
    if k == 21:
        b.loglog(h[:, 0], h[:, 1], color=color, lw=0.7)
a.set_title("ONT reads ≥ Q25, up to 300×", loc="left")
b.set_title("k = 21, full range (log–log)", loc="left")
a.set_ylabel("distinct k-mers")
a.legend(frameon=False)
for ax in (a, b):
    ax.set_xlabel("k-mer coverage")
    ax.grid(color=GRID, lw=0.6)
    clean_axes(ax)
fig.tight_layout()
save(fig, "kmer_spectrum.png")

# ---------- paisagem de divergência ----------
rows = list(csv.DictReader(open(P / "75_final/repeats/tabelas/paisagem_divergencia.tsv"), delimiter="\t"))
x = [int(r["kimura"]) for r in rows]
fig, (a, b) = plt.subplots(2, 1, figsize=(7.4, 6.4), sharex=True)
for name, color in (("MmerSat01", "#2a78d6"), ("MmerSat02", "#eb6834")):
    a.plot(x, [float(r[name]) for r in rows], color=color, lw=2, label=name)
a.set_title("a) Main satellites", loc="left")
groups = [("Transposons de DNA", "DNA transposons", "#1baf7a"), ("LTR", "LTR", "#eda100"),
          ("LINE", "LINE", "#e87ba4"), ("SINE e rolling circle", "SINE and rolling circle", "#008300"),
          ("Origem mitocondrial (NUMT)", "Mitochondrial origin (NUMT)", "#6250d6"),
          ("Intra-array (satélite)", "Satellite intra-array", "#e34948"),
          ("Não classificados", "Unclassified", "#a8a7a2")]
base = np.zeros(len(x))
for col, label, color in groups:
    v = np.array([float(r[col]) for r in rows])
    b.bar(x, v, bottom=base, width=0.85, color=color, label=label, linewidth=0)
    base += v
b.set_title("b) Other categories", loc="left")
b.set_xlabel("Kimura divergence from consensus (%)")
b.set_xlim(-0.8, max(x) + 0.5)
for ax in (a, b):
    ax.set_ylabel("% of genome")
    ax.yaxis.grid(True, color=GRID, lw=0.6)
    ax.set_axisbelow(True)
    ax.legend(frameon=False, fontsize=8)
    clean_axes(ax)
fig.tight_layout()
save(fig, "repeat_landscape.png", 200)

# ---------- visão circular dos maiores scaffolds ----------
big = [s["name"] for s in S["assembly"]["scaffolds"] if s["bp"] >= 5_000_000]
W = 250_000
nb = {s: int(np.ceil(lengths[s] / W)) for s in big}
gene_n = {s: np.zeros(nb[s]) for s in big}
for g in json.load(open(PORTAL / "data/functional_by_gene.json")).values():
    if g["seqid"] in gene_n and g["biotype"] == "protein_coding":
        gene_n[g["seqid"]][(int(g["start"]) + int(g["end"])) // 2 // W] += 1
cover = {k: {s: np.zeros(nb[s]) for s in big} for k in ("MmerSat01", "MmerSat02")}
for line in open(P / "75_final/repeticoes/Mmer_scaffolds.repeats.gff3"):
    f = line.split("\t")
    if len(f) < 9 or f[0] not in nb or f[2] != "satellite_DNA":
        continue
    for key in cover:
        if f"class=Satellite/{key};" in f[8]:
            s, e = int(f[3]) - 1, int(f[4])
            while s < e:
                i = s // W
                step = min(e, (i + 1) * W) - s
                cover[key][f[0]][i] += step
                s += step
gc = {s: np.zeros(nb[s]) for s in big}
name, chunks = None, []


def flush():
    if name in gc:
        seq = np.frombuffer("".join(chunks).upper().encode(), dtype=np.uint8)
        for i in range(nb[name]):
            w = seq[i * W:(i + 1) * W]
            gc[name][i] = 100 * np.isin(w, [71, 67]).sum() / len(w)


with open(P / "75_final/curado.fa") as fh:
    for line in fh:
        if line.startswith(">"):
            flush()
            name, chunks = line[1:].split()[0], []
        elif name in gc:
            chunks.append(line.strip())
flush()
for s in big:
    widths = np.full(nb[s], W, float)
    widths[-1] = lengths[s] - (nb[s] - 1) * W
    for key in cover:
        cover[key][s] = np.clip(cover[key][s] / widths, 0, 1)

gap = 0.012 * 2 * np.pi
span = sum(lengths[s] for s in big)
scale = (2 * np.pi - gap * len(big) - 0.12) / span
fig = plt.figure(figsize=(9, 9))
ax = fig.add_subplot(111, projection="polar")
ax.set_theta_zero_location("N")
ax.set_theta_direction(-1)
ax.set_axis_off()
ax.set_ylim(0, 10.6)
gmax = max(v.max() for v in gene_n.values())
gcmin, gcmax = min(v.min() for v in gc.values()), max(v.max() for v in gc.values())
theta = 0.10
tracks = [("genes", 7.7, 1.5, "#1f6f78"), ("MmerSat01", 6.0, 1.5, "#2a78d6"),
          ("MmerSat02", 4.3, 1.5, "#eb6834"), ("gc", 2.6, 1.5, "#8a63a8")]
for s in big:
    L = lengths[s] * scale
    ax.bar(theta, 0.22, width=L, bottom=9.45, align="edge", color="#c9ced4", lw=0)
    ax.text(theta + L / 2, 10.1, s.replace("scaffold_", ""), ha="center", va="center", fontsize=8, color=INK)
    t = theta + np.arange(nb[s]) * W * scale
    w = np.minimum(np.full(nb[s], W * scale), theta + L - t)
    vals = {"genes": gene_n[s] / gmax, "MmerSat01": cover["MmerSat01"][s], "MmerSat02": cover["MmerSat02"][s],
            "gc": (gc[s] - gcmin) / (gcmax - gcmin)}
    for key, bottom, height, color in tracks:
        ax.bar(t, height, width=w, bottom=bottom, align="edge", color="#f3f4f6", lw=0)
        ax.bar(t, vals[key] * height, width=w, bottom=bottom, align="edge", color=color, lw=0)
    theta += L + gap
ax.text(0, 0.35, f"scaffolds ≥ 5 Mb\n{len(big)} of {len(lengths):,}\n{span / 1e6:.0f} Mb",
        ha="center", va="center", fontsize=9, color=MUTED)
labels = [f"genes per 250 kb (max {int(gmax)})", "MmerSat01 (fraction of window)",
          "MmerSat02 (fraction of window)", f"GC content ({gcmin:.0f}–{gcmax:.0f}%)"]
handles = [plt.Rectangle((0, 0), 1, 1, color=t[3]) for t in tracks]
ax.legend(handles, labels, loc="lower center", bbox_to_anchor=(0.5, -0.06), ncol=2, frameon=False,
          title="tracks, from outer to inner")
save(fig, "circos_landscape.png")

# ---------- resumo funcional ----------
COG = {"J": "Translation, ribosomal structure", "A": "RNA processing and modification", "K": "Transcription",
       "L": "Replication, recombination, repair", "B": "Chromatin structure and dynamics",
       "D": "Cell cycle control, division", "Y": "Nuclear structure", "V": "Defense mechanisms",
       "T": "Signal transduction", "M": "Cell wall/membrane biogenesis", "N": "Cell motility",
       "Z": "Cytoskeleton", "W": "Extracellular structures", "U": "Intracellular trafficking, secretion",
       "O": "Protein modification, turnover, chaperones", "C": "Energy production and conversion",
       "G": "Carbohydrate metabolism", "E": "Amino acid metabolism", "F": "Nucleotide metabolism",
       "H": "Coenzyme metabolism", "I": "Lipid metabolism", "P": "Inorganic ion metabolism",
       "Q": "Secondary metabolites", "R": "General function prediction", "S": "Function unknown"}
A = S["annotation"]
fig, (a, b) = plt.subplots(1, 2, figsize=(11.5, 6.2), gridspec_kw={"width_ratios": [1, 1.25]})
cov = list(A["coverage"].items())[::-1]
a.barh([k.replace(" (", "\n(") for k, _ in cov], [100 * v / A["protein_coding"] for _, v in cov], color="#1f6f78")
for i, (_, v) in enumerate(cov):
    a.text(100 * v / A["protein_coding"] + 1, i, f"{v:,}", va="center", fontsize=8, color=MUTED)
a.set_xlim(0, 112)
a.set_xlabel(f"% of {A['protein_coding']:,} protein-coding genes")
a.set_title("a) Annotation coverage", loc="left")
cog = A["cog"][::-1]
b.barh([f"{c}  {COG.get(c, '')}" for c, _ in cog], [n for _, n in cog], color="#8a63a8")
b.set_xlabel("genes")
b.set_title("b) COG categories (eggNOG)", loc="left")
for ax in (a, b):
    clean_axes(ax)
fig.tight_layout()
save(fig, "functional_overview.png")


# ---------- sintenia por BUSCOs de cópia única com M. capixaba ----------
def busco(path):
    out = {}
    for line in open(path):
        f = line.rstrip("\n").split("\t")
        if not line.startswith("#") and f[1] == "Complete":
            out[f[0]] = (f[2], min(int(f[3]), int(f[4])))
    return out


mer = busco(P / "75_final/busco/hym12/run_hymenoptera_odb12/full_table.tsv")
cap = busco(CAP / "sintenia/vs_mquadri/busco_final/run_hymenoptera_odb12/full_table.tsv")
caplen = {l.split("\t")[0]: int(l.split("\t")[1]) for l in open(CAP / "mcap_final_genome.fa.fai")}
chrs = [f"Chr{i:02d}" for i in range(1, 10)]
offset, acc = {}, 0
for c in chrs:
    offset[c] = acc
    acc += caplen[c]
pairs = collections.defaultdict(list)
for k, (sm, pm) in mer.items():
    if k in cap and cap[k][0] in offset:
        pairs[sm].append((cap[k][0], offset[cap[k][0]] + cap[k][1], pm))
sel = [s for s, v in pairs.items() if len(v) >= 50]


def key(s):
    dom = collections.Counter(c for c, _, _ in pairs[s]).most_common(1)[0][0]
    return dom, np.median([x for c, x, _ in pairs[s] if c == dom])


sel.sort(key=key)
yoff, acc_y = {}, 0
for s in sel:
    yoff[s] = acc_y
    acc_y += lengths[s]
fig, ax = plt.subplots(figsize=(10, 10))
for s in sel:
    ax.scatter([x / 1e6 for _, x, _ in pairs[s]], [(yoff[s] + y) / 1e6 for _, _, y in pairs[s]], s=2.5,
               color="#1f6f78", linewidths=0)
    ax.axhline(yoff[s] / 1e6, color=GRID, lw=0.6)
for c in chrs:
    ax.axvline(offset[c] / 1e6, color=GRID, lw=0.8)
ax.set_xlim(0, acc / 1e6)
ax.set_ylim(acc_y / 1e6, 0)
ax.set_xticks([(offset[c] + caplen[c] / 2) / 1e6 for c in chrs], chrs)
ax.set_yticks([(yoff[s] + lengths[s] / 2) / 1e6 for s in sel], [s.replace("scaffold_", "sc") for s in sel],
              fontsize=7)
ax.tick_params(length=0)
ax.set_xlabel("M. capixaba pseudochromosomes")
ax.set_ylabel("M. merrillae scaffolds (≥ 50 shared BUSCOs)")
save(fig, "synteny_capixaba.png")
used = sum(len(pairs[s]) for s in sel)
shared = sum(len(v) for v in pairs.values())
dom_share = sum(collections.Counter(c for c, _, _ in pairs[s]).most_common(1)[0][1] for s in sel) / used
json.dump({"scaffolds": len(sel), "span_bp": acc_y, "anchors": used, "anchors_all": shared,
           "same_chr_pct": round(100 * dom_share, 1),
           "per_scaffold": {s: collections.Counter(c for c, _, _ in pairs[s]).most_common() for s in sel}},
          open(PORTAL / "data/synteny.json", "w"), indent=1)
print("sintenia:", len(sel), "scaffolds", used, "de", shared, "âncoras; no cromossomo dominante", round(100 * dom_share, 1))
