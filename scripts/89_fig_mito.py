#!/usr/bin/env python3
# Derivado de 49_mito_mapa.py: sem "(v4)" no centro, saída TIFF em 89_manuscrito/.
"""Mapa circular do mitogenoma v4 de M. merrillae (todas as features do GenBank), texto em inglês, com cobertura ONT da organela
(scripts/49_mito_cobertura.sh), conteúdo GC e GC skew.
Uso: ~/bin/anaconda3/envs/mitocurator/bin/python scripts/49_mito_mapa.py [gb] [saida_sem_extensao]
Fita + no anel externo, fita - no anel interno; origem (posição 1, trnI) no topo, sentido horário."""
import math
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Wedge
from Bio import SeqIO
from Bio.SeqUtils import gc_fraction

P = Path.home() / "projetos/asf/seminigra/49_mitocondria"
gb = Path(sys.argv[1]) if len(sys.argv) > 1 else P / "10_final/Mmer_mitogenoma_v4.gb"
COB = P / "13_mitocurator/cobertura"
out = P.parent / "89_manuscrito/figuras/Figure_mitogenome_map.tif"
rec = next(SeqIO.parse(gb, "genbank"))
L = len(rec.seq)

AA = {"Ala": "A", "Arg": "R", "Asn": "N", "Asp": "D", "Cys": "C", "Gln": "Q", "Glu": "E", "Gly": "G", "His": "H",
      "Ile": "I", "Leu": "L", "Lys": "K", "Met": "M", "Phe": "F", "Pro": "P", "Ser": "S", "Thr": "T", "Trp": "W",
      "Tyr": "Y", "Val": "V"}
COR = {"nad": "#2f6db5", "cox": "#c8382f", "atp": "#e88a1a", "cytb": "#3a9a4f"}  # complexos I, IV, V, III
COR_RRNA, COR_TRNA, COR_CR = "#7b4fa3", "#555555", "#e6cf5a"


def cor_cds(g):
    for k, c in COR.items():
        if g.lower().startswith(k):
            return c
    return "#888888"


def nome(f):
    g = f.qualifiers.get("gene", [""])[0]
    if f.type == "tRNA":
        sufixo = g[4:] if len(g) > 4 else ""            # trnL2 -> "2"
        aa = AA.get(f.qualifiers.get("product", [""])[0].replace("tRNA-", ""), "?")
        return aa + (sufixo if sufixo.isdigit() else "")
    return {"rrnL": "rrnL (16S)", "rrnS": "rrnS (12S)"}.get(g, g)


def ang(pos):          # posição 0-based -> ângulo em graus (0 = topo, horário)
    return 360.0 * pos / L


def arco(ax, ini, fim, r0, r1, cor, **kw):
    # Wedge em coordenadas cartesianas: theta anti-horário a partir de +x; convertemos (topo, horário)
    t1, t2 = 90 - ang(fim), 90 - ang(ini)
    ax.add_patch(Wedge((0, 0), r1, t1, t2, width=r1 - r0, facecolor=cor, edgecolor="white", linewidth=0.6, **kw))


def xy(a_deg, r):
    a = math.radians(90 - a_deg)
    return r * math.cos(a), r * math.sin(a)


def espalha(itens, gap):
    """Garante separação angular mínima entre rótulos (itens = [(ang, texto, ...)], ordenado por ângulo)."""
    itens = sorted(itens, key=lambda t: t[0])
    pos = [t[0] for t in itens]
    for _ in range(200):
        mexeu = False
        for i in range(1, len(pos)):
            if pos[i] - pos[i - 1] < gap:
                d = (gap - (pos[i] - pos[i - 1])) / 2
                pos[i - 1] -= d
                pos[i] += d
                mexeu = True
        if not mexeu:
            break
    return [(p,) + t[1:] for p, t in zip(pos, itens)]


fig, ax = plt.subplots(figsize=(14, 14))
ax.set_aspect("equal")
ax.axis("off")
R_EXT = (0.80, 0.90)      # fita +
R_INT = (0.68, 0.78)      # fita -
ax.add_patch(Wedge((0, 0), 0.90, 0, 360, width=0.0, facecolor="none"))
for r in (0.90, 0.68):
    ax.add_patch(plt.Circle((0, 0), r, fill=False, edgecolor="#dddddd", linewidth=0.8))

ext, interno = [], []
for f in rec.features:
    if f.type not in ("CDS", "tRNA", "rRNA", "misc_feature"):
        continue
    ini, fim = int(f.location.start), int(f.location.end)
    if f.type == "misc_feature":
        arco(ax, ini, fim, 0.74, 0.84, COR_CR, hatch="////", alpha=0.9)
        continue
    forte = f.location.strand == 1
    r0, r1 = R_EXT if forte else R_INT
    cor = {"CDS": cor_cds(f.qualifiers.get("gene", [""])[0]), "rRNA": COR_RRNA, "tRNA": COR_TRNA}[f.type]
    if f.type == "tRNA":                          # tRNAs mais finos, para a hierarquia visual
        r0, r1 = (r0 + 0.02, r1 - 0.02)
    arco(ax, ini, fim, r0, r1, cor)
    (ext if forte else interno).append(((ang(ini) + ang(fim)) / 2, nome(f), f.type, r1 if forte else r0))

# rótulos: externos (fita +) fora do anel, internos (fita -) dentro
for lista, fora in ((ext, True), (interno, False)):
    ajust = espalha(lista, 2.9 if fora else 3.6)
    for (a_orig, _, _, rb), (a, txt, tipo, _) in zip(sorted(lista, key=lambda t: t[0]), ajust):
        r_lab = 0.97 if fora else (0.56 if "(" in txt else 0.60)
        if tipo == "tRNA":
            r_lab += 0.015 if fora else -0.015
        x0, y0 = xy(a_orig, rb)
        x1, y1 = xy(a, r_lab - (0.015 if fora else -0.015))
        ax.plot([x0, x1], [y0, y1], color="#999999", linewidth=0.5, zorder=1)
        x, y = xy(a, r_lab)
        rot = 90 - a
        rot = rot - 180 if (a > 180) else rot
        if tipo == "tRNA":
            ax.text(x, y, txt, ha="center", va="center", fontsize=9, color=COR_TRNA, rotation=0, fontweight="bold")
        else:
            ax.text(x, y, txt, ha="center", va="center", fontsize=11.5 if tipo == "CDS" else 11.5, rotation=rot,
                    rotation_mode="anchor", color="#222222", fontweight="bold")

# rótulo da região controle
cr = next(f for f in rec.features if f.type == "misc_feature")
a_cr = (ang(int(cr.location.start)) + ang(int(cr.location.end))) / 2
x, y = xy(a_cr, 0.595)
ax.text(x, y, f"Control region\nA+T-rich ({int(cr.location.end) - int(cr.location.start):,} bp)",
        ha="center", va="center", fontsize=11, color="#6b5d00", fontweight="bold")

# escala: marcas a cada 1 kb, números a cada 2 kb (dentro do anel central)
for p in range(0, L, 1000):
    a = ang(p)
    maior = p % 2000 == 0
    x0, y0 = xy(a, 0.905)
    x1, y1 = xy(a, 0.925 if maior else 0.915)
    ax.plot([x0, x1], [y0, y1], color="#444444", linewidth=0.8)
    if maior and p % 4000 == 0:
        xt, yt = xy(a, 1.13)
        ax.text(xt, yt, f"{p // 1000} kb" if p else "1", ha="center", va="center", fontsize=9, color="#444444")

# trilhas internas (de fora para dentro): cobertura ONT, conteúdo GC e GC skew
JAN, PASSO = 500, 100      # janela circular
seq = str(rec.seq).upper()
dobro = seq[-JAN:] + seq + seq[:JAN]
meio = list(range(0, L, PASSO))
gcw, skw = [], []
for p in meio:
    w = dobro[JAN + p - JAN // 2: JAN + p + JAN // 2]
    g, c = w.count("G"), w.count("C")
    gcw.append(100 * (g + c) / len(w))
    skw.append((g - c) / (g + c) if g + c else 0.0)


def profundidade(nome_arq):
    d = [0] * (2 * L)
    for linha in open(COB / nome_arq):
        _, pos, n = linha.split("\t")
        d[int(pos) - 1] = int(n)
    return [d[i] + d[i + L] for i in range(L)]      # referência em dobro


cov_org = profundidade("depth_organela_x2.tsv")


def mediana(v):
    return sorted(v)[len(v) // 2]


def anel(posicoes, raios, base, cor, preenche=True, lw=0.8):
    """Curva fechada em torno do círculo; preenche entre a curva e o raio 'base'."""
    ps = list(posicoes) + [L]
    rs = list(raios) + [raios[0]]
    xs, ys = zip(*(xy(ang(p), r) for p, r in zip(ps, rs)))
    if preenche:
        bx, by = zip(*(xy(ang(p), base) for p in reversed(ps)))
        ax.fill(list(xs) + list(bx), list(ys) + list(by), color=cor, alpha=0.75, linewidth=0)
    else:
        ax.plot(xs, ys, color=cor, linewidth=lw)


def guia(r, estilo="-", cor="#cccccc"):
    ax.add_patch(plt.Circle((0, 0), r, fill=False, edgecolor=cor, linewidth=0.6, linestyle=estilo))


# cobertura da organela: 0 ao máximo; tracejado = mediana fora da região controle
CR0 = int(next(f for f in rec.features if f.type == "misc_feature").location.start)
omax = max(cov_org)
passo_c = list(range(0, L, 20))
C0, C1 = 0.335, 0.455
guia(C0)
anel(passo_c, [C0 + (C1 - C0) * cov_org[p] / omax for p in passo_c], C0, "#4d4d4d")
guia(C0 + (C1 - C0) * mediana(cov_org[:CR0]) / omax, "--", "#222222")

# conteúdo GC: 0..máximo da janela; tracejado = média da molécula
G0, G1 = 0.230, 0.315
gcmax = max(gcw)
gc = 100 * gc_fraction(rec.seq)
guia(G0)
anel(meio, [G0 + (G1 - G0) * v / gcmax for v in gcw], G0, "#2a9d8f")
guia(G0 + (G1 - G0) * gc / gcmax, "--", "#1d6f66")

# GC skew: zero no meio do anel; positivo para fora, negativo para dentro
S0, S1 = 0.125, 0.215
SM, SA = (S0 + S1) / 2, (S1 - S0) / 2
skmax = max(abs(v) for v in skw) or 1.0
anel(meio, [SM + SA * max(v, 0) / skmax for v in skw], SM, "#d1495b")
anel(meio, [SM + SA * min(v, 0) / skmax for v in skw], SM, "#4059ad")
guia(SM, "-", "#888888")

for r, t in ((0.440, "coverage"), (0.300, "GC"), (0.198, "skew")):
    ax.text(0.008, r, t, ha="left", va="center", fontsize=7.5, color="#333333",
            bbox=dict(boxstyle="square,pad=0.1", facecolor="white", edgecolor="none", alpha=0.8))

# centro
ax.text(0, 0.050, "Melipona\nmerrillae", ha="center", va="center", fontsize=10, style="italic", fontweight="bold",
        linespacing=1.0)
ax.text(0, -0.015, "mitogenome", ha="center", va="center", fontsize=7.5)
ax.text(0, -0.050, f"{L:,} bp · circular", ha="center", va="center", fontsize=7.5)
ax.text(0, -0.085, f"GC {gc:.1f}%", ha="center", va="center", fontsize=7.5)

# legenda das trilhas
trilhas = [
    "Inner tracks, from outermost:",
    f"ONT coverage, organellar alignments (divergence < 3%): 0 to {omax:,}× (median {mediana(cov_org[:CR0]):,}×)",
    f"GC content ({JAN} bp window, {PASSO} bp step): 0 to {gcmax:.1f}% (mean {gc:.1f}%)",
    f"GC skew (G−C)/(G+C): red > 0, blue < 0; range ±{skmax:.2f}",
    "coverage median (dashed) excludes the control region, where only gene-anchored reads were included",
    "13 CDS · 22 tRNAs · 2 rRNAs",
]
for i, t in enumerate(trilhas):
    ax.text(0, -1.36 - 0.05 * i, t, ha="center", va="center", fontsize=9, color="#333333")
v = cov_org
print("organela | fora da RC: min", min(v[:CR0]), "mediana", mediana(v[:CR0]), "max", max(v[:CR0]),
      "| RC: min", min(v[CR0:]), "mediana", mediana(v[CR0:]))

# legenda
itens = [("nad (complex I)", COR["nad"]), ("cox (complex IV)", COR["cox"]), ("atp (complex V)", COR["atp"]),
         ("cytb (complex III)", COR["cytb"]), ("rRNA", COR_RRNA), ("tRNA (amino acid letter)", COR_TRNA),
         ("control region", COR_CR)]
for i, (t, c) in enumerate(itens):
    yy = -1.14 - 0.06 * (i // 4)
    xx = -1.0 + (i % 4) * 0.55
    ax.add_patch(plt.Rectangle((xx, yy), 0.045, 0.045, facecolor=c, edgecolor="white", hatch="////" if "control" in t else None))
    ax.text(xx + 0.06, yy + 0.022, t, ha="left", va="center", fontsize=9)
ax.text(0, -1.30, "genes: outer ring = + strand, inner ring = − strand   ·   position 1 (trnI) at top, clockwise",
        ha="center", va="center", fontsize=9, color="#555555")
ax.set_xlim(-1.25, 1.25)
ax.set_ylim(-1.66, 1.2)

import io
from PIL import Image


def salva_tiff(fig, destino, dpi_render, **kw):
    """Rasteriza o vetor no tamanho final e grava TIFF RGB, LZW, marcado com 300 dpi."""
    buf = io.BytesIO()
    fig.savefig(buf, format='png', dpi=dpi_render, facecolor='white', **kw)
    buf.seek(0)
    im = Image.open(buf).convert('RGB')
    im.save(destino, compression='tiff_lzw', dpi=(300, 300))
    print(destino, im.size)
salva_tiff(fig, out, 222, bbox_inches="tight")
