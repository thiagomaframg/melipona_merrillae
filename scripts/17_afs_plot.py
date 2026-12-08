#!/usr/bin/env python3
"""Espectro de frequência alélica (textos em inglês) a partir de 17_afs_pool/busco_sc.af_d55_75.tsv.

Uso: 17_afs_plot.py [saida.png ...]   (sem argumentos: 17_afs_pool/afs_busco_sc.en.png)
Entrada: 1ª linha "S <sítios com cobertura 55-75x> <sítios variáveis com frequência >= 0,04>", depois
"<início do bin> <nº de sítios>". O primeiro bin (0,02-0,04, na maior parte erros de leitura) é desenhado, mas não
entra no segundo número.
"""
import pathlib
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

D = pathlib.Path.home() / "projetos/asf/seminigra/17_afs_pool"
lines = [l.split() for l in open(D / "busco_sc.af_d55_75.tsv")]
_, sites, variable = lines[0]
bins = sorted((float(f), int(n)) for f, n in lines[1:])
assert sum(n for f, n in bins if f >= 0.04) == int(variable), "o histograma não soma o total de sítios variáveis"
x, y = zip(*bins)

plt.rcParams.update({"font.size": 9, "pdf.fonttype": 42})
fig, axes = plt.subplots(2, 1, figsize=(8, 6.2))
for ax in axes:
    ax.bar(x, y, width=0.018, align="edge", color="#2a78d6")
    for k in range(1, 6):
        ax.axvline(k / 6, color="#c0392b", ls="--", lw=0.9)
    ax.set_ylabel("sites")
    ax.spines[["top", "right"]].set_visible(False)

a, b = axes
a.set_xlim(0, 1)
a.set_title("ONT reads ≥ Q25 on single-copy BUSCO genes, depth 55–75×",
            loc="left")
a.text(0.99, 0.95, "dashed: k/6", color="#c0392b", transform=a.transAxes, ha="right", va="top")
for k in range(1, 5):
    b.axvline(k / 5, color="#1e8449", ls=":", lw=1)
b.set_xlim(0.1, 1)
b.set_ylim(0, max(n for f, n in bins if f >= 0.2) * 1.4)
b.set_title("Zoom (frequency ≥ 0.1; bars above the axis limit are clipped)", loc="left")
b.text(0.99, 0.95, "dashed: k/6   dotted: k/5", transform=b.transAxes, ha="right", va="top")
b.set_xlabel("alternative allele frequency")
fig.tight_layout()
for out in sys.argv[1:] or [D / "afs_busco_sc.en.png"]:
    fig.savefig(out, dpi=170, facecolor="white")
    print("ok", out)
