#!/usr/bin/env python3
"""Zoom do mapa Hi-C nos scaffolds com 2+ contigs de uma versão curada (default 47_curadoria_C/estrita).

Lê out_JBAT.assembly, out_JBAT.liftover.agp e out_JBAT.txt ('juicer pre -a'); grava em <pasta>/mapa/:
  mapa_juncoes.png   - matriz de cada scaffold (100 kb se > 8 Mb, senão 25 kb), junções, suporte e fração de satélite
  contigs_juncoes.tsv - contigs de cada um desses scaffolds, na ordem do mapa
Suporte = contatos que cruzam o ponto entre bins separados por até 1 Mb, dividido pela mediana do scaffold (como no 44).
Uso: python3 48_plot_juncoes_curado.py [pasta]   (rodar com o Python do env 'cooler')
"""
import collections
import pathlib
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LogNorm

P = pathlib.Path.home() / "projetos/asf/seminigra"
D = pathlib.Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else P / "67_curadoria/estrita"
OUT = D / "mapa"
OUT.mkdir(exist_ok=True)
BED = P / "67_curadoria/satellite_regions.bed"

frag, groups = {}, []
for line in open(D / "out_JBAT.assembly"):
    if line.startswith(">"):
        name, idx, length = line[1:].split()
        frag[int(idx)] = (name, int(length))
    elif line.strip():
        groups.append([int(x) for x in line.split()])
lift = {}
for line in open(D / "out_JBAT.liftover.agp"):
    f = line.rstrip("\n").split("\t")
    if len(f) >= 9 and f[4] == "W":
        lift[f[0]] = (f[5], int(f[6]) - 1, int(f[7]))
alvos, pos = [], 0
for k, g in enumerate(groups, 1):  # linha k do .assembly = scaffold_k do AGP curado
    parts, start = [], pos
    for x in g:
        name, length = frag[abs(x)]
        parts.append((pos, pos + length, name, 1 if x > 0 else -1))
        pos += length
    if len(g) > 1:
        res = 100000 if pos - start > 8_000_000 else 25000
        n = (pos - start - 1) // res + 1
        alvos.append((k, start, pos, parts, res, np.zeros((n, n))))
assert pos == sum(int(l.split()[1]) for l in open(P / "65_hic_yahs/contigs.fa.fai")), pos
print("scaffolds com 2+ contigs:", [a[0] for a in alvos], flush=True)

total_pares = 0
for ch in pd.read_csv(D / "out_JBAT.txt", sep=r"\s+", header=None, usecols=[2, 6], chunksize=5_000_000):
    x, y = ch[2].to_numpy(), ch[6].to_numpy()
    for k, s, e, parts, res, m in alvos:
        ok = (x >= s) & (x < e) & (y >= s) & (y < e)
        i, j = (x[ok] - s) // res, (y[ok] - s) // res
        a, b = np.minimum(i, j), np.maximum(i, j)
        np.add.at(m, (a, b), 1)
    total_pares += len(ch)
print(f"{total_pares} pares lidos", flush=True)

sat = collections.defaultdict(list)
for line in open(BED):
    c, s, e = line.split()[:3]
    sat[c].append((int(s), int(e)))


def sat_intervals(parts, start):
    """intervalos de satélite em coordenadas do scaffold."""
    out = []
    for s, e, name, strand in parts:
        contig, cs, ce = lift[name]
        for a, b in sat.get(contig, ()):
            a, b = max(a, cs), min(b, ce)
            if a < b:
                out.append((s - start + a - cs, s - start + b - cs) if strand > 0 else
                           (s - start + ce - b, s - start + ce - a))
    return out


fig = plt.figure(figsize=(9 * len(alvos), 11.5))
outer = fig.add_gridspec(1, len(alvos), wspace=0.18)
tsv = open(OUT / "contigs_juncoes.tsv", "w")
tsv.write("scaffold\tordem\tcontig\torientacao\tinicio_Mb\ttamanho_Mb\tfracao_satelite\n")
for col, (k, s, e, parts, res, m) in enumerate(alvos):
    m = np.triu(m) + np.triu(m, 1).T
    n = len(m)
    iv = sat_intervals(parts, s)
    cov = np.zeros(n)
    for a, b in iv:
        for q in range(a // res, (b - 1) // res + 1):
            cov[q] += min(b, (q + 1) * res) - max(a, q * res)
    w = 1_000_000 // res
    sup = np.full(n + 1, np.nan)
    for p in range(1, n):
        i = np.arange(max(0, p - w), p)
        j = np.arange(p, min(n, p + w))
        sel = (j[None, :] - i[:, None]) <= w
        sup[p] = m[np.ix_(i, j)][sel].sum() / max(sel.sum(), 1)
    sup = sup / np.nanmedian(sup)
    inner = outer[col].subgridspec(3, 1, height_ratios=[6, 0.8, 0.8], hspace=0.07)
    ax, a1, a2 = (fig.add_subplot(inner[i]) for i in range(3))
    L, H = (e - s) / 1e6, n * res / 1e6
    ax.imshow(m + 1, cmap="magma_r", norm=LogNorm(1, np.percentile(m[m > 0], 99.5)), extent=(0, H, H, 0),
              interpolation="nearest", aspect="auto")
    ax.set_xlim(0, L)
    ax.set_ylim(L, 0)
    ax.set_xticks([])
    ax.set_title(f"scaffold_{k}: {L:.2f} Mb, {len(parts)} contigs, {res // 1000} kb")
    for q, (a, b, name, strand) in enumerate(parts, 1):
        contig, cs, ce = lift[name]
        a0, b0 = (a - s) / 1e6, (b - s) / 1e6
        fs = sum(max(0, min(y, b - s) - max(x, a - s)) for x, y in iv) / (b - a)
        tsv.write(f"scaffold_{k}\t{q}\t{contig}\t{'+' if strand > 0 else '-'}\t{a0:.3f}\t{(b - a) / 1e6:.3f}\t{fs:.2f}\n")
        if q > 1:
            ax.axvline(a0, color="#1f9fbf", lw=0.8, ls="--")
            ax.axhline(a0, color="#1f9fbf", lw=0.8, ls="--")
            for axis in (a1, a2):
                axis.axvline(a0, color="#1f9fbf", lw=0.8, ls="--")
        ax.text(b0 - 0.005 * L, (a0 + b0) / 2, str(q), ha="right", va="center", fontsize=8,
                bbox=dict(fc="white", ec="none", alpha=0.7, pad=1))
    xs = np.arange(n + 1) * res / 1e6
    a1.plot(xs, sup, color="#222222", lw=0.8)
    a1.axhline(0.25, color="#c0392b", lw=0.6, ls="--")
    a1.set_ylim(0, 2)
    a1.set_ylabel("suporte", fontsize=8)
    a2.fill_between(xs[:-1], np.minimum(cov / res, 1), step="post", color="#2e8b57")
    a2.set_ylim(0, 1)
    a2.set_ylabel("satélite", fontsize=8)
    a2.set_xlabel("Mb")
    for axis in (a1, a2):
        axis.set_xlim(0, L)
        axis.tick_params(labelsize=8)
    a1.set_xticks([])
tsv.close()
fig.suptitle(f"Hi-C, grade C ({D.name}): scaffolds com junções mantidas (contagens brutas, log). "
             "Tracejado azul = junção; números = ordem dos contigs (contigs_juncoes.tsv).", fontsize=12, y=0.95)
fig.savefig(OUT / "mapa_juncoes.png", dpi=130, bbox_inches="tight")
print("ok", OUT / "mapa_juncoes.png")
