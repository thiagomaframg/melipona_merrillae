#!/usr/bin/env python3
"""Imagens do mapa de contatos Hi-C dos scaffolds YaHS da grade C (a partir de out_JBAT.hic + out_JBAT.assembly).

Gera em <pasta>/mapa/:
  mapa_geral_250kb.png       - 30 maiores scaffolds (contagens brutas, escala log)
  mapa_scaffolds_1-6.png     - 6 maiores scaffolds a 100 kb, com junções entre contigs, fração de satélite e suporte Hi-C
  juncoes_scaffolds_1-6.tsv  - suporte Hi-C de cada junção entre contigs nesses scaffolds
Suporte numa posição p = contatos que cruzam p entre pares de bins a até 1 Mb um do outro, dividido pela mediana do scaffold.
Uso: python3 44_plot_hic_C.py [pasta, default 41_hic_yahs_C]   (rodar com o Python do env 'cooler')
"""
import collections
import os
import pathlib
import subprocess
import sys
import tempfile

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm

P = pathlib.Path.home() / "projetos/asf/seminigra"
D = pathlib.Path(sys.argv[1]).resolve() if len(sys.argv) > 1 else P / "41_hic_yahs_C"  # pasta da rodada do YaHS
OUT = D / os.environ.get("SAIDA", "mapa")
OUT.mkdir(exist_ok=True)
JAR = pathlib.Path.home() / "bin/juicer_tools.jar"
BED = P / "67_curadoria/satellite_regions.bed"
TMP = pathlib.Path(tempfile.mkdtemp(prefix="hicdump_"))

# ---------- .assembly: fragmentos e scaffolds (cada linha sem '>' é um scaffold, na ordem do mapa) ----------
frag, groups = {}, []
for line in open(D / "out_JBAT.assembly"):
    if line.startswith(">"):
        name, idx, length = line[1:].split()
        frag[int(idx)] = (name, int(length))
    elif line.strip():
        groups.append([int(x) for x in line.split()])
# fragmento -> (contig, início, fim) pelo liftover AGP
lift = {}
for line in open(D / "out_JBAT.liftover.agp"):
    f = line.rstrip("\n").split("\t")
    if len(f) >= 9 and f[4] == "W":
        lift[f[0]] = (f[5], int(f[6]) - 1, int(f[7]))
scaf, pos = [], 0
for g in groups:
    parts, start = [], pos
    for k in g:
        name, length = frag[abs(k)]
        parts.append((pos, pos + length, name, 1 if k > 0 else -1))
        pos += length
    scaf.append((start, pos, parts))
total = pos
assert total == sum(int(l.split()[1]) for l in open(P / "65_hic_yahs/contigs.fa.fai")), total

sat = collections.defaultdict(list)
for line in open(BED):
    c, s, e = line.split()[:3]
    sat[c].append((int(s), int(e)))


# sem out_JBAT.hic (ou com a variável DOS_PARES=1), as contagens saem direto dos pares (out_JBAT.txt, de 'juicer pre -a'),
# acumuladas em matrizes densas do genoma inteiro (100 kb ≈ 0,6 GB; 250 kb ≈ 0,1 GB); são as mesmas contagens brutas do .hic
FROM_PAIRS = bool(os.environ.get("DOS_PARES")) or not (D / "out_JBAT.hic").exists()
binned = {}


def bin_pairs(resolutions=(100000, 250000)):
    import pandas as pd
    mats = {r: np.zeros((total // r + 1,) * 2, dtype=np.int64) for r in resolutions}
    n = 0
    for ch in pd.read_csv(D / "out_JBAT.txt", sep=r"\s+", header=None, usecols=[2, 6], chunksize=5_000_000):
        x, y = ch[2].to_numpy(), ch[6].to_numpy()
        a, b = np.minimum(x, y), np.maximum(x, y)
        for r, m in mats.items():
            nb = len(m)
            key, cnt = np.unique((a // r) * nb + (b // r), return_counts=True)
            m.ravel()[key] += cnt
        n += len(ch)
    print(f"{n} pares acumulados", flush=True)
    binned.update(mats)


def dump(res, region):
    if FROM_PAIRS:
        if not binned:
            bin_pairs()
        s, e = (int(v) for v in region.split(":")[1:])
        b0, b1 = s // res, e // res
        sub = binned[res][b0:b1 + 1, b0:b1 + 1]
        i, j = np.nonzero(sub)
        return np.column_stack([(i + b0) * res, (j + b0) * res, sub[i, j]]).astype(float)
    out = TMP / "m.txt"
    subprocess.run(["java", "-Xmx8G", "-jar", str(JAR), "dump", "observed", "NONE", str(D / "out_JBAT.hic"),
                    region, region, "BP", str(res), str(out)], check=True, stdout=subprocess.DEVNULL)
    a = np.loadtxt(out, ndmin=2)
    out.unlink()
    return a


def dense(a, res, start, end):
    first = start // res
    n = (end - 1) // res - first + 1
    m = np.zeros((n, n))
    i = (a[:, 0] // res).astype(int) - first
    j = (a[:, 1] // res).astype(int) - first
    ok = (i >= 0) & (i < n) & (j >= 0) & (j < n)
    m[i[ok], j[ok]] = a[ok, 2]
    m[j[ok], i[ok]] = a[ok, 2]
    return m, first * res, (first + n) * res


def sat_fraction(parts, start, end, res):
    n = (end - start) // res + 1
    cov = np.zeros(n)
    for s, e, name, strand in parts:
        contig, cs, ce = lift[name]
        for a, b in sat.get(contig, ()):
            a, b = max(a, cs), min(b, ce)
            if a >= b:
                continue
            x, y = (s + a - cs, s + b - cs) if strand > 0 else (s + ce - b, s + ce - a)
            x, y = x - start, y - start
            for k in range(x // res, (y - 1) // res + 1):
                cov[k] += min(y, (k + 1) * res) - max(x, k * res)
    return np.minimum(cov / res, 1)


def support(m, res, win=1_000_000):
    """contatos que cruzam cada fronteira de bin, entre bins separados por até win."""
    w = win // res
    n = len(m)
    v = np.full(n + 1, np.nan)
    for p in range(1, n):
        i = np.arange(max(0, p - w), p)
        j = np.arange(p, min(n, p + w))
        sel = (j[None, :] - i[:, None]) <= w
        v[p] = m[np.ix_(i, j)][sel].sum() / max(sel.sum(), 1)
    return v / np.nanmedian(v)


# ---------- mapa geral ----------
NTOP = 30
end = scaf[NTOP - 1][1]
m, lo, hi = dense(dump(250000, f"assembly:0:{end}"), 250000, 0, end)
fig, ax = plt.subplots(figsize=(13, 13))
ax.imshow(m + 1, cmap="magma_r", norm=LogNorm(1, np.percentile(m[m > 0], 99.5)), extent=(0, hi / 1e6, hi / 1e6, 0),
          interpolation="nearest")
for k, (s, e, _) in enumerate(scaf[:NTOP], 1):
    ax.axvline(e / 1e6, color="#3a7bd5", lw=0.4)
    ax.axhline(e / 1e6, color="#3a7bd5", lw=0.4)
ticks = [(s + e) / 2e6 for s, e, _ in scaf[:12]]
ax.set_xticks(ticks, [str(k) for k in range(1, 13)])
ax.set_yticks(ticks, [str(k) for k in range(1, 13)])
ax.set_title(f"Hi-C, grade C ({D.name}): {NTOP} maiores scaffolds ({end / 1e6:.0f} de {total / 1e6:.0f} Mb), 250 kb, contagens brutas (log)\n"
             "linhas azuis = limites de scaffold; números = scaffolds 1 a 12")
fig.tight_layout()
fig.savefig(OUT / "mapa_geral_250kb.png", dpi=170)
plt.close(fig)

# ---------- 6 maiores scaffolds ----------
RES = 100000
fig = plt.figure(figsize=(18, 17))
outer = fig.add_gridspec(2, 3, hspace=0.16, wspace=0.16)
tsv = open(OUT / "juncoes_scaffolds_1-6.tsv", "w")
tsv.write("scaffold\tposicao_Mb\tcontig_esq\tcontig_dir\tsuporte_relativo\tfracao_satelite_±500kb\n")
for k in range(6):
    s, e, parts = scaf[k]
    m, lo, hi = dense(dump(RES, f"assembly:{s}:{e}"), RES, s, e)
    inner = outer[k].subgridspec(3, 1, height_ratios=[6, 0.8, 0.8], hspace=0.06)
    ax, a1, a2 = (fig.add_subplot(inner[i]) for i in range(3))
    L = (hi - lo) / 1e6
    ax.imshow(m + 1, cmap="magma_r", norm=LogNorm(1, np.percentile(m[m > 0], 99.5)), extent=(0, L, L, 0),
              interpolation="nearest", aspect="auto")
    ax.set_title(f"scaffold_{k + 1}: {(e - s) / 1e6:.1f} Mb, {len(parts)} contigs")
    ax.set_xticks([])
    rel = lambda x: (x - lo) / 1e6
    junc = [p[0] for p in parts[1:]]
    for x in junc:  # junções marcadas como traços na borda superior do mapa
        ax.plot([rel(x)] * 2, [0, L * 0.025], color="#1f5fbf", lw=0.6)
    sup = support(m, RES)
    sf = sat_fraction([(a - lo, b - lo, n, d) for a, b, n, d in parts], 0, hi - lo, RES)[:len(m)]
    xs = np.arange(len(m) + 1) * RES / 1e6
    a1.plot(xs, sup, color="#222222", lw=0.8)
    a1.axhline(0.25, color="#c0392b", lw=0.6, ls="--")
    a1.set_ylim(0, 2)
    a1.set_ylabel("suporte", fontsize=8)
    a2.fill_between(xs[:-1], sf, step="post", color="#2e8b57")
    a2.set_ylim(0, 1)
    a2.set_ylabel("satélite", fontsize=8)
    a2.set_xlabel("Mb")
    for a in (a1, a2):
        a.set_xlim(0, L)
        a.tick_params(labelsize=8)
    a1.set_xticks([])
    for i, x in enumerate(junc, 1):
        b = int(round((x - lo) / RES))
        near = sup[max(1, b - 1):min(len(m), b + 2)]
        v = np.nanmin(near) if len(near) else np.nan
        fs = sf[max(0, b - 5):b + 5].mean()
        tsv.write(f"scaffold_{k + 1}\t{(x - s) / 1e6:.3f}\t{lift[parts[i - 1][2]][0]}\t{lift[parts[i][2]][0]}\t{v:.3f}\t{fs:.2f}\n")
tsv.close()
fig.suptitle(f"Hi-C, grade C ({D.name}): 6 maiores scaffolds a 100 kb (contagens brutas, log). Traços azuis = junções entre contigs. "
             "Suporte = contatos que cruzam o ponto (até 1 Mb) / mediana; tracejado = 0,25. Verde = fração de satélite.",
             fontsize=12, y=0.915)
fig.savefig(OUT / "mapa_scaffolds_1-6.png", dpi=130, bbox_inches="tight")
TMP.rmdir()
print("ok", OUT)
