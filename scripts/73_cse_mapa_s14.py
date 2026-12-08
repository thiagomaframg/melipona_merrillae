#!/usr/bin/env python3
"""Mapa Hi-C do fim do scaffold_14 (usa 73_cse_hic/pares.npz)."""
import pathlib
import runpy

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import LogNorm

P = pathlib.Path.home() / "projetos/asf/seminigra"
D = P / "73_cse_hic"
nomes, ini, fim = runpy.run_path(str(P / "scripts/73_cse_hic.py"), run_name="m")["montagem"]()
a, j, b = np.load(D / "pares.npz")["s14"]
s, e, res = 9_000_000, int(fim[13] - ini[13]), 25_000
n = (e - s - 1) // res + 1
m = (j == 14) & (a >= s) & (b >= s)
M = np.zeros((n, n))
np.add.at(M, ((np.minimum(a[m], b[m]) - s) // res, (np.maximum(a[m], b[m]) - s) // res), 1)
M = M + np.triu(M, 1).T
fig, ax = plt.subplots(figsize=(8, 8))
ext = (s / 1e6, (s + n * res) / 1e6)
ax.imshow(M + 1, cmap="magma_r", norm=LogNorm(1, np.percentile(M[M > 0], 99.3)), extent=(*ext, ext[1], ext[0]),
          interpolation="nearest")
for x, c in ((11.528588, "#1f9fbf"), (11.611310, "#1f9fbf"), (12.55, "#2e8b57")):
    ax.axvline(x, color=c, lw=0.8, ls="--")
    ax.axhline(x, color=c, lw=0.8, ls="--")
ax.set_xlim(ext[0], e / 1e6)
ax.set_ylim(e / 1e6, ext[0])
ax.set_title("scaffold_14, de 9 Mb ao fim (25 kb)\nazul = CSH do CRAQ; verde = queda de continuidade no Hi-C")
ax.set_xlabel("Mb")
fig.savefig(D / "mapa_s14_fim.png", dpi=120, bbox_inches="tight")
print("ok")
