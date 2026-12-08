#!/usr/bin/env python3
"""Cauda do scaffold_7 e perfil de continuidade Hi-C ao longo dos scaffolds 1, 7 e 14 (usa 73_cse_hic/pares.npz)."""
import pathlib
import runpy
import sys

import numpy as np

P = pathlib.Path.home() / "projetos/asf/seminigra"
D = P / "73_cse_hic"
nomes, ini, fim = runpy.run_path(str(P / "scripts/73_cse_hic.py"), run_name="m")["montagem"]()
tam = fim - ini
z = np.load(D / "pares.npz")


def pontas(k):           # pares internos ao scaffold são guardados uma só vez: espelha para contar as duas pontas
    a, j, b = z[f"s{k}"]
    m = j == k
    return np.concatenate([a, b[m]]), np.concatenate([j, j[m]]), np.concatenate([b, a[m]])


print("== trecho terminal do scaffold_7 (17,595 Mb ao fim) e trechos internos de mesmo tamanho")
L7 = int(tam[6])
n = L7 - 17_595_000
for nome, s in (("cauda", 17_595_000), ("17,49 Mb", 17_490_000), ("17,35 Mb", 17_350_000), ("inicio do s7", 0)):
    a, j, b = pontas(7)
    sel = (a >= s) & (a < s + n) & ~((j == 7) & (b >= s) & (b < s + n))
    tot = int(sel.sum())
    ids, c = np.unique(j[sel], return_counts=True)
    dens = sorted(((v / (tam[i - 1] / 1e6), i, v) for i, v in zip(ids, c) if tam[i - 1] >= 500_000), reverse=True)
    print(f"{nome}: {tot} pares para fora do trecho; scaffold_7 {100 * (j[sel] == 7).sum() / tot:.1f}% | "
          "pares por Mb do parceiro: " + "; ".join(f"s{i} {d:.0f}" for d, i, v in dens[:6]))
for k in (1, 7, 14):
    a, j, b = z[f"s{k}"]
    m = j == k
    lo, hi = np.minimum(a[m], b[m]), np.maximum(a[m], b[m])
    o = np.argsort(lo, kind="stable")
    lo, hi = lo[o], hi[o]

    def conta(a0, a1, b0, b1):
        i, q = np.searchsorted(lo, [a0, a1])
        return int(((hi[i:q] >= b0) & (hi[i:q] < b1)).sum())

    for w in (50_000, 250_000):
        v = []
        for p in range(w, int(tam[k - 1]) - w + 1, 10_000):
            e, d = conta(p - w, p, p - w, p), conta(p, p + w, p, p + w)
            if e >= 200 and d >= 200:
                v.append((conta(p - w, p, p, p + w) / np.sqrt(e * d), p, e, d))
        med = np.median([x[0] for x in v])
        baixos = []
        for sc, p, e, d in sorted(v):
            if all(abs(p - q) > 2 * w for _, q in baixos):
                baixos.append((sc, p))
            if len(baixos) == 5:
                break
        print(f"scaffold_{k} janela {w // 1000} kb: mediana {med:.3f}; 5 menores: " +
              ", ".join(f"{p / 1e6:.2f} Mb={sc:.3f}" for sc, p in baixos))
a, j, b = pontas(14)
L14 = int(tam[13])
print("== parceiros por faixa de 100 kb no fim do scaffold_14")
for s in range(12_338_708, L14 - 1, 100_000):
    sel = (a >= s) & (a < s + 100_000) & ~((j == 14) & (b >= s) & (b < s + 100_000))
    tot = int(sel.sum())
    ids, c = np.unique(j[sel], return_counts=True)
    top = sorted(zip(c, ids), reverse=True)[:4]
    print(f"{s / 1e6:.2f}: {tot} pares; " + "; ".join(f"s{i} {100 * v / tot:.1f}% ({tam[i - 1] / 1e6:.2f} Mb)" for v, i in top))
