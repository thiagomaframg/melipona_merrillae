#!/usr/bin/env python3
"""Referência para a cauda do scaffold_7: nas pontas com telômero dos scaffolds >= 5 Mb, que fração dos pares Hi-C dos
66.044 pb terminais (excluídos os internos ao trecho) vai para o próprio scaffold? Compara com um trecho do mesmo
tamanho a 150 kb da ponta."""
import pathlib
import runpy

import numpy as np
import pandas as pd

P = pathlib.Path.home() / "projetos/asf/seminigra"
nomes, ini, fim = runpy.run_path(str(P / "scripts/73_cse_hic.py"), run_name="m")["montagem"]()
fai = {l.split()[0]: int(l.split()[1]) for l in open(P / "69_final/curado.fa.fai")}
pontas = []
for l in open(P / "71_qualidade/extra/telomeros.txt"):
    f = l.split()
    if len(f) == 4 and f[1] in ("inicio", "fim") and f[2].isdigit() and int(f[2]) >= 5_000_000:
        pontas.append((int(f[0].split("_")[1]), f[1]))
W = 66_044
tr = []                                   # (scaffold, ponta, rótulo, ini, fim) em coordenadas 'assembly'
for k, lado in pontas:
    assert fim[k - 1] - ini[k - 1] == fai[f"scaffold_{k}"] or k == 2
    s, e = ini[k - 1], fim[k - 1]
    for rot, d in (("ponta", 0), ("a_150kb", 150_000)):
        a = e - W - d if lado == "fim" else s + d
        tr.append((k, lado, rot, a, a + W))
cont = np.zeros((len(tr), 2), dtype=np.int64)
for ch in pd.read_csv(P / "69_final/out_JBAT.txt", sep=r"\s+", header=None, usecols=[2, 6], chunksize=5_000_000):
    x, y = ch[2].to_numpy(), ch[6].to_numpy()
    for i, (k, lado, rot, a, b) in enumerate(tr):
        s, e = ini[k - 1], fim[k - 1]
        for p, q in ((x, y), (y, x)):
            o = q[(p >= a) & (p < b)]
            o = o[~((o >= a) & (o < b))]
            cont[i] += (len(o), int(((o >= s) & (o < e)).sum()))
print("scaffold\tponta\ttrecho\tpares\tpct_mesmo_scaffold")
for (k, lado, rot, a, b), (n, m) in zip(tr, cont):
    print(f"scaffold_{k}\t{lado}\t{rot}\t{n}\t{100 * m / max(n, 1):.1f}")
