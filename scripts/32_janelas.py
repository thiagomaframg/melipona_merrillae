#!/usr/bin/env python3
"""Profundidade por janelas de 10 kb (reads amostradas -> montagem); classifica as janelas em relação ao pico de cópia única."""
import sys, collections
paf, lens = sys.argv[1], sys.argv[2]; W = 10000
ln = {l.split()[0]: int(l.split()[1]) for l in open(lens)}
cov = {c: [0.0] * ((L + W - 1) // W) for c, L in ln.items()}
for l in open(paf):
    f = l.split('\t'); c = f[5]; s, e = int(f[7]), int(f[8]); n = int(f[3]) - int(f[2]); span = max(e - s, 1)
    a = cov[c]; i = s // W
    while i * W < e:
        o = min(e, (i + 1) * W) - max(s, i * W); a[i] += n * o / span; i += 1
dep, wl = [], []
for c, L in ln.items():
    for i, v in enumerate(cov[c]):
        w = min(W, L - i * W)
        if w >= W // 2: dep.append(v / w); wl.append(w)
# pico = moda do histograma (bins de 0,1x) entre 0,5 e 12x, janelas de contigs >= 100 kb
h = collections.Counter()
for c, L in ln.items():
    if L >= 100000:
        for i, v in enumerate(cov[c]):
            w = min(W, L - i * W)
            if w >= W // 2: h[round(v / w, 1)] += w
d0 = max((k for k in h if 0.5 <= k <= 12), key=lambda k: h[k])
tot_len = sum(wl); tot_eq = sum(d * w for d, w in zip(dep, wl)) / d0
print(f"montagem {tot_len/1e6:.1f} Mb | d0 (pico de cópia única) = {d0:.1f}x | genoma equivalente (soma das janelas / d0) ≈ {tot_eq/1e6:.0f} Mb")
cls = [("sem cobertura/baixa (<0,4 d0)", 0, .4), ("cópia única (0,4-1,6 d0)", .4, 1.6), ("2-3 cópias (1,6-3 d0)", 1.6, 3), ("repetitivo (3-6 d0)", 3, 6), ("muito repetitivo (>6 d0)", 6, 1e18)]
for name, lo, hi in cls:
    sel = [(d, w) for d, w in zip(dep, wl) if lo * d0 <= d < hi * d0]
    mb = sum(w for _, w in sel) / 1e6; eq = sum(d * w for d, w in sel) / d0 / 1e6
    print(f"  {name}: {mb:.1f} Mb na montagem ({100*mb*1e6/tot_len:.1f}%), ≈{eq:.0f} Mb de genoma equivalente")
