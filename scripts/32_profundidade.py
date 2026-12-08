#!/usr/bin/env python3
"""Profundidade de uma amostra de reads por contig; estima o genoma representado (bases alinhadas / profundidade de cópia única)."""
import sys, collections
paf, lens, nreads_bases = sys.argv[1], sys.argv[2], float(sys.argv[3])
ln = {l.split()[0]: int(l.split()[1]) for l in open(lens)}
al = collections.Counter(); tot = 0
for l in open(paf):
    f = l.split('\t'); al[f[5]] += int(f[8]) - int(f[7]); tot += int(f[3]) - int(f[2])
A = sum(ln.values())
big = sorted(((al[c] / L, L) for c, L in ln.items() if L >= 1_000_000))
if not big: big = sorted(((al[c] / L, L) for c, L in ln.items() if L >= 100_000))
cum = 0; half = sum(L for _, L in big) / 2
for d, L in big:
    cum += L
    if cum >= half: d0 = d; break
print(f"montagem {A/1e6:.1f} Mb | profundidade de cópia única (mediana ponderada, contigs >=1 Mb) d0 = {d0:.2f}x")
cls = collections.OrderedDict([("baixa (<0,6 d0)", (0, .6)), ("cópia única (0,6-1,5 d0)", (.6, 1.5)), ("2-3 cópias (1,5-3,5 d0)", (1.5, 3.5)), ("repetitivo (3,5-10 d0)", (3.5, 10)), ("muito repetitivo (>10 d0)", (10, 1e18))])
eq_tot = 0
for name, (lo, hi) in cls.items():
    sel = [c for c, L in ln.items() if lo * d0 <= al[c] / L < hi * d0]
    mb = sum(ln[c] for c in sel) / 1e6; reads = sum(al[c] for c in sel); eq = reads / d0 / 1e6; eq_tot += eq
    print(f"  {name}: {len(sel)} contigs, {mb:.1f} Mb na montagem, {100*reads/tot:.1f}% das bases das reads, ≈{eq:.0f} Mb de genoma equivalente")
print(f"genoma equivalente estimado: ≈{eq_tot:.0f} Mb (bases alinhadas {tot/1e9:.2f} Gb / d0; reads totais da amostra {nreads_bases/1e9:.2f} Gb)")
