#!/usr/bin/env python3
"""Sequências cortadas (>=3 nt, MAPQ>=20) das leituras de RNA-seq que terminam em cada junção da v3, para ver caudas
poli-A curtas e outros cortes. E = corte à esquerda (posição = início do alinhamento); D = à direita (posição = fim).
Saída: 12_revisao/rna/cortes_juncoes.txt
Uso: python3 -I -B scripts/49_mito_rev_cortes.py
"""
import collections
import re
import subprocess
from pathlib import Path

O = Path.home() / "projetos/asf/seminigra/49_mitocondria/12_revisao/rna"
ST = Path.home() / "bin/anaconda3/envs/busco/bin/samtools"
G = "".join(x.strip() for x in open(O / "v3.fa") if x[0] != ">").upper()
J = [("nad2", 1340, 1348, "D"), ("nad4", 8104, 8112, "E"), ("cytb", 11536, 11546, "D"), ("trnL1 3'", 12525, 12545, "E"),
     ("nad1 5'", 12525, 12545, "D"), ("rrnL 3'", 12598, 12604, "E"), ("rrnS 3'", 14000, 14010, "E"),
     ("rrnL 5'", 13930, 13942, "D"), ("rrnS 5'", 14745, 14795, "D")]
out = []
for rot, a, b, lado in J:
    r = subprocess.run([str(ST), "view", "-F", "0x904", "-q", "20", str(O / "v3.rna.bam"), f"Mmer_mt:{a}-{b}"],
                       capture_output=True, text=True, check=True).stdout
    v = collections.defaultdict(collections.Counter)
    poli = collections.Counter()
    for line in r.splitlines():
        f = line.split("\t", 11)
        pos, s = int(f[3]), f[9]
        c = [(int(x), y) for x, y in re.findall(r"(\d+)([MIDS])", f[5])]
        if sum(x for x, y in c if y == "M") < 30:
            continue
        p = pos if lado == "E" else pos + sum(x for x, y in c if y in "MD") - 1
        n, op = c[0] if lado == "E" else c[-1]
        if op == "S" and a <= p <= b and n >= 3:
            q = s[:n] if lado == "E" else s[-n:]
            v[p][q[-14:] if lado == "E" else q[:14]] += 1
            base = "T" if lado == "E" else "A"
            if q.count(base) >= 0.9 * n:
                poli[(p, "3-7" if n < 8 else ">=8")] += 1
    out.append(f"===== {rot} (corte à {'esquerda' if lado == 'E' else 'direita'}) referência {a}..{b}: {G[a - 1:b]}")
    for p in sorted(v):
        out.append(f"  {p}: {sum(v[p].values())} cortes; poli-{'T' if lado == 'E' else 'A'} 3-7 nt: {poli[(p, '3-7')]}, "
                   f">=8 nt: {poli[(p, '>=8')]}; mais comuns: {v[p].most_common(5)}")
(O / "cortes_juncoes.txt").write_text("\n".join(out) + "\n")
print("\n".join(out))
print("49 rev cortes ok")
