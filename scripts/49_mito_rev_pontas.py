#!/usr/bin/env python3
"""Pontas de transcritos na v3 a partir de 12_revisao/rna/v3.rna.bam (MAPQ>=20). Por posição (1-based, fita +):
prof; ini/fim = alinhamentos que começam/terminam ali sem corte naquele lado; polyT_E = corte à esquerda >=8 nt com
>=90% T (poli-A de transcrito da fita -); polyA_D = o mesmo à direita com A (fita +); TGG_E/CCA_D = corte começando
com o CCA acrescentado à ponta 3' de tRNA maduro.
Saída: 12_revisao/rna/pontas.tsv (todas as posições) e pontas_resumo.txt.
Uso: python3 -I -B scripts/49_mito_rev_pontas.py
"""
import collections
import re
import subprocess
from pathlib import Path

W = Path.home() / "projetos/asf/seminigra/49_mitocondria"
O = W / "12_revisao/rna"
ST = Path.home() / "bin/anaconda3/envs/busco/bin/samtools"
G = "".join(x.strip() for x in open(O / "v3.fa") if x[0] != ">").upper()
L = len(G)
campos = ("ini", "fim", "polyT_E", "polyA_D", "TGG_E", "CCA_D")
C = {k: collections.Counter() for k in campos}
dif = [0] * (L + 2)
n = 0
p = subprocess.Popen([str(ST), "view", "-F", "0x904", "-q", "20", str(O / "v3.rna.bam")], stdout=subprocess.PIPE, text=True)
for line in p.stdout:
    f = line.split("\t", 11)
    pos, cig, s = int(f[3]), f[5], f[9]
    c = [(int(a), b) for a, b in re.findall(r"(\d+)([MIDS])", cig)]
    if sum(a for a, b in c if b == "M") < 30:
        continue
    n += 1
    fim = pos + sum(a for a, b in c if b in "MD") - 1
    dif[pos] += 1
    dif[fim + 1] -= 1
    e = s[:c[0][0]] if c[0][1] == "S" else ""
    d = s[-c[-1][0]:] if c[-1][1] == "S" else ""
    if not e:
        C["ini"][pos] += 1
    elif len(e) >= 8 and e.count("T") >= 0.9 * len(e):
        C["polyT_E"][pos] += 1
    elif e.endswith("TGG"):
        C["TGG_E"][pos] += 1
    if not d:
        C["fim"][fim] += 1
    elif len(d) >= 8 and d.count("A") >= 0.9 * len(d):
        C["polyA_D"][fim] += 1
    elif d.startswith("CCA"):
        C["CCA_D"][fim] += 1
assert p.wait() == 0
prof, x = [0] * (L + 1), 0
for i in range(1, L + 1):
    x += dif[i]
    prof[i] = x
with open(O / "pontas.tsv", "w") as t:
    t.write("pos\tbase\tprof\t" + "\t".join(campos) + "\n")
    for i in range(1, L + 1):
        t.write(f"{i}\t{G[i - 1]}\t{prof[i]}\t" + "\t".join(str(C[k][i]) for k in campos) + "\n")
out = [f"alinhamentos usados: {n}"]
for k in ("polyT_E", "polyA_D", "TGG_E", "CCA_D"):
    out.append(f"== {k}: 25 posições com mais leituras (pos:leituras/prof)")
    out.append("  ".join(f"{i}:{v}/{prof[i]}" for i, v in C[k].most_common(25)))
JAN = [("nad2 parada / trnC", 1346 - 12, 1346 + 6), ("nad4 parada / trnH (fita -)", 8108 - 8, 8108 + 10),
       ("cytb parada / trnS2", 11540 - 10, 11540 + 8), ("nad1 5' / trnL1 3' (fita -)", 12524, 12546),
       ("trnL1 5' / rrnL 3' (fita -)", 12592, 12614), ("rrnL 5' / trnV 3' (fita -)", 13928, 13948),
       ("trnV 5' / rrnS 3' (fita -)", 13998, 14018), ("rrnS 5' / trnQ 3' (fita -)", 14738, 14792)]
for rot, a, b in JAN:
    out.append(f"== {rot}")
    out.append("pos\tbase\tprof\t" + "\t".join(campos))
    for i in range(a, b + 1):
        out.append(f"{i}\t{G[i - 1]}\t{prof[i]}\t" + "\t".join(str(C[k][i]) for k in campos))
(O / "pontas_resumo.txt").write_text("\n".join(out) + "\n")
print("\n".join(out))
print("49 rev pontas ok")
