#!/usr/bin/env python3
"""Pareamento do braço aceptor de trnL1 para cada ponta 3' possível, na v3 e nos homólogos (12_revisao/trna/trnL1.fa:
25 pb de flanco, 5' anotado na posição 26). pares = W-C ou G-U entre as posições 1-7 e as 7 antes do discriminador.
Uso: python3 -I -B scripts/49_mito_rev_haste.py
"""
from pathlib import Path

P = {"AT", "TA", "GC", "CG", "GT", "TG"}
n, S = None, {}
for l in open(Path.home() / "projetos/asf/seminigra/49_mitocondria/12_revisao/trna/trnL1.fa"):
    if l[0] == ">":
        n = l[1:].strip()
        S[n] = ""
    else:
        S[n] += l.strip()
print("especie\tanot_nt\t" + "\t".join(f"L={x}" for x in range(60, 73)))
for n, s in S.items():
    t = s[25:]
    v = [sum(t[i] + t[L - 2 - i] in P for i in range(7)) if L <= len(t) else "-" for L in range(60, 73)]
    print(n.split("|")[0][:26] + "\t" + str(len(s) - 50) + "\t" + "\t".join(map(str, v)))
m = next(s for n, s in S.items() if "merrillae" in n)[25:]
print("merrillae 5'->3' (72 nt):", m[:72])
