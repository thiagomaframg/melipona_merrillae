#!/usr/bin/env python3
"""Passo 1: acha, em cada leitura recrutada, as bordas da região controle (CR) e separa a organela das cópias nucleares
pela diferença nos flancos. Para cada borda, A = últimos 200 pb antes da CR e B = primeiros 200 pb depois dela
(coordenadas do 10_final); o flanco de até 1000 pb do lado de fora de cada borda é comparado com o mitogenoma.
Saída: 11_regiao_controle/bordas.tsv (uma linha por borda ou travessia, sem filtro) e segmentos.fa.
Uso: ~/bin/anaconda3/envs/medaka/bin/python -I -B scripts/49_mito_cr_analise.py entrada.fq [processos]
"""
import sys
from multiprocessing import Pool
from pathlib import Path

import edlib

W = Path.home() / "projetos/asf/seminigra/49_mitocondria"
O = W / "11_regiao_controle"
F = "".join(x.strip() for x in open(W / "10_final/Mmer_mitogenoma_v2.fasta") if x[0] != ">").upper()
CR_INI = 14853  # índice 0 do primeiro nt da CR
assert len(F) == 18322
A, B = F[CR_INI - 200:CR_INI], F[:200]
REF_E = F[CR_INI - 1100:CR_INI]  # flanco esquerdo, com folga
REF_D = F[:1100]
comp = str.maketrans("ACGTN", "TGCAN")


def acha(pad, s, ini=0):
    """todas as ocorrências (início, fim, distância relativa) de pad em s, uma por vez, sem sobreposição"""
    out, pilha = [], [(ini, len(s))]
    while pilha:
        a, b = pilha.pop()
        if b - a < len(pad) * 0.9:
            continue
        r = edlib.align(pad, s[a:b], mode="HW", task="locations", k=int(0.15 * len(pad)))
        if r["editDistance"] < 0:
            continue
        i, j = r["locations"][0]
        out.append((a + i, a + j + 1, r["editDistance"] / len(pad)))
        pilha += [(a, a + i), (a + j + 1, b)]
    return sorted(out)


def flanco(seg, ref):
    if len(seg) < 200:
        return None, len(seg)
    return edlib.align(seg, ref, mode="HW", task="distance")["editDistance"] / len(seg), len(seg)


def trata(reg):
    nome, s, q = reg
    erro = sum(10 ** (-(ord(c) - 33) / 10) for c in q) / len(q)
    linhas, segs = [], []
    for fita, t in (("+", s), ("-", s.translate(comp)[::-1])):
        ha, hb = acha(A, t), acha(B, t)
        usados = set()
        for k, (ai, af, da) in enumerate(ha):
            prox_a = ha[k + 1][0] if k + 1 < len(ha) else len(t) + 1
            par = next((h for h in hb if af <= h[0] < prox_a), None)
            de, ne = flanco(t[max(0, af - 1000):af], REF_E)
            if par:
                usados.add(par)
                bi, bf, db = par
                dd, nd = flanco(t[bi:bi + 1000], REF_D)
                tipo, n, seg = "atravessa", bi - af, t[af:bi]
            else:
                dd, nd = None, 0
                tipo, n, seg = "so_esquerda", len(t) - af, t[af:]
            linhas.append((nome, fita, tipo, n, len(s), erro, de, ne, dd, nd))
            segs.append((f"{nome}|{fita}|{tipo}|{af}", seg))
        for h in hb:
            if h in usados:
                continue
            bi, bf, db = h
            dd, nd = flanco(t[bi:bi + 1000], REF_D)
            linhas.append((nome, fita, "so_direita", bi, len(s), erro, None, 0, dd, nd))
            segs.append((f"{nome}|{fita}|so_direita|{bi}", t[:bi]))
    return linhas, segs


def leituras(p):
    with open(p) as f:
        while True:
            h = f.readline()
            if not h:
                return
            s = f.readline().strip().upper()
            f.readline()
            q = f.readline().strip()
            yield h[1:].split()[0], s, q


if __name__ == "__main__":
    n = int(sys.argv[2]) if len(sys.argv) > 2 else 8
    fmt = lambda x: "NA" if x is None else f"{x:.4f}" if isinstance(x, float) else str(x)
    tot = 0
    with Pool(n) as pool, open(O / "bordas.tsv", "w") as tsv, open(O / "segmentos.fa", "w") as fa:
        tsv.write("leitura\tfita\ttipo\tcr_pb\tleitura_pb\terro_q\tdif_esq\tpb_esq\tdif_dir\tpb_dir\n")
        for linhas, segs in pool.imap(trata, leituras(sys.argv[1]), chunksize=20):
            tot += 1
            for l in linhas:
                tsv.write("\t".join(map(fmt, l)) + "\n")
            for nome, seg in segs:
                fa.write(f">{nome}\n{seg}\n")
    print(f"leituras analisadas: {tot}")
    print("49 cr bordas ok")
