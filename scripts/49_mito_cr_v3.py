#!/usr/bin/env python3
"""Passo 2: estrutura da região controle (CR) nas leituras da organela que a atravessam, e CR representativa para a v3.
Leitura aceita: atravessa a CR e tem os dois flancos (>=500 pb comparados) a <=4,5% do mitogenoma. Partes da CR:
  A  poli-T + bloco de unidades de ~52 pb (até 40 pb depois do último TATCTATA dos primeiros 60%)
  B  arranjos (TA)n interrompidos por G (até o primeiro par de blocos TGTATATG(TA)5)
  C  blocos TGTATATG(TA)5 e cauda conservada
  cauda  a partir do último TGTATGTATGTATATATG...
CR representativa = leitura real (Q esperado >=25, A e cauda iguais às mais frequentes, comprimento a até 150 pb da
mediana) mais próxima das demais; o poli-T é trocado pelo comprimento mais frequente.
Saída: 11_regiao_controle/{travessias.tsv, cr_travessias.fa, cr_v3.fa, estrutura.txt}
Uso: ~/bin/anaconda3/envs/medaka/bin/python -I -B scripts/49_mito_cr_v3.py
"""
import collections
import re
from pathlib import Path

import edlib

W = Path.home() / "projetos/asf/seminigra/49_mitocondria"
O = W / "11_regiao_controle"
F = "".join(x.strip() for x in open(W / "10_final/Mmer_mitogenoma_v2.fasta") if x[0] != ">").upper()
v2 = F[14853:]
M2 = ("TGTATATG" + "TA" * 5) * 2 + "TG"
FIM = "TGTATGTATGTATATATGTATGTATGTATATATG"
rel = []


def diz(*a):
    rel.append(" ".join(map(str, a)))
    print(*a, flush=True)


def num(x):
    return None if x == "NA" else float(x)


def dist(a, b):
    return edlib.align(a, b, mode="NW")["editDistance"] / max(len(a), len(b), 1)


def resumo(v):
    v = sorted(v)
    n = len(v)
    return f"min {v[0]}; 5% {v[n // 20]}; mediana {v[n // 2]}; 95% {v[n * 19 // 20]}; max {v[-1]}"


linhas = [x.rstrip("\n").split("\t") for x in open(O / "bordas.tsv")][1:]


def organela(x, c, n):
    return num(x[c]) is not None and num(x[c]) <= 0.045 and int(x[n]) >= 500


t = {(x[0], x[1]): x for x in linhas if x[2] == "atravessa" and organela(x, 6, 7) and organela(x, 8, 9)}
seg, nome = {}, None
for line in open(O / "segmentos.fa"):
    if line[0] == ">":
        p = line[1:].strip().split("|")
        nome = (p[0], p[1]) if p[2] == "atravessa" else None
    elif nome in t:
        seg[nome] = line.strip()
assert len(seg) == len(t)


def partes(s):
    u = [m.start() for m in re.finditer("TATCTATA", s) if m.start() < len(s) * 0.6]
    a = u[-1] + 40 if u else 0
    r = edlib.align(M2, s[a:], mode="HW", task="locations", k=5)
    c = a + min(x for x, _ in r["locations"]) if r["editDistance"] >= 0 else None
    r = edlib.align(FIM, s, mode="HW", task="locations", k=3)
    z = r["locations"][-1][0] if r["editDistance"] >= 0 else None
    return len(u), a, c, z


P = {k: partes(s) for k, s in seg.items()}
ks = sorted(k for k in seg if P[k][2] is not None and P[k][3] is not None)
hq = [k for k in ks if float(t[k][5]) <= 10 ** -2.5]
diz(f"travessias da organela: {len(t)} (fitas {dict(collections.Counter(k[1] for k in t))}); com todos os marcos: {len(ks)}; "
    f"com erro esperado pela qualidade <=Q25: {len(hq)}")
diz("CR (pb):", resumo([len(seg[k]) for k in ks]), "| v2:", len(v2))
diz("unidades em A (contagem de TATCTATA):", sorted(collections.Counter(P[k][0] for k in ks).items()), "| v2:", partes(v2)[0])
for rot, fn in (("A", lambda k: P[k][1]), ("B", lambda k: P[k][2] - P[k][1]), ("C", lambda k: len(seg[k]) - P[k][2])):
    diz(f"parte {rot} (pb):", resumo([fn(k) for k in ks]))
diz("blocos TGTATATG(TA)n na parte C:", sorted(collections.Counter(
    len(re.findall("TGTATATGTATATATATA", seg[k][P[k][2]:])) for k in ks).items()))
polit = collections.Counter(len(seg[k]) - len(seg[k].lstrip("T")) for k in ks)
npt = polit.most_common(1)[0][0]
diz("poli-T inicial (comprimento: leituras):", sorted(polit.items()))
Ac = collections.Counter(seg[k][:P[k][1]].lstrip("T") for k in ks)
Tc = collections.Counter(seg[k][P[k][3]:] for k in ks)
A, nA = Ac.most_common(1)[0]
cauda, nT = Tc.most_common(1)[0]
for rot, s, n, fn in (("A sem poli-T", A, nA, lambda k: seg[k][:P[k][1]].lstrip("T")),
                      ("cauda", cauda, nT, lambda k: seg[k][P[k][3]:])):
    for nomeg, g in (("todas", ks), ("Q>=25", hq)):
        d = [edlib.align(s, fn(k))["editDistance"] for k in g]
        diz(f"{rot} mais frequente ({len(s)} pb), {nomeg}: idêntica em {sum(x == 0 for x in d)}/{len(g)}; "
            f"a <=2 diferenças em {sum(x <= 2 for x in d)}")
maior_ta = lambda s: max((len(m.group()) // 2 for m in re.finditer("(?:TA)+", s)), default=0)
diz("maior (TA)n puro por leitura, em unidades:", resumo([maior_ta(seg[k]) for k in ks]), "| v2:", maior_ta(v2))
partefn = {"B": lambda k: seg[k][P[k][1]:P[k][2]], "CR inteira": lambda k: seg[k]}
D = {}
for rot, fn in partefn.items():
    sq = [fn(k) for k in hq]
    n = len(sq)
    M = [[1.0] * n for _ in range(n)]
    for i in range(n):
        for j in range(i + 1, n):
            M[i][j] = M[j][i] = dist(sq[i], sq[j])
    nn = sorted(min(M[i][j] for j in range(n) if j != i) for i in range(n))
    diz(f"{rot}, Q>=25: diferença à leitura mais parecida: min {nn[0]:.4f}; mediana {nn[n // 2]:.4f}; "
        f"leituras com outra idêntica: {sum(x == 0 for x in nn)}")
    D[rot] = M

med = sorted(len(seg[k]) for k in ks)[len(ks) // 2]
M = D["CR inteira"]
cand = [i for i, k in enumerate(hq) if seg[k][:P[k][1]].lstrip("T") == A and seg[k][P[k][3]:] == cauda
        and abs(len(seg[k]) - med) <= 150]
assert cand
centro = lambda i: sorted(M[i][j] for j in range(len(hq)) if j != i)
rep = min(cand, key=lambda i: sum(centro(i)))
k = hq[rep]
cr = "T" * npt + seg[k].lstrip("T")
diz(f"representante: leitura {k[0]} (fita {k[1]}), CR {len(seg[k])} pb, erro esperado {float(t[k][5]):.4f}; "
    f"entre {len(cand)} candidatas; poli-T {len(seg[k]) - len(seg[k].lstrip('T'))} -> {npt}")
for rot, s in (("CR da v2", v2), ("CR da v3", cr)):
    d = sorted(dist(s, seg[q]) for q in hq if q != k)
    diz(f"{rot} ({len(s)} pb) contra as leituras Q>=25 (sem a representante): min {d[0]:.4f}; mediana {d[len(d) // 2]:.4f}")
(O / "cr_v3.fa").write_text(f">CR_v3 representativa; leitura {k[0]} com poli-T de {npt}\n{cr}\n")
(O / "cr_travessias.fa").write_text("".join(f">{q[0]}|{q[1]} len={len(seg[q])}\n{seg[q]}\n" for q in sorted(t)))
with open(O / "travessias.tsv", "w") as f:
    f.write("leitura\tfita\tcr_pb\terro_q\tdif_esq\tdif_dir\tunidades_A\tA_pb\tB_pb\tC_pb\n")
    for q in sorted(t):
        x, p = t[q], P[q]
        abc = (p[1], p[2] - p[1], len(seg[q]) - p[2]) if p[2] is not None else (p[1], "NA", "NA")
        f.write("\t".join(map(str, (q[0], q[1], len(seg[q]), x[5], x[6], x[8], p[0], *abc))) + "\n")
# leituras com um só flanco: quanto avançam na CR, e quantas vão além do 95º percentil das travessias
lim = sorted(len(s) for s in seg.values())[len(seg) * 19 // 20]
for tipo, c, n in (("so_esquerda", 6, 7), ("so_direita", 8, 9)):
    v = [int(x[3]) for x in linhas if x[2] == tipo and organela(x, c, n)]
    diz(f"{tipo}: {len(v)} leituras com flanco da organela; {sum(x > lim for x in v)} seguem >{lim} pb sem o outro flanco")
(O / "estrutura.txt").write_text("\n".join(rel) + "\n")
print("49 cr v3 ok")
