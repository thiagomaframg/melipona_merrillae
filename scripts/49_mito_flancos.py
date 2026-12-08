#!/usr/bin/env python3
"""Consenso independente dos dois trechos únicos que flanqueiam a repetição em tandem da região controle e emenda na v1.
Para cada flanco, acha em cada leitura ONT da organela uma âncora única (gene vizinho), corta o trecho que vai da
âncora até 700 pb para dentro da direção da repetição e faz consenso POA (abPOA). Depois substitui, na v1, o trecho
entre duas âncoras exatas de cada flanco pelo trecho do consenso (a repetição não é alterada) e confere o resultado.
Saída: 08_polimento/Mmer_mitogenoma_v1_flancos.fa
Uso: bash scripts/49_com_guard.sh scripts/49_mito_flancos.sh
"""
import collections
import re
from pathlib import Path

import edlib
import pyabpoa

P = Path.home() / "projetos/asf/seminigra/49_mitocondria"
O = P / "08_polimento/flancos"
O.mkdir(exist_ok=True)
EXT = 700
comp = str.maketrans("ACGTN", "TGCAN")
rc = lambda s: s.translate(comp)[::-1]


def fasta(p):
    n, s = None, []
    for line in open(p):
        if line[0] == ">":
            if n:
                yield n, "".join(s).upper()
            n, s = line[1:].split()[0], []
        else:
            s.append(line.strip())
    yield n, "".join(s).upper()


v2 = next(fasta(P / "06_mitogenoma/Mmer_mitogenoma_v1.fa"))[1]  # sequência de partida (v1)
consensos = {}
reads = list(fasta(P / "05_organela/organela_reads.fa"))
# (nome, âncora em coordenadas da v2, direção em que a repetição fica na fita direta)
FLANCOS = {"depois_da_repeticao": (213, 332, "antes"), "antes_da_repeticao": (14401, 14520, "depois")}
for nome, (a, b, lado) in FLANCOS.items():
    anc = v2[a - 1:b]
    segs, fitas = [], collections.Counter()
    for rn, s in reads:
        melhor = None
        for fita, t in (("+", s), ("-", rc(s))):
            r = edlib.align(anc, t, mode="HW", task="locations", k=int(0.15 * len(anc)))
            if r["editDistance"] >= 0 and (melhor is None or r["editDistance"] < melhor[0]):
                melhor = (r["editDistance"], fita, t, r["locations"][0])
        if not melhor:
            continue
        _, fita, t, (i, j) = melhor
        x, y = (i - EXT, j + 1) if lado == "antes" else (i, j + 1 + EXT)
        if x >= 0 and y <= len(t):
            segs.append(t[x:y])
            fitas[fita] += 1
    segs.sort(key=len)
    # até 200 leituras, as de comprimento mais próximo da mediana
    med = len(segs[len(segs) // 2])
    usar = sorted(segs, key=lambda s: abs(len(s) - med))[:200]
    cons = pyabpoa.msa_aligner(aln_mode="g").msa(usar, out_cons=True, out_msa=False).cons_seq[0]
    consensos[nome] = cons
    (O / f"{nome}.consenso.fa").write_text(f">{nome}\n{cons}\n")
    (O / f"{nome}.segmentos.fa").write_text("".join(f">s{k}\n{s}\n" for k, s in enumerate(segs)))
    # alinhamento do consenso contra a v2 circular; a ponta do lado da repetição fica livre na v2
    ref = v2[-2500:] + v2 if lado == "antes" else v2
    desl = -2500 if lado == "antes" else 0
    r = edlib.align(cons, ref, mode="HW", task="path")
    i0 = r["locations"][0][0]
    print(f"== {nome}: {len(segs)} leituras ({dict(fitas)}), consenso {len(cons)} pb de {len(usar)}; "
          f"distância à v2 {r['editDistance']}")
    q, p, difs = 0, i0, []
    for n, op in re.findall(r"(\d+)([=XID])", r["cigar"]):
        n = int(n)
        pv = (p + desl - 1) % len(v2) + 1 if p + desl <= 0 else p + desl + 1
        if op == "=":
            q += n
            p += n
        elif op == "X":
            difs.append((pv, "sub", v2[pv - 1:pv - 1 + n], cons[q:q + n], q))
            q += n
            p += n
        elif op == "I":  # base presente no consenso e ausente na v2
            difs.append((pv, "falta_na_v2", "-", cons[q:q + n], q))
            q += n
        else:  # base da v2 ausente no consenso
            difs.append((pv, "sobra_na_v2", ref[p:p + n], "-", q))
            p += n
    ini = (i0 + desl) % len(v2) + 1
    fim = (r["locations"][0][1] + desl) % len(v2) + 1
    print(f"consenso corresponde à v2 {ini}..{fim}")
    with open(O / f"{nome}.difs.tsv", "w") as f:
        f.write("pos_v2\ttipo\tv2\tconsenso\tpos_consenso\n")
        for d in difs:
            f.write("\t".join(map(str, d)) + "\n")
            print("  ", *d)
# emenda: (flanco, âncora esquerda, âncora direita, início da janela de busca na v1)
EMENDAS = [("antes_da_repeticao", "TAATTTATAATTTAACTATAATT", "AATGTTTATATACATATATAAATATC", 14500),
           ("depois_da_repeticao", "ATAAATGTATATATATATAATA", "GCAATTAATAAATATTCATAATAA", 18050)]
novo = v2
for nome, e, d, janela in reversed(EMENDAS):  # do fim para o começo, para não deslocar a outra emenda
    c = consensos[nome]
    i, j = novo.index(e, janela), None
    j = novo.index(d, i)
    ci = c.index(e)
    cj = c.index(d, ci)
    print(f"emenda {nome}: v1 {i + 1}..{j} ({j - i} pb) -> consenso {ci + 1}..{cj} ({cj - ci} pb)")
    print("   antes :", novo[i:j])
    print("   depois:", c[ci:cj])
    novo = novo[:i] + c[ci:cj] + novo[j:]
(P / "08_polimento/Mmer_mitogenoma_v1_flancos.fa").write_text(
    ">Mmer_mt_v1_flancos v1 com os trechos unicos junto a repeticao substituidos pelo consenso ONT (abPOA)\n" + novo + "\n")
print(f"v1 {len(v2)} pb -> {len(novo)} pb")
# conferência: cada consenso contra a sequência emendada, só na parte única (fora da repetição)
ini_rep = novo.index(EMENDAS[0][2], 14500) + 1
fim_rep = novo.index(EMENDAS[1][1], 18050) + 19
circ = novo[-2500:] + novo
for nome, parte in (("antes_da_repeticao", novo[14400:ini_rep - 1]), ("depois_da_repeticao", novo[fim_rep:] + novo[:332])):
    r = edlib.align(parte, consensos[nome], mode="HW", task="distance")
    print(f"conferência {nome}: parte única de {len(parte)} pb, distância ao consenso {r['editDistance']}")
print(f"repetição na nova sequência (aprox.): {ini_rep}-{fim_rep}")
print("49 flancos ok")
