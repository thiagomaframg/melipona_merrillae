#!/usr/bin/env python3
"""Comparação com homólogos (12_revisao/refs/meliponini.gb, capixaba e v3):
 1) rRNAs: alinha (mafft) cada rRNA anotado com 150 pb de flanco e converte as pontas anotadas em cada espécie para
    coordenadas da v3;
 2) tRNAs: pares formados em cada haste de trnE e trnL1 (posições 1-based a partir do 5', fixas pela v3).
Saída: 12_revisao/homologos.txt
Uso: ~/bin/anaconda3/envs/paqman/bin/python -I -B scripts/49_mito_rev_homologos.py
"""
import io
import re
import subprocess
from pathlib import Path

from Bio import SeqIO

W = Path.home() / "projetos/asf/seminigra/49_mitocondria"
O = W / "12_revisao"
F = 150
regs = [r for r in SeqIO.parse(O / "refs/meliponini.gb", "genbank") if r.seq.defined]
regs.append(SeqIO.read(Path.home() / "projetos/asf/capixaba/montagem/mitogenoma_organela_CQ947/final/"
                       "Mcapixaba_CQ947_mitogenoma_v1.gb", "genbank"))
mm = SeqIO.read(W / "10_final/Mmer_mitogenoma_v3.gb", "genbank")
regs.append(mm)
rel = []


def diz(*a):
    rel.append(" ".join(map(str, a)))
    print(*a)


def rotulo(r):
    return f"{r.annotations['organism'].replace(' ', '_')[:26]}|{r.id[:11]}"


for g, chaves in (("rrnL", ("16S", "large", "rrn16", "rrnL")), ("rrnS", ("12S", "small", "rrn12", "rrnS"))):
    info, fa = {}, []
    for r in regs:
        fs = [f for f in r.features if f.type == "rRNA" and any(
            k in " ".join(f.qualifiers.get("product", []) + f.qualifiers.get("gene", [])) for k in chaves)]
        if not fs:
            continue
        a, b, st = int(fs[0].location.start), int(fs[0].location.end), fs[0].location.strand
        L = len(r)
        s = "".join(str(r.seq[i % L]) for i in range(a - F, b + F)).upper()
        if st == -1:
            s = s.translate(str.maketrans("ACGT", "TGCA"))[::-1]
        n = rotulo(r)
        info[n] = (F, F + b - a - 1, b - a)  # índices (0-based) das pontas 5' e 3' anotadas em s
        fa.append(f">{n}\n{s}\n")
    r = subprocess.run(["mafft", "--localpair", "--maxiterate", "100", "--quiet", "--preservecase", "-"],
                       input="".join(fa), capture_output=True, text=True, check=True)
    al = {x.id if "|" in x.id else x.description: str(x.seq) for x in SeqIO.parse(io.StringIO(r.stdout), "fasta")}
    (O / f"{g}.mafft.fa").write_text(r.stdout)
    eu = rotulo(mm)
    col = lambda s, i: [c for c, x in enumerate(s) if x != "-"][i]
    meus = [c for c, x in enumerate(al[eu]) if x != "-"]
    gi = [f for f in mm.features if f.type == "rRNA" and f.qualifiers["gene"][0] == g][0]
    p5 = int(gi.location.end)  # coordenada v3 (fita -) da ponta 5' anotada

    def coord(c):
        """coordenada v3 da coluna c (fita -: cresce para o 5')"""
        k = sum(x != "-" for x in al[eu][:c])
        return p5 - (k - F)

    diz(f"== {g}: v3 {int(gi.location.start) + 1}..{p5}; pontas anotadas nos homólogos, em coordenadas da v3")
    diz("especie\tcomprimento\tponta5'\tponta3'")
    for n, (i, j, ln) in info.items():
        diz(f"{n}\t{ln}\t{coord(col(al[n], i))}\t{coord(col(al[n], j))}")

# hastes (posições 1-based no sentido do gene)
PAR = {"AT", "TA", "GC", "CG", "GT", "TG"}
HASTES = {
    "trnL1": [("aceptor", 1, 68, 7), ("D", 10, 21, 4), ("anticodon", 23, 39, 5), ("T", 45, 61, 5)],
}


def seqs(p):
    n, S = None, {}
    for l in open(p):
        if l[0] == ">":
            n = l[1:].strip()
            S[n] = ""
        else:
            S[n] += l.strip()
    return {k: v[25:] for k, v in S.items()}


diz("== trnL1 (69 nt): pares/total por haste; anticodon (31-33) e comprimento anotado")
diz("especie\tanot_nt\t" + "\t".join(h[0] for h in HASTES["trnL1"]) + "\tanticodon\tsequencia_1-69")
for n, t in seqs(O / "trna/trnL1.fa").items():
    v = [f"{sum(t[i - 1 + k] + t[j - 1 - k] in PAR for k in range(m))}/{m}" for _, i, j, m in HASTES["trnL1"]]
    diz(n.split("|")[0][:26] + f"\t{int(n.split('|')[2].split('-')[1]) - int(n.split('|')[2].split('-')[0]) + 1}\t"
        + "\t".join(v) + f"\t{t[29:32]}\t{t[:69]}")
# trnE: estrutura do alinhamento ao modelo (Infernal, trna/trnE.modelo_E.cmsearch), primeiro alinhamento de cada espécie
def alinhamentos(p):
    L = open(p).read().split("\n")
    out, nome, feito, i = {}, None, True, 0
    while i < len(L):
        l = L[i]
        if l.startswith(">"):
            nome, feito = l[1:].strip(), False
        elif l.startswith(" Query =") and not feito:
            feito, est, alvo, j = True, "", "", i + 1
            while j < len(L) and not L[j].startswith((" Query =", ">", "CM:", "//", "#")):
                if re.match(r"\s+\d+ \S", L[j]) and re.match(r"\s+\d+ \S", L[j + 2]):
                    q = re.match(r"(\s+\d+ )(.*?)\s+\d+\s*$", L[j])
                    c, w = len(q[1]), len(q[2])
                    est += L[j - 1][c:c + w]
                    alvo += L[j + 2][c:c + w]
                    j += 3
                else:
                    j += 1
            out[nome] = (l, est, alvo)
        i += 1
    return out


diz("== trnE: hastes segundo o modelo de covariância (pares W-C ou G-U / pares do modelo presentes)")
diz("especie\thastes_5'>3' (aceptor, D, anticodon, T)\talinhamento_completo")
for n, (q, est, alvo) in alinhamentos(O / "trna/trnE.modelo_E.cmsearch").items():
    pilha, pares = [], []
    for k, x in enumerate(est):
        if x in "(<":
            pilha.append(k)
        elif x in ")>":
            i = pilha.pop()
            pares.append((i, k, x))
    ac = [(i, j) for i, j, x in pares if x == ")"]
    grupos = []
    for i, j in sorted((i, j) for i, j, x in pares if x == ">"):
        if grupos and i - grupos[-1][-1][0] <= 4:
            grupos[-1].append((i, j))
        else:
            grupos.append([(i, j)])
    t = alvo.upper().replace("U", "T")
    v = [f"{sum(t[i] + t[j] in PAR for i, j in g)}/{len(g)}" for g in [ac] + grupos]
    diz(n.split("|")[0][:26] + "\t" + " ".join(v) + "\t" + ("sim" if "Query = 1 - 66" in q and "*[" not in alvo else "não"))

(O / "homologos.txt").write_text("\n".join(rel) + "\n")
print("49 rev homologos ok")
