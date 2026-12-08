#!/usr/bin/env python3
"""Revisão de trnL1 e trnE: extrai os dois tRNAs (+-25 pb, na fita do gene) da v3, de capixaba e dos Meliponini públicos
(12_revisao/refs/meliponini.gb) e alinha cada um ao modelo de covariância do MiTFi (Infernal 1.0.2).
Saída: 12_revisao/trna/{trnE,trnL1}.fa e os alinhamentos *.cmsearch.
Uso: ~/bin/anaconda3/envs/paqman/bin/python -I -B scripts/49_mito_rev_trna.py
"""
import subprocess
from pathlib import Path

from Bio import SeqIO

W = Path.home() / "projetos/asf/seminigra/49_mitocondria"
O = W / "12_revisao/trna"
O.mkdir(parents=True, exist_ok=True)
M = Path.home() / "bin/MitoFinder/mitfi"
regs = list(SeqIO.parse(W / "12_revisao/refs/meliponini.gb", "genbank"))
regs += [SeqIO.read(Path.home() / "projetos/asf/capixaba/montagem/mitogenoma_organela_CQ947/final/"
                    "Mcapixaba_CQ947_mitogenoma_v1.gb", "genbank"),
         SeqIO.read(W / "10_final/Mmer_mitogenoma_v3.gb", "genbank")]
saida = {"trnE": [], "trnL1": []}
for r in regs:
    if not r.seq.defined:
        print("sem sequência no registro, ignorado:", r.id)
        continue
    fs = [f for f in r.features if f.type == "tRNA"]
    rrnl = [f for f in r.features if f.type == "rRNA" and any(
        x in f.qualifiers.get("product", [""])[0] for x in ("16S", "large"))]
    prod = lambda f: f.qualifiers.get("product", [""])[0]
    for g in saida:
        c = [f for f in fs if ("Glu" if g == "trnE" else "Leu") in prod(f)]
        if g == "trnL1":  # a Leu mais perto do rrnL
            if not rrnl:
                continue
            c = sorted(c, key=lambda f: min(abs(int(f.location.start) - int(rrnl[0].location.end)),
                                            abs(int(rrnl[0].location.start) - int(f.location.end))))[:1]
        for f in c[:1]:
            a, b, st = int(f.location.start), int(f.location.end), f.location.strand
            s = r.seq[max(0, a - 25):b + 25]
            if st == -1:
                s = s.reverse_complement()
            nome = f"{r.annotations.get('organism', r.id).replace(' ', '_')}|{r.id}|{a + 1}-{b}|{'+' if st == 1 else '-'}"
            saida[g].append((nome, str(s).upper()))
for g, v in saida.items():
    fa = O / f"{g}.fa"
    fa.write_text("".join(f">{n}\n{s}\n" for n, s in v))
    for m in (["E"] if g == "trnE" else ["L1", "L2"]):
        res = subprocess.run([str(M / "infernal-1.0.2/src/cmsearch"), "--toponly", "-E", "1000", str(M / f"models/Metazoa_{m}.cm"),
                              str(fa)], capture_output=True, text=True, check=True)
        (O / f"{g}.modelo_{m}.cmsearch").write_text(res.stdout)
    print(g, len(v), "sequências")
print("49 rev trna ok")
