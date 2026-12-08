#!/usr/bin/env python3
"""Lê SAM (minimap2 contra a parte única do mitogenoma, registros de cada leitura consecutivos) e grava em FASTQ as
leituras com um alinhamento >=300 pb a menos de 800 pb de uma das bordas da região controle; alinhamentos em TSV.
Uso: ... | python3 -I -B 49_mito_cr_filtra.py tamanho_ref saida.fq alinhamentos.tsv
"""
import re
import sys

L = int(sys.argv[1])
comp = str.maketrans("ACGTN", "TGCAN")
n = ok = 0
with open(sys.argv[2], "w") as fq, open(sys.argv[3], "w") as tsv:
    tsv.write("leitura\tfita\tq_ini\tq_fim\tq_tam\tt_ini\tt_fim\tde\n")

    def solta(nome, regs):
        global n, ok
        n += 1
        alns, prim, borda = [], None, False
        for f in regs:
            flag, pos = int(f[1]), int(f[3]) - 1
            c = [(int(a), o) for a, o in re.findall(r"(\d+)([MIDSH=X])", f[5])]
            ref = sum(a for a, o in c if o in "MD=X")
            q = sum(a for a, o in c if o in "MI=X")
            total = sum(a for a, o in c if o in "MIS=XH")
            e = c[0][0] if c[0][1] in "SH" else 0
            d = c[-1][0] if c[-1][1] in "SH" else 0
            rev = bool(flag & 16)
            qi = d if rev else e
            de = next((x[5:] for x in f[11:] if x.startswith("de:f:")), "NA")
            alns.append((nome, "-" if rev else "+", qi, qi + q, total, pos, pos + ref, de))
            if q >= 300 and (pos <= 800 or pos + ref >= L - 800):
                borda = True
            if not flag & 0x800:
                prim = (f[9], f[10], rev)
        if borda and prim and prim[0] != "*":
            s, qual, rev = prim
            if rev:
                s, qual = s.translate(comp)[::-1], qual[::-1]
            fq.write(f"@{nome}\n{s}\n+\n{qual}\n")
            for a in alns:
                tsv.write("\t".join(map(str, a)) + "\n")
            ok += 1

    atual, regs = None, []
    for line in sys.stdin:
        f = line.rstrip("\n").split("\t")
        if f[0] != atual:
            if regs:
                solta(atual, regs)
            atual, regs = f[0], []
        regs.append(f)
    if regs:
        solta(atual, regs)
print(f"leituras com alinhamento: {n}; junto às bordas da região controle: {ok}", file=sys.stderr)
