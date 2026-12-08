#!/usr/bin/env python3
"""Acrescenta SignalP-Euk e Phobius à tabela funcional (colunas novas) e ao GFF3 funcional."""
import re, glob
from collections import defaultdict
BASE = "../funcional/interproscan6_signalp_phobius/"
SP = glob.glob(BASE + "out_signalp_euk/*.tsv")[0]
PH = glob.glob(BASE + "out_phobius/*.tsv")[0]
sp = {}
for l in open(SP):
    f = l.rstrip("\n").split("\t")
    sp[f[0]] = (f[4].replace("SignalP-", ""), f[6] + "-" + f[7], f[8])   # tipo, posição, prob.
tm = defaultdict(list); phsp = {}
for l in open(PH):
    f = l.rstrip("\n").split("\t")
    if f[4] == "TRANSMEMBRANE":
        tm[f[0]].append(f[6] + "-" + f[7])
    elif f[4] == "SIGNAL_PEPTIDE":
        phsp[f[0]] = f[6] + "-" + f[7]
rows = [l.rstrip("\n").split("\t") for l in open("tabela_funcional_Mmer.sem_sp_phobius.tsv")]
with open("tabela_funcional_Mmer.tsv", "w") as o:
    o.write("\t".join(rows[0] + ["SignalP_tipo", "SignalP_posicao", "SignalP_prob", "Phobius_SP", "Phobius_n_TM", "Phobius_TM"]) + "\n")
    nsp = nph = ntm = 0
    for r in rows[1:]:
        p = r[1]; s = sp.get(p, ("-", "-", "-")); t = tm.get(p, [])
        nsp += p in sp; nph += p in phsp; ntm += bool(t)
        o.write("\t".join(r + [s[0], s[1], s[2], phsp.get(p, "-"), str(len(t)), ",".join(t) or "-"]) + "\n")
print("SignalP:", nsp, "| Phobius SP:", nph, "| Phobius com TM:", ntm, "| genes:", len(rows) - 1)

# --- GFF3 funcional: atributos no gene (a partir da cópia sem SP/Phobius) ---
attr = {}
for r in rows[1:]:
    p = r[1]; a = []
    if p in sp: a.append("SignalP=%s:%s" % (sp[p][0], sp[p][1]))
    if p in phsp: a.append("Phobius_SP=%s" % phsp[p])
    if tm.get(p): a.append("Phobius_nTM=%d;Phobius_TM=%s" % (len(tm[p]), ",".join(tm[p])))
    if a: attr[r[0]] = ";".join(a)
n = 0
with open("Mmer_egapx_filtrado_funcional.gff3", "w") as o:
    for l in open("Mmer_egapx_filtrado_funcional.sem_sp_phobius.gff3"):
        if l[0] != "#":
            f = l.rstrip("\n").split("\t")
            if len(f) > 8 and f[2] == "gene":
                g = re.search(r"ID=gene-([^;]+)", f[8]).group(1)
                if g in attr: f[8] += ";" + attr[g]; l = "\t".join(f) + "\n"; n += 1
        o.write(l)
print("genes com atributos SP/TM no GFF3:", n)
