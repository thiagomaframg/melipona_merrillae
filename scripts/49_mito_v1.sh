#!/bin/bash
# v1 do mitogenoma de verificação a partir de 06_mitogenoma/Mmer_mitogenoma_verificacao.fa (saída do racon), com três
# correções pontuais: (1) retira 6 pb em 8853-8858 (nad4), ausentes em 99% das leituras ONT; (2) e (3) acrescenta um A
# em dois homopolímeros que quebravam a fase de nad4 (13->14 A) e de nad1 (12->13 A), conforme RNA-seq (maioria).
# Depois mapeia as leituras da organela e lista posições com maioria diferente fora da repetição em tandem.
# Uso: bash scripts/49_com_guard.sh scripts/49_mito_v1.sh
set -euo pipefail
P=~/projetos/asf/seminigra; W=$P/49_mitocondria; O=$W/06_mitogenoma
MM=/opt/apps/minimap2/minimap2; ST=~/bin/anaconda3/envs/busco/bin/samtools
READS=$W/05_organela/organela_reads.fa
T=${T:-6}
cd $O
python3 -I -B - <<'PY'
import re
s = "".join(l.strip() for l in open("Mmer_mitogenoma_verificacao.fa") if l[0] != ">")
assert len(s) == 18241
print("removidos (8853-8858):", s[8852:8858])
t = s[:8852] + s[8858:]
# homopolímeros: localizados pelo flanco, não por coordenada
for esq, n, dir_ in (("ATTTAATCAATTAAAATT", 13, "TTATAATTAAATATATTA"), (None, 12, None)):
    if esq:
        alvo = esq + "A" * n + dir_
        assert t.count(alvo) == 1, "homopolimero nad4"
        t = t.replace(alvo, esq + "A" * (n + 1) + dir_)
    else:
        m = [m for m in re.finditer("(?<!A)A{12}(?!A)", t) if 11800 < m.start() < 11920]
        assert len(m) == 1, "homopolimero nad1"
        t = t[:m[0].start()] + "A" + t[m[0].start():]
open("Mmer_mitogenoma_v1.fa", "w").write(
    ">Mmer_mt_v1 verificacao; unidade de ptg001799l + racon ONT; -6 pb nad4 (ONT); +1 A em nad4 e nad1 (RNA-seq)\n" + t + "\n")
print("comprimento v1:", len(t))
PY
{ echo ">mt"; S=$(seqkit seq -s -w0 Mmer_mitogenoma_v1.fa); echo "${S: -4000}$S${S:0:4000}"; } > v1_pad.fa
$MM -ax map-ont -t $T -K 10M -f 200 --secondary=no v1_pad.fa $READS 2> v1.mm.log | $ST sort -@ 2 -m 300M -o v1.bam -
$ST mpileup -aa -A -B -Q 0 -d 0 -f v1_pad.fa v1.bam 2> v1.mpileup.log > v1.pileup
python3 -I -B - <<'PY' | tee v1_apoio.txt
import re, collections
seq = "".join(l.strip() for l in open("Mmer_mitogenoma_v1.fa") if l[0] != ">")
L, FIM = len(seq), 14680     # posições antes da repetição em tandem da região controle
dep, dif = [], []
for line in open("v1.pileup"):
    f = line.rstrip("\n").split("\t")
    p = int(f[1]) - 4000
    if not 1 <= p <= FIM:
        continue
    b, i, c, ins = f[4], 0, collections.Counter(), 0
    while i < len(b):
        x = b[i]
        if x == "^":
            i += 2; continue
        if x == "$":
            i += 1; continue
        if x in "+-":
            m = re.match(r"\d+", b[i + 1:]); k = int(m.group()); ins += x == "+"; i += 1 + len(m.group()) + k; continue
        c[f[2].upper() if x in ".," else x.upper()] += 1; i += 1
    d = sum(c.values()); dep.append(d)
    if d >= 10:
        top, n = c.most_common(1)[0]
        if top != f[2].upper() and n / d > 0.5: dif.append((p, f[2], top, n, d))
        elif ins / d > 0.5: dif.append((p, f[2], "ins", ins, d))
s = sorted(dep)
print(f"posições 1-{FIM}: profundidade min/mediana/max {s[0]}/{s[len(s)//2]}/{s[-1]}; com maioria diferente: {len(dif)}")
for x in dif:
    print("  ", x)
PY
{ echo ">x2"; S=$(seqkit seq -s -w0 Mmer_mitogenoma_v1.fa); echo "$S$S"; } > q2.fa
tblastn -db_gencode 5 -seg no -comp_based_stats 0 -evalue 1e-3 -query $W/02_tabelas/prot_Mscut.faa -subject q2.fa \
  -outfmt '6 qseqid qstart qend qlen sstart send pident sseq bitscore' | awk -F'\t' '$7>=60' | sort -k1,1 -k9,9nr \
  | awk -F'\t' -v OFS='\t' 'BEGIN{print "gene","aa_alinhados","aa_ref","ident","paradas_internas","inicio_x2","fim_x2"} !v[$1]++{s=$8; sub(/\*$/,"",s); st=gsub(/\*/,"*",s); print $1,$3-$2+1,$4,$7,st,$5,$6}' | tee genes_cds.tsv
rm q2.fa
echo "49 v1 ok"
