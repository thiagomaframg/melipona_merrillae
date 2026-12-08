#!/bin/bash
# Montagem de verificação do mtDNA da organela de M. merrillae a partir dos reads recrutados (49_mito_reads.sh).
# Seleção: >=70% do read alinhado a um mtDNA de referência em dobro (KP202303 ou capixaba CQ947) e divergência
# (de, média nos trechos alinhados a KP202303) <= DEMAX; as cópias nucleares ficam mais distantes que a organela.
# Montagem: subamostra dos reads >=MINLEN com flye (--nano-hq) e hifiasm (--ont); não altera nenhuma montagem.
# Uso: setsid nohup bash scripts/49_mito_organela.sh > logs/49_mito_organela.log 2>&1 &
set -euo pipefail
P=~/projetos/asf/seminigra
W=$P/49_mitocondria; R=$W/00_refs; I=$W/03_reads; O=$W/05_organela
MM=/opt/apps/minimap2/minimap2
FLYE=~/bin/Flye/bin/flye
T=${T:-12}; DEMAX=${DEMAX:-0.052}; MINLEN=${MINLEN:-8000}; NSUB=${NSUB:-600}
mkdir -p $O; cd $O
for ref in Mscut_KP202303 Mcap_org_CQ947; do
  seqkit grep -p $ref $R/mito_refs_x2.fa > $ref.x2.fa
  $MM -c -x map-ont -t $T --secondary=no $ref.x2.fa $I/recrutados.fa 2> $ref.minimap2.log > $ref.paf
done
python3 -I -B - Mscut_KP202303.paf Mcap_org_CQ947.paf $DEMAX > sel.ids <<'PY'
import sys
from collections import defaultdict, Counter
def load(p):
    r = defaultdict(list)
    for line in open(p):
        f = line.rstrip("\n").split("\t")
        de = next(float(x[5:]) for x in f[12:] if x.startswith("de:f:"))
        r[f[0]].append((int(f[2]), int(f[3]), int(f[1]), de))
    return r
def stats(al):
    end = cov = 0
    for a, b, *_ in sorted(al):
        cov += max(0, b - max(a, end)); end = max(end, b)
    de = sum((b - a) * d for a, b, l, d in al) / sum(b - a for a, b, *_ in al)
    return cov / al[0][2], de
s, c = load(sys.argv[1]), load(sys.argv[2])
demax = float(sys.argv[3])
hist = Counter(); n = 0
for rid, al in s.items():
    fs, de = stats(al)
    fc = stats(c[rid])[0] if rid in c else 0
    if max(fs, fc) >= 0.7 and al[0][2] >= 3000:
        hist[round(de * 200) / 200] += 1
        if de <= demax:
            print(rid)
with open("hist_de_reads.tsv", "w") as fo:
    fo.write("de_vs_Mscut\treads\n" + "".join(f"{k:.3f}\t{v}\n" for k, v in sorted(hist.items())))
PY
cat hist_de_reads.tsv
seqkit grep -f sel.ids $I/recrutados.fa 2> /dev/null > organela_reads.fa
seqkit stats -a -T organela_reads.fa
seqkit seq -m $MINLEN -M 22000 organela_reads.fa | seqkit sample -s 11 -n $NSUB 2> /dev/null > sub.fa || true
seqkit stats -a -T sub.fa
mkdir -p hifiasm; hifiasm --ont -t $T -f0 -o hifiasm/mt sub.fa > hifiasm.log 2>&1 || echo "hifiasm FALHOU"
for g in hifiasm/mt.bp.p_ctg.gfa hifiasm/mt.bp.p_utg.gfa; do [ -f $g ] && { echo "== $g"; awk '/^S/{print $2, length($3)}' $g; } ; done
# flye com todas as 581 leituras ficou preso em "Extending reads" (>1 h de CPU); usa subamostra menor com tempo limite
seqkit sample -s 7 -n 150 sub.fa 2> /dev/null > sub150.fa
timeout 900 $FLYE --nano-hq sub150.fa --genome-size 19k --threads $T -o flye > flye.out 2>&1 || echo "flye FALHOU ou excedeu 15 min (ver flye.out)"
cat flye/assembly_info.txt 2>/dev/null || true
echo "49 organela ok"
