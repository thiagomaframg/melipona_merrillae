#!/bin/bash
# Verificação do mitogenoma: unidade de uma volta tirada do contig ptg001799l (concatâmero), período medido em leituras
# longas, polimento com racon das leituras da organela, apoio das leituras e montagem independente com raven.
# Não altera nenhuma montagem. Uso: bash scripts/49_com_guard.sh scripts/49_mito_verifica.sh
set -euo pipefail
P=~/projetos/asf/seminigra
W=$P/49_mitocondria; R=$W/00_refs; O=$W/06_mitogenoma
MM=/opt/apps/minimap2/minimap2
ST=~/bin/anaconda3/envs/busco/bin/samtools
READS=$W/05_organela/organela_reads.fa
T=${T:-10}
mkdir -p $O; cd $O
samtools_() { $ST "$@"; }
$ST faidx $P/45_yahs_noec_C/contigs.fa ptg001799l > ptg001799l.fa
seqkit grep -p Mscut_KP202303 $R/mito_refs.fa > kp.fa
# 1) inícios de cada volta (posição 1 de KP202303) no concatâmero
blastn -task blastn -query kp.fa -subject ptg001799l.fa -evalue 1e-50 -dust no -outfmt '6 qstart qend sstart send length pident' > kp_vs_ptg.tsv
python3 -I -B - <<'PY' > periodos_contig.txt
hs = [l.split() for l in open("kp_vs_ptg.tsv")]
comp = str.maketrans("ACGT", "TGCA")
seq = "".join(l.strip() for l in open("ptg001799l.fa") if l[0] != ">")
starts = []
for qs, qe, ss, se, ln, pid in hs:
    qs, ss, se, ln = int(qs), int(ss), int(se), int(ln)
    if ln >= 2000 and qs <= 100:
        strand = "+" if se > ss else "-"
        starts.append((ss - (qs - 1) if strand == "+" else ss + (qs - 1), strand))
starts.sort()
assert len({s for _, s in starts}) == 1, starts
strand = starts[0][1]
if strand == "-":
    seq = seq.translate(comp)[::-1]
    pos = sorted(len(seq) - p for p, _ in starts)
else:
    pos = [p - 1 for p, _ in starts]
pos = [p for p in pos if 0 <= p < len(seq)]
print("fita", strand, "inicios", pos, "periodos", [b - a for a, b in zip(pos, pos[1:])])
a, b = pos[0], pos[1]
open("unidade_semente.fa", "w").write(">Mmer_mt_semente\n" + seq[a:b] + "\n")
PY
cat periodos_contig.txt
seqkit stats -T unidade_semente.fa
# 2) polimento circular: duas rodadas de racon, girando a sequência em meia volta entre elas
cp unidade_semente.fa r0.fa
for i in 1 2; do
  L=$(seqkit fx2tab -n -l r$((i-1)).fa | cut -f2)
  seqkit restart -i $((L/2)) r$((i-1)).fa > rot.fa
  { echo ">mt"; seqkit seq -s -w0 rot.fa | awk '{print substr($0,length($0)-3999) $0 substr($0,1,4000)}'; } > pad.fa
  $MM -x map-ont -t $T --secondary=no pad.fa $READS 2> r$i.mm.log > r$i.paf
  racon -t $T -u $READS r$i.paf pad.fa 2> r$i.racon.log > pad.pol.fa
  # recorta as margens pelo alinhamento das extremidades da volta
  { echo ">Mmer_mt_r$i"; seqkit seq -s -w0 pad.pol.fa | awk '{print substr($0,4001,length($0)-8000)}'; } > r$i.fa
  L2=$(seqkit fx2tab -n -l r$i.fa | cut -f2)
  seqkit restart -i $((L2 - L/2 + 2)) r$i.fa > tmp.fa && mv tmp.fa r$i.fa
done
cp r2.fa Mmer_mitogenoma_verificacao.fa
seqkit stats -T Mmer_mitogenoma_verificacao.fa
# 3) apoio das leituras na sequência final (em dobro, para a junção circular)
{ echo ">mt2"; S=$(seqkit seq -s -w0 Mmer_mitogenoma_verificacao.fa); echo "$S$S"; } > mt_x2.fa
$MM -ax map-ont -t $T --secondary=no mt_x2.fa $READS 2> final.mm.log | $ST sort -@ 4 -m 500M -o final.bam -
$ST index final.bam
$ST mpileup -aa -A -B -Q 0 -d 0 -f mt_x2.fa final.bam 2> mpileup.log > final.pileup
# 4) período em leituras longas: âncora de 500 pb (pos. 2000-2500) vista duas vezes na mesma leitura
$ST faidx Mmer_mitogenoma_verificacao.fa $(seqkit seq -n -i Mmer_mitogenoma_verificacao.fa):2000-2499 > ancora.fa
seqkit seq -m 17000 $READS > longas.fa
seqkit stats -T longas.fa
blastn -task blastn -query ancora.fa -subject longas.fa -evalue 1e-50 -dust no -outfmt '6 sseqid sstart send length pident' > ancora.tsv
python3 -I -B - <<'PY'
from collections import defaultdict
d = defaultdict(list)
for l in open("ancora.tsv"):
    r, s, e, n, p = l.split()
    if int(n) >= 400:
        d[r].append((int(s), int(e)))
per = []
for r, h in d.items():
    h.sort(key=lambda x: min(x))
    for a, b in zip(h, h[1:]):
        if (a[1] > a[0]) == (b[1] > b[0]):
            per.append(min(b) - min(a))
per.sort()
open("periodos_leituras.txt", "w").write("\n".join(map(str, per)) + "\n")
if per:
    print("leituras com 2+ âncoras:", len(per), "período mín/mediana/máx:", per[0], per[len(per) // 2], per[-1])
else:
    print("nenhuma leitura com duas âncoras")
PY
# 5) montagem independente
timeout 900 raven -t $T -p 2 $P/49_mitocondria/05_organela/sub.fa > raven.fa 2> raven.log || echo "raven falhou ou excedeu 15 min"
seqkit stats -T raven.fa || true
echo "49 verifica ok"
