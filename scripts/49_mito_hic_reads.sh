#!/bin/bash
# Recruta leituras Illumina da organela, de DNA (Hi-C 003H0001) ou RNA-seq: (1) bwa mem de cada arquivo contra a v1
# (pontas repetidas para cobrir a junção circular); (2) mapeamento competitivo contra v1 + todos os loci mitocondriais
# não organela da montagem (satélite/NUMT, contigs e hap); fica só quem alinha melhor na v1 com >=80 pb alinhados e
# <=3% de diferença.
# Uso: bash scripts/49_com_guard.sh scripts/49_mito_hic_reads.sh <hic|rna>   (N = leituras por arquivo; 0 = todas)
set -euo pipefail
P=~/projetos/asf/seminigra; W=$P/49_mitocondria; O=$W/08_polimento
ST=~/bin/anaconda3/envs/busco/bin/samtools
N=${N:-0}; T=${T:-8}; TAG=$1
case $TAG in
  hic) FQ=($P/02_trim/hic/003H0001_{1,2}.trim.fq.gz) ;;
  rna) FQ=($P/02_trim/rna/002T000{1,2,3}_{1,2}.trim.fq.gz) ;;
  *) echo "uso: $0 <hic|rna>"; exit 1 ;;
esac
mkdir -p $O/$TAG; cd $O/$TAG
{ echo ">mt_pad"; S=$(seqkit seq -s -w0 $W/06_mitogenoma/Mmer_mitogenoma_v1.fa); echo "${S: -500}$S${S:0:500}"; } > recruta.fa
bwa index recruta.fa 2> index.log
: > recrutadas.fq
for f in "${FQ[@]}"; do
  b=$(basename $f .trim.fq.gz)
  echo "$(date '+%F %T') recrutando $b"
  { zcat $f || true; } | { if (( N > 0 )); then head -n $((N * 4)); else cat; fi; } \
    | bwa mem -t $T -k 23 -T 60 recruta.fa - 2> bwa_recruta_$b.log \
    | $ST view -u -F 0x904 - | $ST fastq - 2> /dev/null > parte_$b.fq
  echo "$b: $(( $(wc -l < parte_$b.fq) / 4 )) leituras recrutadas"
  cat parte_$b.fq >> recrutadas.fq; rm parte_$b.fq
done

# iscas: loci mitocondriais de sequências que não são organela, com 200 pb de flanco
python3 -I -B - "$P" <<'PY'
import csv, sys
from pathlib import Path
P = Path(sys.argv[1]); W = P / "49_mitocondria"
D = P / "38_purge_sat_grade/C_hc62_nhap6_s040"
rd = lambda p: csv.DictReader(open(p), delimiter="\t")
org = {(r["origem"], r["contig"]) for r in rd(W / "02_tabelas/mito_classificacao.tsv") if r["classe"] == "a"}
loci = {}
for r in rd(W / "02_tabelas/mito_loci.tsv"):
    if (r["src"], r["contig"]) not in org:
        loci.setdefault((r["src"], r["contig"]), []).append((int(r["start"]), int(r["end"]), r["locus"]))
n = pb = 0
with open("iscas.fa", "w") as out:
    for src, fa in (("contigs", P / "45_yahs_noec_C/contigs.fa"), ("hap", D / "hap.fa")):
        nome, partes = None, []
        def solta():
            global n, pb
            if nome and (src, nome) in loci:
                s = "".join(partes)
                for a, b, l in loci[(src, nome)]:
                    t = s[max(0, a - 200):b + 200]
                    out.write(f">isca_{src}_{l}\n{t}\n"); n += 1; pb += len(t)
        for line in open(fa):
            if line.startswith(">"):
                solta(); nome, partes = line[1:].split()[0], []
            else:
                partes.append(line.strip())
        solta()
print(f"iscas: {n} loci, {pb} pb")
assert n > 500
PY
cat recruta.fa iscas.fa > competitiva.fa
bwa index competitiva.fa 2>> index.log
echo "$(date '+%F %T') mapeamento competitivo"
bwa mem -t $T -k 23 -T 60 competitiva.fa recrutadas.fq 2> bwa_competitiva.log | $ST view -h -F 0x904 - \
 | python3 -I -B -c '
import re, sys
n = ok = mt = 0
hist = {}
with open("organela_illumina.fq", "w") as out:
    for l in sys.stdin:
        if l[0] == "@": continue
        f = l.rstrip("\n").split("\t"); n += 1
        if f[2] != "mt_pad": continue
        mt += 1
        c = [(int(a), b) for a, b in re.findall(r"(\d+)([MIDSH])", f[5])]
        m = sum(a for a, b in c if b == "M"); cols = sum(a for a, b in c if b in "MID")
        nm = int(next(x for x in f[11:] if x.startswith("NM:i:"))[5:])
        d = nm / cols; k = min(int(d * 100), 15); hist[k] = hist.get(k, 0) + 1
        if m >= 80 and d <= 0.03:
            ok += 1
            s, q = f[9], f[10]
            if int(f[1]) & 16: s, q = s[::-1].translate(str.maketrans("ACGTN", "TGCAN")), q[::-1]
            out.write(f"@{f[0]}\n{s}\n+\n{q}\n")
print(f"recrutadas alinhadas: {n}; melhor na v1: {mt}; aceitas (>=80 pb, <=3%): {ok}")
print("diferença com a v1 (% inteiro: leituras; 15 = >=15):", sorted(hist.items()))
' | tee selecao.txt
echo "49 reads $TAG ok"
